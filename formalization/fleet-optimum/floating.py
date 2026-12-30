"""Binary64 cross-check from the general four-point kernel, without analytical derivatives."""
import itertools
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, spence

rows = json.loads(Path(__file__).with_name("fleet_2026-12-07.json").read_text())
nodes, weights = roots_legendre(96)
phi = (nodes-nodes**3+0.6*nodes**5-nodes**7/7)*35/16
density = weights*(1-nodes**2)**3*35/16


def variance(s,q):
    t,lon = q[:4],q[4:]
    cuts = sorted({-np.pi/2,np.pi/2} |
                  {np.arcsin(x/s) for x in np.tanh(t) if abs(x)<s})
    mid = (np.array(cuts[1:])+cuts[:-1])/2
    half = np.diff(cuts)/2
    u = (mid[:,None]+half[:,None]*phi).ravel()
    w = (half[:,None]*density/np.pi).ravel()
    T = np.arctanh(s*np.sin(u))
    d = abs(t[:,None]-T)
    f = d.sum(axis=0)/4-np.log(np.cosh(T))
    diagonal = spence(-np.expm1(-2*d)).sum(axis=0)/8
    cross = sum(spence(1-np.exp(-d[j]-d[k]+1j*(lon[j]-lon[k]))).real
                for j,k in itertools.combinations(range(4),2))/4
    return w@((f-w@f)**2+diagonal+cross)


def family(c,h):
    return np.array([0,0,c,-c,h,-h,np.pi,np.pi])


def fleet(q):
    return np.array([variance(np.sin(np.deg2rad(row['INCLINATION'])),q) for row in rows])


def main():
    q = family(1.264591073363,1.005435259214)
    mean = lambda q: np.sqrt(fleet(q)).mean()
    h = .0002
    base = mean(q)
    E = h*np.eye(8)[:7]
    H = np.empty((7,7))
    for i,a in enumerate(E):
        H[i,i]=(mean(q+a)+mean(q-a)-2*base)/h**2
        for j,b in enumerate(E[:i]):
            H[i,j]=H[j,i]=(mean(q+a+b)-mean(q+a-b)-mean(q-a+b)+mean(q-a-b))/(4*h*h)
    print("mean",base,"seven eigenvalues on the fixed-longitude slice",np.linalg.eigvalsh(H))
    assert min(np.linalg.eigvalsh(H))>0
    q = family(1.142548905044,0.913007702656)
    v = np.array([.6,-.6,0,0,0,0,1,-1])
    a = np.array([0,0,.2,-.2,0,0,0,0])
    baseline = np.sqrt(fleet(q)).max()
    for z in (.01,-.01,.005):
        perturbed = np.sqrt(fleet(q+z*v+z*z*a/2))
        print("z",z,"max SD",perturbed.max(),"change",perturbed.max()-baseline)
        assert perturbed.max()<baseline
    print("PASS")


if __name__=='__main__':
    main()
