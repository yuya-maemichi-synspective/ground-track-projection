"""Numerical cross-check of all seven slice coordinates from variance differences."""
import csv
import itertools
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre, spence
from check import hessian, R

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



def lifted(y):
    return np.r_[y[:5], -y[4], y[5:]]


def finite_hessian(s,y,step):
    directions = np.eye(7)*step
    value = lambda dy: variance(s,lifted(y+dy))
    H = np.zeros((7,7))
    base = value(0)
    for j,a in enumerate(directions):
        H[j,j] = (value(a)-2*base+value(-a))/step**2
        for k,b in enumerate(directions[:j]):
            H[j,k] = H[k,j] = (value(a+b)-value(a-b)-value(-a+b)+value(-a-b))/(4*step**2)
    return H


def main():
    with Path(__file__).with_name("anchors.csv").open() as stream:
        anchors = list(csv.DictReader(stream))
    offsets = np.array([[1,-1,1,-1,1,-1,1],[-1,1,1,1,-1,1,1],[0,0,-1,1,-1,-1,1]])
    for index,sgn in zip((0,257,515),offsets):
        row = anchors[index]
        t = int(row['t_times_2pow32'])/2**32
        h = int(row['theta_times_2pow32'])/2**32
        s = (int(row['lower_millionths'])+125)/1e6
        y = np.array([0,0,t,-t,h,np.pi,np.pi])+.002*sgn
        q = list(map(R,lifted(y)))
        H = finite_hessian(s,y,.0002)
        enclosure = hessian(R(s),q[:4],q[4:],512)
        # Difference quotients of binary64 values have roundoff even at exact zeros.
        miss = max(max(0.,float(enclosure[j,k].lower())-H[j,k],
                       H[j,k]-float(enclosure[j,k].upper())) for j in range(7) for k in range(7))
        assert miss < 1e-8
        print(f"s={s:.6f}, minimum numerical eigenvalue {np.linalg.eigvalsh(H)[0]:.9f}, "
              f"largest distance of a finite difference from its enclosure {miss:.2e}")
    print("PASS (floating-point checks)")


if __name__=="__main__":
    main()
