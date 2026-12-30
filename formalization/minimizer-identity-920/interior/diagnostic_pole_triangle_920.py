#!/usr/bin/env python3
"""Direct quadrature of the four-source energy and checks of the support polynomial."""
import platform
import sys
import time
import traceback
from itertools import product
import numpy as np
import scipy
from scipy.special import roots_legendre, spence

S = 0.92
BETA = np.arctanh(S)
ALPHA = 2*np.pi/3
T0 = -0.352178477751431
WIDTH = np.array([.185,.185,.361])


def quad(t,order):
    cuts = np.unique(np.r_[-np.pi/2, np.arcsin(np.tanh(t)/S), np.pi/2])
    u,w = roots_legendre(order)
    # Map both logarithmic endpoints to stationary ends of the quadrature map.
    half = np.diff(cuts)[:,None]/2
    phase = (cuts[:-1,None]+half*(1+np.sin(np.pi*u/2))).ravel()
    weight = (half*w*np.cos(np.pi*u/2)/2).ravel()
    T = np.arctanh(S*np.sin(phase))
    return T,weight


def actual(t,angles,cap,order):
    T,w = quad(t,order)
    distance = abs(T[:,None]-t)
    source = np.exp(-distance+1j*angles)
    f = distance.sum(axis=1)/4-T/4-np.log(np.cosh(T))
    variance = w@(f-w@f)**2
    cap_field = np.exp(T-BETA)
    a1 = (w*cap_field)@source.sum(axis=1)

    def azimuth(fields):
        pairs = fields[:,:,None]*fields[:,None,:].conj()
        return w@spence(1-pairs).real.sum(axis=(1,2))/8
    reduced = variance+azimuth(source)-9*abs(a1)**2/8
    physical = variance+azimuth(np.column_stack((source,cap*cap_field)))
    return physical,reduced


def pair(x,y,a,order):
    T,w = quad(np.array([T0+x,T0+y]),order)
    h = -np.log(np.cosh(T))-T/4
    b,d = abs(T-T0-x),abs(T-T0-y)
    u,v = b-w@b,d-w@d
    c1,c2 = (w*np.exp(T-BETA))@np.exp(-np.array([b,d])).T
    one = (u*u+v*v)/32+h*(u+v)/4
    one += (spence(-np.expm1(-2*b))+spence(-np.expm1(-2*d)))/16
    z = np.exp(-b-d+1j*(ALPHA+a))
    return (w@(one+u*v/8+spence(1-z).real/4)
            -9*(c1*c1+c2*c2)/16-9*c1*c2*np.cos(ALPHA+a)/4)


def main():
    start = time.monotonic()
    print('Binary64 diagnostic. Python',platform.python_version(),'NumPy',np.__version__,
          'SciPy',scipy.__version__)
    angles = np.array([0.,ALPHA,2*ALPHA])
    for n in (64,128,256):
        ref = actual(np.full(3,T0),angles,0j,n)[0]
        print(f'order={n} parallel variance={ref:.15f}')
    assert abs(ref-.0270942915685)<1e-12

    # Compare the independent integral with the midpoint polynomial.
    import check_pole_triangle_920 as cert
    poly = cert.pair_polynomial((cert.center-cert.radius).union(cert.center+cert.radius))
    poly = [(i,j,k,float(v.mid())) for (i,j,k),v in poly.items()]
    rng = np.random.default_rng(920)
    base = pair(0.,0.,0.,128)
    step = 1e-5
    slope = (pair(0.,0.,step,128)-pair(0.,0.,-step,128))/(2*step)
    mismatch = 0.
    vectors = np.vstack([list(product((-1.,0.,1.),repeat=3)),rng.uniform(-1,1,(64,3))])
    for direction in vectors:
        u,v,a = direction
        if u>v:
            u,v = v,u
        x,y,theta = WIDTH*np.array([u,v,a])
        exact = pair(x,y,theta,128)-base-slope*theta-.075*((x*x+y*y)/4+x*y)
        series = sum(value*u**i*v**j*a**k for i,j,k,value in poly)
        mismatch = max(mismatch,abs(exact-series))
    print(f'pair comparisons={len(vectors)} max_abs_difference={mismatch:.3e}')
    assert mismatch < 1e-10
    smallest = np.inf
    for _ in range(100):
        phases = rng.uniform(-.5584,-.1948,3)
        t = np.arctanh(S*np.sin(phases))
        ang = np.array([0.,rng.uniform(1.9144,2.2580),rng.uniform(4.0252,4.3688)])
        cap = np.sqrt(rng.random())*np.exp(2j*np.pi*rng.random())
        energy,reduced = actual(t,ang,cap,96)
        assert energy>=reduced-1e-12
        dx = t-T0
        gaps = np.diff(np.r_[ang,2*np.pi])-ALPHA
        radii = np.maximum.reduce((abs(dx)/.185,abs(np.roll(dx,-1))/.185,abs(gaps)/.361))
        slack = reduced-ref-.075*dx.sum()**2/2-1e-5*(radii@radii)
        smallest = min(smallest,slack)
    print(f'100 mixed geometries, smallest sampled support slack={smallest:.10f}')
    assert smallest>0
    print(f'runtime_seconds={time.monotonic()-start:.3f}')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for the diagnostic')
    try:
        main()
    except Exception:
        traceback.print_exc()
        print('FAIL')
        sys.exit(1)
    print('PASS')
