#!/usr/bin/env python3
"""Independent floating-point evaluation at the off-grid and crossover pairs."""
import math
import platform
import time

import numpy as np
import scipy
from scipy.special import roots_legendre, spence


def singleton(r):
    value = np.log(2)**2*r**8/(1+r**2+r**4+r**6)
    for m in (32,40):
        coeff = np.array([math.comb(2*m,m+i)/math.comb(2*m,m) for i in range(1,m+1)])
        series = np.polynomial.polynomial.polyval(r,np.r_[0.,coeff])
        value = np.maximum(value,np.maximum(0.,series-1.5)**2/
                           np.sum((np.arange(1,m+1)*coeff)**2))
    return value


def evaluate(s, xi, degrees, order):
    t = np.arctanh(s*np.array(xi))
    # Include the switch of the larger band radius and all distance cusps.
    knots = np.unique(np.r_[-np.pi/2,np.arcsin(xi),
                            np.arcsin(np.tanh(t.mean())/s),np.pi/2])
    nodes,weights = roots_legendre(order)
    u = ((knots[:-1]+knots[1:])[:,None]/2+np.diff(knots)[:,None]*nodes/2).ravel()
    w = (weights*np.diff(knots)[:,None]/(2*np.pi)).ravel()
    T = np.arctanh(s*np.sin(u))
    d = abs(T-t[:,None])
    f = d.sum(axis=0)/4-np.log(np.cosh(T))
    em = spence(1-(s/(1+np.sqrt(1-s*s)))**4).item()/2
    z = (w @ (f-w@f)**2).item()-em
    # At these pairs the smaller radius is <= 1/sqrt(3), hence B_pair=0.
    assert math.exp(-abs(t[0]-t[1])/2) < 1/math.sqrt(3)
    band = z+(w @ singleton(np.exp(-d.min(axis=0)))).item()/8
    az = 0.
    for n in range(1,25):
        h = np.exp(-n*d[0])+np.exp(-n*d[1]+1j*n*np.radians(degrees))
        # Weighted complex least squares. Independent of the certificate models.
        design = np.column_stack((np.cosh(n*T),np.sinh(n*T)))*np.sqrt(w)[:,None]
        y = np.sqrt(w)*h
        coefficients = np.linalg.lstsq(design,y,rcond=None)[0]
        residual = y-design@coefficients
        az += np.vdot(residual,residual).real.item()/(8*n*n)
    return band,z+az


def main():
    start = time.monotonic()
    print('Numerical only. Python',platform.python_version(),'NumPy',np.__version__,
          'SciPy',scipy.__version__)
    for s,x,lam_bc in [(.65,.975,145),(.70,.947,180),(.70,.790,180)]:
        for order in (96,192):
            band,proj = evaluate(s,(x,-x),lam_bc,order)
            print(f's={s:.2f} xi=(+{x:.3f},-{x:.3f}) lam_bc={lam_bc} order={order} '
                  f'band_gap={band:+.10f} projection24_gap={proj:+.10f} '
                  f'combined_gap={max(band,proj):+.10f}')
    print(f'runtime_seconds={time.monotonic()-start:.3f}')


if __name__=='__main__':
    main()
