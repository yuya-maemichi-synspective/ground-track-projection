#!/usr/bin/env python3
"""Floating-point endpoint checks, independent of the interval programs."""
import math
import platform
import time
import numpy as np
import scipy
from scipy.special import roots_legendre, spence


def endpoint(xi, degrees, projected, order):
    s = .71
    t = np.arctanh(s*np.array(xi))
    angles = np.radians(degrees)
    extra = [0.] if len(t)==2 else []
    cuts = np.unique(np.r_[-np.pi/2,np.arcsin(xi),extra,np.pi/2])
    x,w = roots_legendre(order)
    widths = np.diff(cuts)[:,None]/2
    u = ((cuts[1:]+cuts[:-1])[:,None]/2+widths*x).ravel()
    weight = (widths*w/np.pi).ravel()
    T = np.arctanh(s*np.sin(u))
    distances = abs(T-t[:,None])
    field = distances.sum(axis=0)/4-np.log(np.cosh(T))
    if len(t)==3:
        field -= T/4  # north cap
    em = spence(1-(s/(1+np.sqrt(1-s*s)))**4).item()/2
    z = (weight@(field-weight@field)**2).item()-em
    cutoff = {2:24,3:5,4:4}[len(t)]
    gap = z
    for n in range(1,cutoff+1):
        y = np.sqrt(weight)*np.exp(-n*distances+1j*n*angles[:,None]).sum(axis=0)
        if projected:
            basis = [np.exp(n*T)]
            if len(t)==2:
                basis = [np.cosh(n*T),np.sinh(n*T)]
            matrix = np.column_stack(basis)*np.sqrt(weight)[:,None]
            y -= matrix@np.linalg.lstsq(matrix,y,rcond=None)[0]
        gap += np.vdot(y,y).real.item()/(8*n*n)
    if len(t)!=2:
        return (gap,)
    r = np.exp(-distances.min(axis=0))
    band = np.log(2)**2*r**8/(1+r**2+r**4+r**6)
    for m in (32,40):
        coeff = np.array([math.comb(2*m,m+i)/math.comb(2*m,m) for i in range(1,m+1)])
        response = np.polynomial.polynomial.polyval(r,np.r_[0.,coeff])-1.5
        band = np.maximum(band,np.maximum(0,response)**2/np.sum((np.arange(1,m+1)*coeff)**2))
    band_gap = z+(weight@band).item()/8
    return gap,band_gap,max(gap,band_gap)


if __name__=='__main__':
    start = time.monotonic()
    print('Numerical diagnostics only:',platform.python_version(),np.__version__,scipy.__version__)
    for xi,deg,proj in [([.798,-.798],[0,180],True),
                        ([-.325]*3,[0,120,240],True),
                        ([-.27,-.27,.27,.27],[0,180,90,270],False)]:
        for order in (96,192):
            print('kappa',len(xi),'order',order,'gaps',
                  ' '.join(f'{g:+.10f}' for g in endpoint(xi,deg,proj,order)))
    print(f'runtime_seconds={time.monotonic()-start:.3f}')
