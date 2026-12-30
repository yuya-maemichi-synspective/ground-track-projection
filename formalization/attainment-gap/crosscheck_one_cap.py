#!/usr/bin/env python3
"""Independent floating-point diagnostic; no certificate depends on its output."""
import platform
import time

import numpy as np
import scipy
from scipy.special import roots_legendre, spence

N = 5


def evaluate(s, xi, angles, cap_radius, cap_angle, order):
    # cap_radius = exp(beta-t_cap). Zero denotes the north pole.
    breaks = np.unique(np.r_[-np.pi/2, np.arcsin(xi), np.pi/2])
    nodes, weights = roots_legendre(order)
    halfwidths = np.diff(breaks) / 2
    centers = (breaks[1:] + breaks[:-1]) / 2
    u = (centers[:, None] + halfwidths[:, None]*nodes).ravel()
    w = (halfwidths[:, None]*weights/np.pi).ravel()
    T = np.arctanh(s*np.sin(u))
    delta = abs(T - np.arctanh(s*np.asarray(xi))[:, None])
    f = delta.sum(axis=0)/4 - T/4 - np.log(np.cosh(T))
    zonal = (w @ (f - w @ f)**2).item()
    mercator = spence(1 - (s/(1+np.sqrt(1-s*s)))**4).item()/2
    projected = raw = zonal
    worst_identity = 0.
    for n in range(1, N+1):
        phases = np.exp(1j*n*np.asarray(angles))
        band = np.exp(-n*delta)
        h = phases @ band
        e = np.exp(n*(T-np.arctanh(s)))
        ee = (w @ e**2).item()
        coefficient = ((w*e) @ h).item()/ee
        residual = h-coefficient*e
        mode = (w @ abs(residual)**2).item()
        # Second evaluation, entirely real; same differences for every mode.
        dots = band @ (w*e)
        gram = (band*w) @ band.T - np.outer(dots,dots)/ee
        cosines = np.cos(n*np.subtract.outer(angles,angles))
        gram_mode = np.sum(gram*cosines).item()
        cap = (cap_radius*np.exp(1j*cap_angle))**n
        raw_mode = (w @ abs(h+cap*e)**2).item()
        worst_identity = max(worst_identity,abs(mode-gram_mode),
                             abs(raw_mode-mode-ee*abs(cap+coefficient)**2))
        raw += raw_mode/(8*n*n)
        projected += mode/(8*n*n)
    return projected-mercator, raw-mercator, worst_identity


def main():
    start = time.monotonic()
    print('Floating-point diagnostics. Python',platform.python_version(),
          'NumPy',np.__version__,'SciPy',scipy.__version__)
    cases = [
        ('pole-triangle',.70,[-.33]*3,[0,2*np.pi/3,-2*np.pi/3],0,0),
        ('both band edges',.70,[-1,.12,1],[0,.43,2.8],.96,1.4),
        ('southern edge pair',.675,[-1,-1,.12],[0,2.56,4.42],.7,.3),
        ('interior',.65,[-.81,-.17,.46],[0,1.12,3.87],.41,4.2),
    ]
    for label,s,xi,angles,rho,lam in cases:
        lo = evaluate(s,xi,angles,rho,lam,32)
        hi = evaluate(s,xi,angles,rho,lam,64)
        drift = max(abs(lo[i]-hi[i]) for i in (0,1))
        print(f'{label}: projected5-M={hi[0]:.12g} physical5-M={hi[1]:.12g} '
              f'max_identity_error={hi[2]:.3g} order_drift={drift:.3g}')
        if hi[0] <= 0 or hi[1]+1e-12 < hi[0] or max(drift,hi[2]) > 1e-11:
            raise ArithmeticError(label)
    print(f'runtime_seconds={time.monotonic()-start:.3f}')


if __name__ == '__main__':
    main()
