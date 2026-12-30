#!/usr/bin/env python3
"""Independent point checks by split Gauss–Legendre quadrature (binary64)."""
import platform
import sys
import time
import traceback

import numpy as np
import scipy
from scipy.special import roots_legendre, spence


def evaluate(s, xi, longitude, w, cap_sign, order):
    """xi=tanh(t)/s. The unit-disk cap coefficient is relative to its band edge."""
    xi = np.asarray(xi)
    longitude = np.asarray(longitude)
    beta = np.arctanh(s)
    t = np.arctanh(s*xi)
    cuts = np.unique(np.r_[-np.pi/2, np.arcsin(xi), np.pi/2])
    nodes, weights = roots_legendre(order)
    half = np.diff(cuts)[:, None]/2
    phase = (cuts[:-1, None]+half*(nodes+1)).ravel()
    weights = (half*weights/np.pi).ravel()
    root_weight = np.sqrt(weights)
    T = np.arctanh(s*np.sin(phase))
    dist = np.abs(T[:, None]-t)
    f = dist.sum(axis=1)/4-cap_sign*T/4-np.log(np.cosh(T))
    v = (s/(1+np.sqrt(1-s*s)))**4
    gap = weights@(f-weights@f)**2-spence(1-v)/2
    physical = gap
    gram_error = splitting_error = 0.
    cap_t = cap_sign*(beta-np.log(abs(w))) if w else cap_sign*np.inf
    for n in range(1, 21):
        cap = root_weight*np.exp(n*(cap_sign*T-beta))
        band = root_weight[:, None]*np.exp(-n*dist)
        phases = np.exp(1j*n*longitude)
        source = band@phases
        fit = np.linalg.lstsq(cap[:, None], source, rcond=None)[0].item()
        residual = source-cap*fit
        residual_sq = np.vdot(residual, residual).real.item()
        gap += residual_sq/(8*n*n)
        if n == 5:
            five = gap
        cross = band.T@cap
        gram = band.T@band-np.outer(cross, cross)/(cap@cap)
        gram_error = max(gram_error, abs(np.vdot(phases, gram@phases).real.item()-residual_sq))
        actual = source+root_weight*np.exp(-n*np.abs(T-cap_t)+1j*n*np.angle(w))
        norm_sq = np.vdot(actual, actual).real.item()
        physical += norm_sq/(8*n*n)
        splitting_error = max(splitting_error, abs(norm_sq-residual_sq-(cap@cap)*abs(w**n+fit)**2))
    return np.array([five, gap, physical]), gram_error, splitting_error


def run():
    start = time.monotonic()
    print('Numerical only. Python', platform.python_version(), 'NumPy', np.__version__,
          'SciPy', scipy.__version__)
    triangle = np.radians([0., 120., 240.])
    cases = [
        ('upper parallel and pole', .77, [-.335]*3, triangle, 0j, 1),
        ('fleet parallel and pole', np.sin(np.radians(50.2842)), [-.335]*3, triangle, 0j, 1),
        ('upper nearby oblique', .77, [-.37, -.33, -.30], np.radians([0, 116, 243]),
         .74*np.exp(.8j), 1),
        ('both turning latitudes', .72, [-1., .15, 1.], np.radians([0, 19, 287]),
         .94*np.exp(-.2j), -1)]
    for name, s, xi, angles, w, sign in cases:
        previous = None
        for order in (64, 128):
            values, gram, split = evaluate(s, xi, angles, w, sign, order)
            print(f'{name} order={order} projected5_gap={values[0]:+.10f} '
                  f'projected20_gap={values[1]:+.10f} physical20_gap={values[2]:+.10f} '
                  f'gram_error={gram:.2e} splitting_error={split:.2e}')
            assert max(gram, split)<1e-12
            assert values[2]+1e-13 >= values[1] > 1/1024
            if previous is not None:
                assert np.max(abs(previous-values)).item()<1e-11
            previous = values
        if name.startswith('upper parallel'):
            assert values[0] < 0
        reflected, _, _ = evaluate(s, -np.asarray(xi), angles, w, -sign, 128)
        assert np.max(abs(reflected-values)).item()<1e-12
    print(f'runtime_seconds={time.monotonic()-start:.3f}')


if __name__ == '__main__':
    try:
        run()
    except Exception:
        traceback.print_exc()
        print('FAIL', flush=True)
        sys.exit(1)
    print('PASS', flush=True)
