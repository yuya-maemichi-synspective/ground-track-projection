#!/usr/bin/env python3
"""Independent numerical checks of the four-mode formula and grid enumeration."""
import math
import platform
import tempfile
import time

import numpy as np
import scipy
from scipy.special import roots_legendre, spence


def at_configuration(s, xi, longitude, order):
    xi = np.array(xi)
    angles = np.radians(longitude)
    breaks = np.unique(np.r_[-np.pi/2,np.arcsin(xi),np.pi/2])
    u,w = roots_legendre(order)
    widths = np.diff(breaks)[:,None]/2
    phase = ((breaks[1:]+breaks[:-1])[:,None]/2+widths*u).ravel()
    weights = (w*widths/np.pi).ravel()
    t = np.arctanh(s*np.sin(phase))
    distance = abs(t-np.arctanh(s*xi[:,None]))
    zonal = np.sum(distance,axis=0)/4-np.log(np.cosh(t))
    base = (weights@(zonal-weights@zonal)**2).item()
    em = spence(1-(s/(1+np.sqrt(1-s*s)))**4).item()/2
    four = base-em
    for n in range(1,5):
        sums = np.sum(np.exp(-n*distance+1j*n*angles[:,None]),axis=0)
        four += (weights@abs(sums)**2).item()/(8*n*n)
    # All modes, using Li_2 of each pair product and no Fourier truncation.
    points = np.exp(-distance+1j*angles[:,None])
    products = points[:,None,:]*points.conj()[None,:,:]
    all_modes = base-em + (weights@spence(1-products).real.sum(axis=(0,1))).item()/8
    if np.all(xi==0):
        # With square longitudes, only mode four survives the truncation.
        square = base-em+(weights@np.exp(-8*abs(t))).item()/8
        assert abs(square-four)<1e-13
    assert all_modes>=four-1e-13
    return four,all_modes


def test_integer_minimum():
    import check_four_band_gap as cert
    rng = np.random.default_rng(20261208)
    L,M = 5,12
    kernels = rng.integers(-100,101,size=(L,L,M//2+1),dtype=np.int64)
    grid = np.arange(M)
    kernels = kernels[:,:,np.minimum(grid,M-grid)]
    extended = np.ascontiguousarray(np.tile(kernels,(1,1,2)))
    mins = np.ascontiguousarray(kernels.min(axis=2))
    cases = np.array([[0,1,3,4],[2,2,2,2],[0,0,1,4],[1,2,2,4]],dtype=np.int32)
    ref = []
    for case in cases:
        def kernel_sum(phases):
            return sum(kernels[case[i],case[j],(phases[i]-phases[j])%M].item()
                       for i in range(4) for j in range(i+1,4))
        ref.append(min(kernel_sum((0,x,y,z)) for x,y,z in np.ndindex((M,M,M))))
    ref = np.array(ref,dtype=np.int64)
    with tempfile.TemporaryDirectory() as folder:
        search = cert.native_minimum(folder)
        for delta in (-500,0,1,75,2000):
            limit = ref+delta
            out = np.empty_like(ref)
            search(L,M,len(cases),cases,extended,mins,limit,out)
            assert np.all(np.where(ref>=limit,out==ref,(ref<=out)&(out<limit)))
    print('Grid enumeration: full-grid Python check agrees for four kernels/tuples and five cutoffs.')


def main():
    start = time.monotonic()
    print('Numerical diagnostics. Python',platform.python_version(),'NumPy',np.__version__,
          'SciPy',scipy.__version__)
    cases = [
        ('equatorial square',.65,[0]*4,[0,90,180,270]),
        ('opposite band pairs',.70,[-.72,-.64,.64,.72],[0,180,90,270]),
        ('two turning latitudes',.70,[-1,-1,1,1],[0,180,90,270]),
        ('interior staggered pairs',.70,[-.298,-.255,.255,.298],[0,180,90,270]),
    ]
    for name,s,x,a in cases:
        low = at_configuration(s,x,a,64)
        high = at_configuration(s,x,a,128)
        print(f'{name} s={s:.3f} four_mode_gap={high[0]:+.10f} '
              f'all_mode_gap={high[1]:+.10f} four_mode_drift={abs(low[0]-high[0]):.2g} '
              f'all_mode_drift={abs(low[1]-high[1]):.2g}')
        assert high[0]>1/256
    test_integer_minimum()
    print(f'runtime_seconds={time.monotonic()-start:.3f}')


if __name__=='__main__':
    main()
