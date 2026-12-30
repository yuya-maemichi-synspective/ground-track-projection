#!/usr/bin/env python3
"""Pointwise binary64 checks using independent split quadrature and least squares."""
import math
import platform
import sys
import time

import numpy as np
import scipy
from scipy.special import roots_legendre, spence


def evaluate(s, xi, lam_bc, caps, order):
    beta = np.arctanh(s)
    t = np.arctanh(s*np.array(xi))
    switch = np.arcsin(np.tanh(t.mean())/s)
    cuts = np.unique(np.r_[-np.pi/2, np.arcsin(xi), switch, np.pi/2])
    x, weight = roots_legendre(order)
    half = np.diff(cuts)[:,None]/2
    phase = (cuts[:-1,None]+half*(1+x)).ravel()
    weight = (half*weight/np.pi).ravel()
    T = np.arctanh(s*np.sin(phase))
    distance = np.abs(T[:,None]-t)
    r = np.exp(-distance.min(axis=1))
    band = np.log(2)**2*r**8/(1+r**2+r**4+r**6)
    for m in (32,40):
        coeff = np.array([math.comb(2*m,m+i)/math.comb(2*m,m) for i in range(1,m+1)])
        response = np.polynomial.polynomial.polyval(r,np.r_[0.,coeff])-1.5
        band = np.maximum(band,np.maximum(0,response)**2/np.sum((np.arange(1,m+1)*coeff)**2))
    em = spence(1-(s/(1+np.sqrt(1-s*s)))**4)/2
    f = distance.sum(axis=1)/4-np.log(np.cosh(T))
    zonal_gap = weight@(f-weight@f)**2-em
    projected = physical = zonal_gap
    defect = 0.
    targets, gamma = [], []
    moment_error = 0.
    # Independently construct the physical sources from their actual ordinates.
    cap_t = [sign*(beta-math.log(abs(w))) if w else sign*math.inf
             for sign,w in zip((1,-1),caps)]
    for n in range(1,25):
        design = np.sqrt(weight)[:,None]*np.exp(n*(np.column_stack((T,-T))-beta))
        source = np.sqrt(weight)*(np.exp(-n*distance)@np.exp(1j*n*np.array([0.,lam_bc])))
        actual = source.copy()
        for w, ordinate in zip(caps,cap_t):
            actual += np.sqrt(weight)*np.exp(-n*np.abs(T-ordinate)+1j*n*np.angle(w))
        # The three-region product identity uses tails at the two band points.
        lo,hi = sorted(t)
        left = weight[T<=lo]@np.exp(-2*n*(lo-T[T<=lo]))
        middle = weight[(lo<T)&(T<hi)].sum()
        right = weight[T>=hi]@np.exp(-2*n*(T[T>=hi]-hi))
        factored = np.exp(-n*(hi-lo))*(left+middle+right)
        direct = weight@np.exp(-n*distance.sum(axis=1))
        moment_error = max(moment_error,abs(factored-direct))
        target = np.linalg.lstsq(design,-source,rcond=None)[0]
        residual = source+design@target
        error = design@(np.array(caps)**n-target)
        norm2 = lambda a: np.vdot(a,a).real.item()
        defect = max(defect,abs(norm2(actual)-norm2(residual)-norm2(error)))
        projected += norm2(residual)/(8*n*n)
        physical += norm2(actual)/(8*n*n)
        if n<=2:
            targets.append(target)
            gamma.append(np.linalg.eigvalsh(design.T@design)[0].item()/(8*n*n))
    a,d = targets
    bonus = np.sum(abs(a*a-d)**2/((1+abs(a))**2/gamma[0]+1/gamma[1])).item()
    return (zonal_gap+weight@band/8, projected, bonus, projected+bonus, physical, defect, moment_error), targets


def run():
    print('Binary64 point checks only. Python',platform.python_version(),
          'NumPy',np.__version__,'SciPy',scipy.__version__)
    start = time.monotonic()
    cases = [
        ('upper-equator',.77,(0.,0.),np.radians(127.2),(-.8,.4)),
        ('fleet-equator',np.sin(np.radians(50.2842)),(0.,0.),np.radians(127.2),(-.8,.4)),
        ('old-obstruction',.72,(.807,-.807),np.pi,(-.8,.4)),
        ('oblique',.758,(.4,-.9),1.37,(.41*np.exp(1.2j),.92*np.exp(-.8j))),
        ('turning-edge-and-poles',.77,(1.,-.3),.8,(0.,0.))]
    for name,s,xi,lam_bc,caps in cases:
        previous = None
        for order in (96,192):
            values,targets = evaluate(s,xi,lam_bc,caps,order)
            band,proj,bonus,corrected,physical,defect,moment_error = values
            print(f'{name} order={order} band_gap={band:+.10f} projection_gap={proj:+.10f} '
                  f'correction={bonus:.10f} corrected_gap={corrected:+.10f} '
                  f'physical_24_gap={physical:+.10f} identity_error={defect:.2e} moment_error={moment_error:.2e}')
            assert max(defect,moment_error) < 1e-13 and physical+1e-13 >= corrected
            if previous is not None:
                assert max(abs(x-y) for x,y in zip(values[1:5],previous[1:5])) < 1e-10
            previous = values
        if name=='upper-equator':
            rotated = np.exp(-1j*lam_bc)*(targets[0]**2-targets[1])
            assert np.max(abs(rotated.imag)).item() < 1e-12 and corrected>0
            print('rotated discrepancy at equator:',*(f'{z.real:+.9f}{z.imag:+.9f}i' for z in rotated))
            for n,a in enumerate(targets,1):
                print(f'mode={n} cancellation targets:',*(f'{v.real:+.9f}{v.imag:+.9f}i' for v in a))
    print(f'runtime_seconds={time.monotonic()-start:.3f}')
    return True


if __name__=='__main__':
    try:
        ok = run()
    except Exception:
        import traceback
        traceback.print_exc()
        ok = False
    print('PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)
