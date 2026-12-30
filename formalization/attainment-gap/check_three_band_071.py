#!/usr/bin/env python3
"""Interval certificate for three cone points in the closed band."""
import itertools
import math
import platform
import sys
import time
import traceback
import flint
from flint import arb
import numpy as np

SCALE = 1 << 14
PANELS = 512
LATITUDES = 56
ANGLES = 96
MODES = 5
GRAM_SCALE = SCALE**2
PI = None


def floor_ball(x):
    return int(x.lower().floor().unique_fmpz())


def ceil_ball(x):
    return int(x.upper().ceil().unique_fmpz())


def ceil_sqrt(k):
    root = math.isqrt(k)
    return root + (root**2 < k)


def integer_model(balls):
    """Step function in units of 1/SCALE, with an upper L2 error in those units."""
    values = []
    squared_errors = 0
    for x in balls:
        lo, hi = floor_ball(SCALE*x), ceil_ball(SCALE*x)
        center = (lo+hi)//2
        values.append(center)
        squared_errors += (hi-center)**2
    return values, ceil_sqrt((squared_errors + PANELS-1)//PANELS)


def gram_table(models, direction):
    """Floor of each projected Gram entry in units of 1/SCALE**2."""
    vec = np.array(models, dtype=np.int64)
    e = np.array(direction, dtype=np.int64)
    assert vec.shape[1] == e.size == PANELS
    assert np.abs(vec).max().item() < 2*SCALE and np.abs(e).max().item() <= 2*SCALE
    assert PANELS*(2*SCALE)**2 < 2**62
    # Only unprojected dot products use fixed-width matrix arithmetic.
    dot = (vec @ vec.T).tolist()
    against = (vec @ e).tolist()
    ee = (e @ e).item()
    assert ee > 0
    return np.array([[(v*ee-against[i]*against[j])//(PANELS*ee)
                      for j,v in enumerate(row)] for i,row in enumerate(dot)], dtype=np.int64)


def field_tables(left, right):
    sl, sh = arb(left)/1000, arb(right)/1000
    s = sl.union(sh)
    edges = [(PI*(arb(k)/PANELS-arb(1)/2)).sin() for k in range(PANELS+1)]
    def ordinate(x):
        y = s*x
        return y.lower().atanh().union(y.upper().atanh())
    T = [ordinate(a.union(b)) for a,b in zip(edges,edges[1:])]
    # T-beta increases with sin(U), decreases with s.
    offset = [((sh*a).atanh()-sh.atanh()).union((sl*b).atanh()-sl.atanh())
              for a,b in zip(edges,edges[1:])]
    caps = []
    ratios = []
    for n in range(1,MODES+1):
        cap = [floor_ball(SCALE*(n*d.lower()).exp()) for d in offset]
        assert min(cap)>0
        caps.append(cap)
        ratios.append([arb(v)/SCALE*(-n*d.upper()).exp().union((-n*d.lower()).exp())
                       for v,d in zip(cap,offset)])
    z0, z0err = integer_model([-x/4-x.cosh().log() for x in T])
    zonal = [z0]
    zerr = [z0err]
    bands = [[] for _ in range(MODES)]
    errors = [[] for _ in range(MODES)]
    for k in range(LATITUDES):
        xi = (arb(2*k)/LATITUDES-1).union(arb(2*k+2)/LATITUDES-1)
        t = ordinate(xi)
        distances = [abs(x-t) for x in T]
        v, err = integer_model([d/4 for d in distances])
        zonal.append(v)
        zerr.append(err)
        for n in range(1,MODES+1):
            v, err = integer_model([h*(-n*d.upper()).exp().union((-n*d.lower()).exp())
                                    for h,d in zip(ratios[n-1],distances)])
            bands[n-1].append(v)
            errors[n-1].append(err)
    grams = [gram_table(v,e) for v,e in zip(bands,caps)]
    return gram_table(zonal,[1]*PANELS),zerr,grams,errors


def angle_tables(grams):
    grid = np.arange(ANGLES,dtype=np.int64)
    differences = (grid[:,None]-grid[None,:]) % ANGLES
    tables = []
    for n,g in enumerate(grams,1):
        c = np.array([floor_ball(SCALE*(2*PI*n*k/ANGLES).cos()) for k in range(ANGLES)])
        # Arb may floor infinitesimally below an exact integer; use endpoints.
        hi = np.array([ceil_ball(SCALE*(2*PI*n*k/ANGLES).cos()) for k in range(ANGLES)])
        assert np.abs(c).max().item() <= SCALE+1 and np.abs(hi).max().item() <= SCALE+1
        assert np.abs(g).max().item() < 4*GRAM_SCALE
        x = g[:,:,None]
        products = np.minimum.reduce([x*c,x*hi,(x+1)*c,(x+1)*hi])
        cross = (2*products)//SCALE
        diag = g.diagonal().copy().tolist()
        # Moving two longitudes from their anchors, after projection.
        angular_err = [ceil_ball(PI*n*ceil_sqrt(max(0,h+1))/ANGLES) for h in diag]
        tables.append((diag,cross,angular_err))
    return differences,tables


def root_lower(a):
    """Vector integer square root lower bound; verify the proposed roots exactly."""
    a = np.maximum(a,0)
    assert a.max().item() < 36*GRAM_SCALE
    root = np.sqrt(a).astype(np.int64)
    assert np.all((0 <= root) & (root <= 6*SCALE))
    root -= root*root > a
    assert np.all(root*root <= a)
    return root


def mercator_upper(right):
    s = arb(right)/1000
    u = (s/(1+(1-s*s).sqrt()))**4
    # Half the dilogarithm, with a geometric tail after term 12.
    bound = (sum(u**k/k**2 for k in range(1,13)) + u**13/(169*(1-u)))/2
    return ceil_ball(GRAM_SCALE*bound)


def cover(left,right):
    zg,ze,grams,re = field_tables(left,right)
    differences,tables = angle_tables(grams)
    upper = mercator_upper(right)
    minimum = None
    zonal_count = full_count = failed = 0
    example = None
    for idx in itertools.combinations_with_replacement(range(LATITUDES),3):
        i,j,k = idx
        v = [0,i+1,j+1,k+1]
        zsum = sum(zg[h,l].item() for h in v for l in v)
        z = max(0,math.isqrt(max(0,zsum))-sum(ze[h] for h in v))**2
        if z-upper > GRAM_SCALE//1000:
            zonal_count += 1
            gap = z-upper
        else:
            full_count += 1
            lower = np.full((ANGLES,ANGLES),z-upper,dtype=np.int64)
            for m,(diag,cross,ae) in enumerate(tables):
                q = (diag[i]+diag[j]+diag[k] + cross[i,j,:,None] +
                     cross[i,k,None,:] + cross[j,k][differences])
                err = sum(re[m][h] for h in idx) + ae[j]+ae[k]
                lower += np.maximum(0,root_lower(q)-err)**2//(8*(m+1)**2)
                if lower.min().item() > GRAM_SCALE//1000:
                    break
            gap = lower.min().item()
            if gap <= 0:
                failed += int(np.count_nonzero(lower<=0))
                if example is None:
                    example = idx
        minimum = gap if minimum is None else min(minimum,gap)
    assert zonal_count+full_count == math.comb(LATITUDES+2,3)
    print(f's=[{left}/1000,{right}/1000] zonal={zonal_count} angular_triples={full_count} '
          f'angular_boxes={full_count*ANGLES**2} failed={failed} min_units={minimum} example={example}',flush=True)
    return minimum,failed,zonal_count,full_count


def main():
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled")
    global PI
    flint.ctx.prec = 96
    PI = arb.pi()
    print('Python',platform.python_version(),'python-flint',flint.__version__,'FLINT',flint.__FLINT_VERSION__,
          'NumPy',np.__version__,platform.platform(),flush=True)
    print('kappa=3 panels',PANELS,'latitude cells',LATITUDES,'angle cells per circle',ANGLES,
          'modes',MODES,'Arb bits',flint.ctx.prec,'unit 1/'+str(GRAM_SCALE),flush=True)
    start = time.monotonic()
    results = [cover(i,i+2) for i in range(700,710,2)]
    minimum = min(r[0] for r in results)
    failed = sum(r[1] for r in results)
    leaves = sum(r[2]+ANGLES**2*r[3] for r in results)
    print(f'coverage=[7/10,71/100] slabs={len(results)} leaves={leaves} unresolved={failed} '
          f'minimum={minimum}/{GRAM_SCALE} runtime_seconds={time.monotonic()-start:.3f}',flush=True)
    return failed == 0 and minimum > 0


if __name__ == '__main__':
    try:
        ok = main()
    except Exception:
        traceback.print_exc()
        ok = False
    print('PASS' if ok else 'FAIL',flush=True)
    sys.exit(0 if ok else 1)
