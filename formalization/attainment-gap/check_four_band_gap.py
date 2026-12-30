#!/usr/bin/env python3
"""Interval certificate for four cone points in the closed band."""
import ctypes
import itertools
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import time
import traceback

import flint
from flint import arb
import numpy as np

K = 16384                 # field scale
P = 256                   # equal phase panels
M = 48                    # grid vertices per longitude circle
W = (144,36,16,9)         # 144/n^2 for n = 1,...,4
TARGET = K*K//256
LEVELS = (8,16,32,64,128)
HERE = Path(__file__).resolve().parent


def floor(x):
    return int(x.lower().floor().unique_fmpz())


def ceil(x):
    return int(x.upper().ceil().unique_fmpz())


def ceil_sqrt(n):
    r = math.isqrt(n)
    return r + (r*r < n)


def lower_root(a):
    a = np.maximum(a,0)
    assert np.all(a < 2**55)
    v = np.sqrt(a).astype(np.int64)
    assert np.all((v>=0) & (v<2**29))
    v -= v*v>a
    assert np.all((v*v<=a) & (a<(v+1)**2))
    return v


def model(values):
    lo = np.array([floor(K*x) for x in values],dtype=np.int64)
    hi = np.array([ceil(K*x) for x in values],dtype=np.int64)
    assert np.all((lo<=hi) & (lo>=-2*K) & (hi<=2*K))
    m = (lo+hi)//2
    err2 = (np.sum((hi-m)**2).item()+P-1)//P
    return m, ceil_sqrt(err2)


def native_minimum(directory):
    library = Path(directory)/'angles.so'
    cc = os.environ.get('CC','cc')
    print('C compiler',subprocess.check_output([cc,'--version'],text=True).splitlines()[0],flush=True)
    subprocess.run([cc,'-O2','-std=c99','-shared','-fPIC',str(HERE/'four_band_angles.c'),
                    '-o',str(library)],check=True)
    routine = ctypes.CDLL(str(library)).grid_minima
    ptr32 = np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
    ptr64 = np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
    routine.argtypes = [ctypes.c_int]*3+[ptr32]+[ptr64]*4
    routine.restype = None
    return routine


class Slab:
    def __init__(self,left,right):
        self.s = (arb(left)/1000).union(arb(right)/1000)
        edges = [(arb.pi()*(arb(i)/P-arb(1)/2)).sin() for i in range(P+1)]
        self.T = [self.ordinate(a.union(b)) for a,b in zip(edges,edges[1:])]
        self.bg,self.bgerr = model([-t.cosh().log() for t in self.T])
        s = arb(right)/1000
        z = (s/(1+(1-s*s).sqrt()))**4
        self.upper = ceil(K*K*(sum(z**k/k**2 for k in range(1,13))+
                               z**13/(169*(1-z)))/2)
        self.cosine = []
        for n in range(1,5):
            row = [floor(K*(2*arb.pi()*n*min(k,M-k)/M).cos()) for k in range(M)]
            assert min(row)>=-K-1 and max(row)<=K
            self.cosine.append(np.array(row,dtype=np.int64))

    def ordinate(self,x):
        y = self.s*x
        return y.lower().atanh().union(y.upper().atanh())

    def tables(self,L):
        zonal,ze = [self.bg],[self.bgerr]
        modes = [[] for _ in W]
        ae = []
        for j in range(L):
            xi = (arb(2*j)/L-1).union(arb(2*j+2)/L-1)
            t = self.ordinate(xi)
            d = [abs(v-t) for v in self.T]
            m,e = model([v/4 for v in d])
            zonal.append(m); ze.append(e)
            errsum = 0
            for n,w in enumerate(W,1):
                r = [(-n*v.upper()).exp().union((-n*v.lower()).exp()) for v in d]
                m,e = model(r)
                assert np.all((0<=m)&(m<=2*K))
                modes[n-1].append(m)
                errsum += w*e*e
            ae.append(ceil_sqrt((errsum+1151)//1152))
        zvec = np.array(zonal)
        sums = zvec.sum(axis=1)
        zg = (P*(zvec@zvec.T)-sums[:,None]*sums[None,:])//P**2
        diag = np.zeros(L,dtype=np.int64)
        kernels = np.zeros((L,L,M),dtype=np.int64)
        curvature = np.zeros((L,L),dtype=np.int64)
        for w,rows,c in zip(W,modes,self.cosine):
            v = np.array(rows)
            dot = v@v.T
            diag += np.diag(dot)*w
            # Round each contribution down before adding, including when
            # the cosine is negative. All dot products are nonnegative.
            assert dot.max().item()*w*(K+1) < 2**63
            kernels += ((dot[:,:,None]*w)*c)//(4*144*P*K)
            curvature += (dot+P-1)//P
        diag //= (8*144*P)
        assert np.abs(kernels).max().item()<8*K*K
        return (zg,np.array(ze),np.array(ae),diag,
                np.ascontiguousarray(np.concatenate((kernels,kernels),axis=2)),
                np.ascontiguousarray(kernels.min(axis=2)),curvature)

    def certify_level(self,L,boxes,routine):
        zg,ze,ae,diag,kernels,pair_min,cv = self.tables(L)
        cells = np.ascontiguousarray(boxes,dtype=np.int32).reshape(-1,4)
        zidx = np.column_stack((np.zeros(len(cells),dtype=np.int32),cells+1))
        zvar = sum(zg[i,j] for i in zidx.T for j in zidx.T)
        z = np.maximum(0,lower_root(zvar)-ze[zidx].sum(axis=1))**2
        gap = z-self.upper
        active = np.flatnonzero(gap<=TARGET)
        zonal_count = len(cells)-len(active)
        if active.size:
            a = np.ascontiguousarray(cells[active])
            aerr = ae[a].sum(axis=1)
            diagonal = diag[a].sum(axis=1)
            # Only three free longitudes. Bound their three pure second
            # derivatives by the sums of pair Gram entries divided by four.
            total = sum(cv[a[:,j],a[:,i]] for j in (1,2,3) for i in range(4) if i!=j)
            # (2*pi/M)^2/32 < 5/(4*M^2), since pi^2 < 10.
            loss = (5*total+4*M*M-1)//(4*M*M)
            need = np.maximum(0,self.upper+TARGET-z[active])
            limit = (lower_root(need)+1+aerr)**2 + loss - diagonal
            vertex = np.empty(len(a),dtype=np.int64)
            routine(L,M,len(a),a,kernels,pair_min,np.ascontiguousarray(limit),vertex)
            ruled = vertex>=limit
            passed = active[ruled]
            az = np.maximum(0,lower_root(vertex[ruled]+diagonal[ruled]-loss[ruled])-aerr[ruled])**2
            gap[passed] += az
            assert np.all(gap[passed]>TARGET)
        failed = cells[gap<=TARGET]
        ok = gap[gap>TARGET]
        return failed,zonal_count,len(ok)-zonal_count,ok.min().item() if len(ok) else None


def children(failed):
    child = (failed[:,None,:]*2 +
             np.array(list(itertools.product((0,1),repeat=4)),dtype=np.int32)[None,:,:]).reshape(-1,4)
    return child[np.all(child[:,:-1]<=child[:,1:],axis=1)]


def cover(left,right,routine):
    slab = Slab(left,right)
    minimum = None
    boxes = list(itertools.combinations_with_replacement(range(LEVELS[0]),4))
    nz = na = visited = 0
    for L in LEVELS:
        visited += len(boxes)
        failed,z,a,m = slab.certify_level(L,boxes,routine)
        nz += z; na += a
        if m is not None:
            minimum = m if minimum is None else min(minimum,m)
        print(f'  latitude_cells={L} tested={len(boxes)} zonal={z} angular={a} '
              f'refine={len(failed)} min_units={m}',flush=True)
        if not len(failed):
            break
        if L!=LEVELS[-1]:
            boxes = children(failed)
    print(f's=[{left}/1000,{right}/1000] tested={visited} zonal={nz} angular={na} '
          f'unresolved={len(failed)} min_units={minimum}',flush=True)
    return nz,na,len(failed),minimum


def run():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    assert K==2**14 and P==256 and M%2==0
    assert 6*8*K*K < 2**63 and 2*P**2*(2*K)**2 < 2**63
    assert all(b==2*a for a,b in zip(LEVELS,LEVELS[1:]))
    flint.ctx.prec = 96
    start = time.monotonic()
    print('Python',platform.python_version(),'NumPy',np.__version__,'python-flint',
          flint.__version__,'FLINT',flint.__FLINT_VERSION__,platform.platform(),flush=True)
    print(f'kappa=4 modes=4 panels={P} angles={M} field_scale={K} bits={flint.ctx.prec}',flush=True)
    with tempfile.TemporaryDirectory() as directory:
        routine = native_minimum(directory)
        results = []
        for lo in range(650,700,10):
            result = cover(lo,lo+10,routine)
            results.append(result)
            if result[2]:
                break
    z,a,u = [sum(r[i] for r in results) for i in range(3)]
    lower = min((r[3] for r in results if r[3] is not None),default=0)
    print(f'coverage=[650/1000,{lo+10}/1000] slabs={len(results)} zonal={z} angular={a} '
          f'longitude_cells_covered={a*M**3} unresolved={u} minimum={lower}/{K*K} '
          f'runtime_seconds={time.monotonic()-start:.3f}',flush=True)
    return not u and lo==690 and lower>0


if __name__=='__main__':
    try:
        success = run()
    except Exception:
        traceback.print_exc()
        success = False
    print('PASS' if success else 'FAIL',flush=True)
    sys.exit(0 if success else 1)
