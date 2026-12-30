#!/usr/bin/env python3
"""Two-band certificate with coupled physical cap coefficients in modes 1 and 2.

Fields, ordinates and squared norms use integer units 1/K, 1/D and 1/K**2.
See the accompanying verification record for the residual and rounding bounds.
"""
import math
import platform
import sys
import time
import traceback
from functools import lru_cache

import flint
from flint import arb
import numpy as np

N = 24
P = 4096                    # equal phase panels
M = 256                     # cells of the common longitude difference
D = 65536                   # ordinate units
K = 131072                  # field units
X = 16384                   # normalized-ordinate units
R = 4096                    # band-bound radius grid
DEN = 10000                  # s endpoint units
TARGET = K*K//1024         # desired strict margin, in squared field units
MIN_WIDTH = 2               # smallest latitude cell width in units of 1/X


def floor(x):
    return int(x.lower().floor().unique_fmpz())


def ceiling(x):
    return int(x.upper().ceil().unique_fmpz())


def ceil_div(a, b):
    return -((-a)//b)


def root(a):
    """Checked integer floor square roots, using float only as a proposal."""
    assert np.all((0 <= a) & (a < 2**60))
    r = np.sqrt(a).astype(np.int64)
    assert np.all((r >= 0) & (r <= 2**30))
    r = r - (r*r > a)
    assert np.all((r*r <= a) & (a < (r+1)**2))
    return r


def rms_up(v):
    assert np.max(np.abs(v)).item() < 16*K
    a = ceil_div(np.sum(v*v, axis=-1), P)
    r = root(a)
    return r + (r*r < a)


def center(lo, hi):
    assert np.all(lo <= hi)
    m = (lo+hi)//2
    return m, rms_up(hi-m)


def exp_table():
    # exp(-n*d/D), 0 <= d <= 2D. Outward powers with integer arithmetic.
    x = [(-arb(i)/D).exp()*K for i in range(2*D+1)]
    l = np.array([floor(t) for t in x]); h = np.array([ceiling(t) for t in x])
    lo = np.empty((N, len(x)), dtype=np.int32); hi = np.empty_like(lo)
    a,b = l,h
    for i in range(N):
        lo[i],hi[i] = a,b
        a,b = a*l//K, ceil_div(b*h,K)
    return lo,hi


def single_table():
    coeffs = [[arb(math.comb(2*m,m+j))/math.comb(2*m,m) for j in range(1,m+1)]
              for m in (32,40)]
    denom = [sum(((j+1)*v)**2 for j,v in enumerate(row)) for row in coeffs]
    result = []
    for k in range(R+1):
        r = arb(k)/R
        lower = floor(K*K*arb(2).log()**2*r**8/(1+r**2+r**4+r**6))
        for row,den in zip(coeffs,denom):
            z = arb(0)
            for v in reversed(row):
                z = r*(z+v)
            z -= arb(3)/2
            if z > 0:
                lower = max(lower, floor(K*K*z*z/den))
        result.append(max(0,lower))
    return np.array(result,dtype=np.int64)


def angle_table():
    # Each Arb argument covers the entire angular cell.
    angles = [(arb.pi()*k/M).union(arb.pi()*(k+1)/M) for k in range(M)]
    lo,hi = [],[]
    for n in range(1,N+1):
        values = [K*(n*t).cos() for t in angles]
        lo.append([max(-K,floor(v)) for v in values])
        hi.append([min(K,ceiling(v)) for v in values])
    return np.array(lo,dtype=np.int64),np.array(hi,dtype=np.int64)


class Slab:
    def __init__(self,left,right,tables):
        self.left,self.right = left,right
        self.el,self.eh,self.band,self.coslo,self.coshi,edges = tables
        self.s = (arb(left)/DEN).union(arb(right)/DEN)
        self.rows = np.arange(N)[:,None]
        spans = [self.ordinate(a.union(b)) for a,b in zip(edges,edges[1:])]
        self.tlo = np.array([floor(D*t) for t in spans])
        self.thi = np.array([ceiling(D*t) for t in spans])
        z = [-t.cosh().log()*K for t in spans]
        self.zlo = np.array([floor(v) for v in z]); self.zhi = np.array([ceiling(v) for v in z])
        # exp(n(T-b)) with fixed b >= beta, and its exact reflection.
        b = ceiling(D*(arb(right)/DEN).atanh())
        self.cap_radius = arb(17)/16
        assert (arb(b)/D-(arb(left)/DEN).atanh()).exp() < self.cap_radius
        lo,hi = self.power(b-self.thi,b-self.tlo)
        self.even,self.ec = center(lo+lo[:,::-1], hi+hi[:,::-1])
        self.odd,self.es = center(lo-hi[:,::-1], hi-lo[:,::-1])
        assert max(abs(self.even).max(),abs(self.odd).max()) < 4*K
        self.cc = np.sum(self.even**2,axis=1)
        self.ss = np.sum(self.odd**2,axis=1)
        self.nc = root(self.cc//P)-self.ec
        self.ns = root(self.ss//P)-self.es
        assert min(self.nc.min(),self.ns.min()) > 0
        self.gamma = [arb(min(self.nc[i],self.ns[i]).item())**2/(16*(i+1)**2*K*K)
                      for i in range(2)]
        s = arb(right)/DEN
        u = (s/(1+(1-s*s).sqrt()))**4
        self.upper = ceiling(K*K*(sum(u**i/i**2 for i in range(1,13))
                                   +u**13/(169*(1-u)))/2)
        self.fields = lru_cache(maxsize=768)(self.field)
        self.models = lru_cache(maxsize=192)(self.model)

    def ordinate(self,xi):
        v = self.s*xi
        return v.lower().atanh().union(v.upper().atanh())

    def power(self,dlo,dhi):
        assert dlo.min() >= 0 and dhi.max() <= 2*D
        return (self.el[self.rows,dhi].astype(np.int64),
                self.eh[self.rows,dlo].astype(np.int64))

    def field(self,cell):
        l,h = cell
        t = self.ordinate((arb(l)/X).union(arb(h)/X))
        tl,th = floor(D*t),ceiling(D*t)
        dl = np.maximum(0,np.maximum(self.tlo-th,tl-self.thi))
        dh = np.maximum(self.thi-tl,th-self.tlo)
        assert dl.min() >= 0 and dh.max()<=2*D
        radius = self.el[0,dh].astype(np.int64)*R//K
        assert radius.min() >= 0 and radius.max() <= R
        return dl,dh,self.band[radius],dl*K//(4*D),ceil_div(dh*K,4*D)

    def model(self,cell):
        dl,dh,*_ = self.fields(cell)
        lo,hi = self.power(dl,dh)
        m,er = center(lo,hi)
        assert abs(m).max() < 2*K
        # Arbitrary fit coefficients, chosen by integer dot products.
        A = np.rint(K*(np.sum(m*self.even,axis=1)/self.cc)).astype(np.int64)
        B = np.rint(K*(np.sum(m*self.odd,axis=1)/self.ss)).astype(np.int64)
        assert max(abs(A).max(),abs(B).max()) <= 32*K
        q = m-(A[:,None]*self.even+B[:,None]*self.odd)//K
        assert abs(q).max() < 8*K
        size = rms_up(q)
        # Two scalar products bound the component of q in the true cap span.
        def leakage(basis,err,norm):
            dot = ceil_div(abs(np.sum(q*basis,axis=1)),P)
            return ceil_div(dot+size*err,norm)
        lc = leakage(self.even,self.ec,self.nc)
        ls = leakage(self.odd,self.es,self.ns)
        assert max(lc.max(),ls.max()) < 2**28
        leakage_sq = lc**2+ls**2
        leak = root(leakage_sq)
        raw = er+ceil_div(abs(A)*self.ec+abs(B)*self.es,K)+1
        err = raw+leak+(leak**2 < leakage_sq)
        # Enclose the exact even and odd projection coefficients.
        radius = (ceil_div(K*(raw[:2]+lc[:2]),self.nc[:2])
                  +ceil_div(K*(raw[:2]+ls[:2]),self.ns[:2]))
        # Minus sign converts the band projection to the cap cancellation target.
        coeff = np.stack((-(A[:2]+B[:2]), -(A[:2]-B[:2])),axis=1)
        return q,np.sum(q*q,axis=1)//P,err,coeff,radius

    def correction(self, left, right):
        def interval(model,n,cap):
            coeff,rad = model
            mid = coeff[n,cap].item()
            width = rad[n].item()
            return arb(mid-width).union(arb(mid+width))/K

        def cos_product(coefficient, n):
            low,high = floor(K*coefficient),ceiling(K*coefficient)
            assert max(abs(low),abs(high)) < 512*K
            corners = [end*angle for end in (low,high)
                       for angle in (self.coslo[n-1], self.coshi[n-1])]
            return np.minimum.reduce(corners)//K,ceil_div(np.maximum.reduce(corners),K)

        bonus = np.zeros(M,dtype=np.int64)
        for cap in range(2):
            u,v = interval(left,0,cap),interval(right,0,cap)
            p,q = interval(left,1,cap),interval(right,1,cap)
            const = K*(u**2-p)
            l1,h1 = cos_product(2*u*v,1)
            l2,h2 = cos_product(v**2-q,2)
            real_lo = floor(const)+l1+l2
            real_hi = ceiling(const)+h1+h2
            magnitude = np.maximum(0,np.maximum(real_lo,-real_hi))
            assert magnitude.max().item() < 2**30
            denominator = ceiling((self.cap_radius+abs(u)+abs(v))**2/self.gamma[0]
                                  +1/self.gamma[1])
            assert denominator > 0
            bonus += magnitude**2//denominator
        return bonus

    def lower(self,b,c,allow_modes):
        _,_,bb,bl,bh = self.fields(b)
        _,_,bc,cl,ch = self.fields(c)
        m,err = center(self.zlo+bl+cl,self.zhi+bh+ch)
        assert abs(m).max() < 3*K
        sm = np.sum(m).item()
        zsq = (P*np.sum(m*m).item()-sm*sm)//P**2
        z = max(0,math.isqrt(zsq)-err.item())**2
        band = z + np.maximum(bb,bc).sum().item()//(8*P) - self.upper
        if band > TARGET or not allow_modes:
            return band,0
        v,av,ev,*left = self.models(b)
        w,aw,ew,*right = self.models(c)
        cross = np.sum(v*w,axis=1)//P
        assert abs(cross).max() < 64*K*K
        cross = cross[:,None]
        product = np.minimum.reduce([cross*self.coslo,cross*self.coshi,
                                     (cross+1)*self.coslo,(cross+1)*self.coshi])
        anchor = (av+aw)[:,None]+2*product//K
        norms = np.maximum(0,root(np.maximum(0,anchor))-(ev+ew)[:,None])
        az = np.sum(norms**2//(8*(self.rows+1)**2),axis=0)
        plain = z+az-self.upper
        if plain.min().item() > TARGET:
            return plain.min().item(),1
        corrected = plain+self.correction(left,right)
        return corrected.min().item(),2

    def cover(self):
        pending = [((0,X),(-X,X))]
        counts = [0,0,0]; splits = skipped = failed = 0
        margin = None; worst = None
        while pending:
            b,c = pending.pop()
            if c[0] > b[1] or c[1] < -b[1]:
                skipped += 1
                continue
            wb,wc = b[1]-b[0],c[1]-c[0]
            gap,kind = self.lower(b,c,max(wb,wc)<=X//4)
            if gap > TARGET:
                counts[kind] += 1
                if margin is None or gap < margin:
                    margin,worst = gap,(b,c)
            elif max(wb,wc)<=MIN_WIDTH:
                failed += 1
                if failed==1:
                    print('first unresolved',self.left,self.right,b,c,gap,flush=True)
                break
            else:
                splits += 1
                if wb>=wc:
                    mid = (b[0]+b[1])//2
                    pending.extend([((b[0],mid),c),((mid,b[1]),c)])
                else:
                    mid = (c[0]+c[1])//2
                    pending.extend([(b,(c[0],mid)),(b,(mid,c[1]))])
        assert sum(counts)+skipped+failed+len(pending)==splits+1
        self.fields.cache_clear(); self.models.cache_clear()
        return counts,skipped,splits,failed+len(pending),margin,worst


def tables():
    el,eh = exp_table()
    return (el,eh,single_table(),*angle_table(),
            [(arb.pi()*(arb(i)/P-arb(1)/2)).sin() for i in range(P+1)])


def run():
    if not __debug__:
        raise ValueError('Enable Python assertions')
    assert np.dtype(int).itemsize == 8
    flint.ctx.prec = 96
    print('Python',platform.python_version(),'NumPy',np.__version__,'python-flint',
          flint.__version__,'FLINT',flint.__FLINT_VERSION__,platform.platform(),flush=True)
    start = time.monotonic()
    t = tables()
    print(f'kappa=2 modes={N} phase={P} longitude={M} scale={K} latitude_scale={X} '
          f'ordinate_scale={D} radius_grid={R} bits={flint.ctx.prec}',flush=True)
    total = [0,0,0]; minimum = None; failed = 0
    endpoints = list(range(7100,7201,20))
    assert endpoints[0]==7100 and endpoints[-1]==7200 and all(a<b for a,b in zip(endpoints,endpoints[1:]))
    for l,h in zip(endpoints,endpoints[1:]):
        counts,skipped,splits,unresolved,margin,worst = Slab(l,h,t).cover()
        print(f's=[{l}/{DEN},{h}/{DEN}] band={counts[0]} projection={counts[1]} '
              f'coupled={counts[2]} angular_boxes={(counts[1]+counts[2])*M} skipped={skipped} splits={splits} '
              f'unresolved={unresolved} min_units={margin} at={worst}',flush=True)
        total = [a+b for a,b in zip(total,counts)]
        failed += unresolved
        if margin is not None:
            minimum = margin if minimum is None else min(margin,minimum)
        if unresolved:
            break
    print(f'band={total[0]} projection={total[1]} coupled={total[2]} terminal_boxes={total[0]+M*sum(total[1:])} '
          f'unresolved={failed} covered_through={h}/{DEN} minimum={minimum}/{K*K} runtime_seconds={time.monotonic()-start:.3f}',flush=True)
    return failed==0 and minimum is not None and minimum>=16778306 and h==7200


if __name__=='__main__':
    try:
        ok = run()
    except Exception:
        traceback.print_exc()
        ok = False
    print('PASS' if ok else 'FAIL',flush=True)
    sys.exit(0 if ok else 1)
