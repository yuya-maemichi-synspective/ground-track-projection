#!/usr/bin/env python3
"""Endpoint certificate for two band points, s <= 59/100.
Uses the existing binary64 interval backend; no optimizer in the proof.
The pair table bounds the sum of two nonnegative binomial test functions.
"""
import numpy as np
from fractions import Fraction as F
from math import comb
from transverse_certificate import V,D,U,rat,PI,sinv,arithmetic_checks
from mixed_projection_certificate import phase,sqrt,mean
from mercator_bound_check import lower_table
S=F(59,100)
NR=8192 # must match the singleton table
NA=512
NP=1024

def cos_grid(n):
    # delta in [k*pi/NA,(k+1)*pi/NA], fold n*delta to [0,pi].
    k=np.arange(NA+1,dtype=np.int64)*n
    q=k%(2*NA); q=np.minimum(q,2*NA-q)
    a=NA-2*q
    v=sinv(PI/2*V(np.abs(a)/NA))
    l=np.where(a<0,-v.h,v.l);h=np.where(a<0,-v.l,v.h)
    lo=np.minimum(l[:-1],l[1:]);hi=np.maximum(h[:-1],h[1:])
    # Include any interior extrema at an integer multiple of pi.
    start=k[:-1];end=k[1:];first=(start+NA-1)//NA;last=end//NA
    hit=first<=last
    lo=np.where(hit&((first%2==1)|(last>first)),-1,lo)
    hi=np.where(hit&((first%2==0)|(last>first)),1,hi)
    return V(np.maximum(0,D(1+lo)),np.minimum(2,U(1+hi)))

def pair_table():
    # B_pair(r) uses both selected radii >= r. For each m the min over
    # angular cells is a lower bound for the exact angular minimum.
    result=np.zeros(NP+1)
    angles=[cos_grid(n) for n in range(1,41)]
    for m in (32,40):
        c=[rat(F(comb(2*m,m+n),comb(2*m,m))) for n in range(1,m+1)]
        den=V(0)
        for n in range(1,m+1):den=den+2*(n*c[n-1]).sq()*angles[n-1]
        assert np.all(den.h>0)
        for i in range(0,NP+1,128):
            r=V(np.arange(i,min(i+128,NP+1),dtype=float)[:,None]/NP)
            p=V(0)
            for n in range(m,0,-1):p=r*(p+2*c[n-1]*angles[n-1])
            z=V(np.maximum(0,(p-2).l))
            val=(z.sq()/V(den.h)).l.min(axis=-1)
            result[i:i+len(val)]=np.maximum(result[i:i+len(val)],val)
    # Each exact bound is nondecreasing in r, so previous lower bounds
    # remain valid at larger radii even if arithmetic enclosures fluctuate.
    return np.maximum.accumulate(np.maximum(result,0))

def mercator_upper():
    s=rat(S);q=s/(1+sqrt(1-s.sq()));z=q**4;p=V(0)
    for k in range(12,0,-1):p=z*(p+rat(F(1,k*k)))
    return float(((p+z**13/(169*(1-z)))/2).h)

def check():
    arithmetic_checks();single=lower_table();pair=pair_table();upper=mercator_upper()
    s=rat(S);N=256;P=1024
    x=s*phase(P);H=(1+x)/(1-x)
    # Uniform latitude grid; for any box use the lower radius at each panel.
    j=np.arange(N,dtype=float)[:,None];xi=V(2*j/N-1,2*(j+1)/N-1)
    y=s*xi;J=(1+y)/(1-y)
    rr=np.minimum((H/J).l,(J/H).l)
    r=sqrt(V(rr)).l;idx=np.floor(r*NR).astype(int)
    assert np.all((0<=idx)&(idx<=NR)) and np.all(idx/NR<=r)
    # Use symmetry and exchange: 0 <= xi_b <= 1, -xi_b <= xi_c <= xi_b.
    # Full grid rectangle cells meeting this triangular region; include
    # cells crossing either diagonal. Every pair is equivalent to one here.
    count=0;minimum=1.;arg=None
    for i in range(N//2,N):
        js=np.arange(N-1-i,i+1)
        p=idx[i];q=idx[js]
        v=np.maximum(single[np.maximum(p,q)],pair[np.minimum(p,q)//(NR//NP)])
        gap=D((mean(V(v))/8).l[:,0]-upper)
        k=int(np.argmin(gap))
        if gap[k]<minimum:minimum=float(gap[k]);arg=(i,int(js[k]))
        count+=len(js)
        assert np.all(np.isfinite(gap)) and np.all(gap>0),(i,gap.min(),arg)
    print('COVERAGE PASS',count,'latitude boxes;',P,'phase panels;',NA,'angular panels')
    print('MERCATOR UPPER',upper)
    print('LOWER GAP PASS',minimum,'box',arg)
    print('ALL PASS s <=',S)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    check()
