#!/usr/bin/env python3
"""Verify the improved Mercator non-attainment range s <= 113/200.

Analytic prerequisites: the normalized Fourier representation; the one-root
power-sum inequality; the nonnegative binomial trigonometric test inequality;
monotonicity of |atanh(s*z)-atanh(s*xi)| for fixed z,xi; exterior optimum.
All latitude and phase cells are exact dyadic subdivisions. This checker uses
an existing binary64 outward interval backend and its phase/sqrt/mean helpers.
No optimization or floating-point sampling is used as proof.
"""
from fractions import Fraction as F
from math import comb
import numpy as np
from transverse_certificate import V, D, rat, arithmetic_checks
from mixed_projection_certificate import phase, sqrt, mean

S = F(113,200)
N_R = 8192
N_XI = 1024
N_PHASE = 2048
DEGREES = (32,40)

def lower_table():
    # Each radius is a dyadic point; monotonicity permits lookup from below.
    r = V(np.arange(N_R+1,dtype=float)/N_R)
    r2 = r.sq()
    # ln 2 > 69/100, e.g. the first two terms of 2 atanh(1/3).
    assert F(2,3)+F(2,81)>F(69,100)
    lower=(rat(F(69,100)**2)*r**8/(1+r2+r2**2+r2**3)).l
    for m in DEGREES:
        c=[F(comb(2*m,m+k),comb(2*m,m)) for k in range(1,m+1)]
        denom=sum((k*v)**2 for k,v in enumerate(c,1))
        p=V(0)
        for v in reversed(c):p=r*(p+rat(v))
        d=V(np.maximum(0,(p-rat(F(3,2))).l))
        lower=np.maximum(lower,(d.sq()/rat(denom)).l)
    return np.maximum(lower,0)

def mercator_upper():
    s=rat(S);q=s/(1+sqrt(1-s.sq()));z=q**4
    p=V(0)
    for k in range(12,0,-1):p=z*(p+rat(F(1,k*k)))
    return ((p+z**13/(169*(1-z)))/2).h

def check():
    arithmetic_checks()
    table=lower_table();s=rat(S);upper=mercator_upper()
    x=s*phase(N_PHASE);H=(1+x)/(1-x)
    minimum=1.;arg=None
    # Reflection reduces the band-latitude domain to [0,1].
    for i in range(0,N_XI,32):
        j=np.arange(i,min(i+32,N_XI),dtype=float)[:,None]
        xi=V(j/N_XI,(j+1)/N_XI);y=s*xi;J=(1+y)/(1-y)
        rr=np.minimum((H/J).l,(J/H).l)
        assert np.all(rr>0)
        # sqrt lower bound, then floor to a dyadic radius grid. Multiplication
        # by N_R is exact binary scaling for these normal floating values.
        radius=sqrt(V(rr)).l
        idx=np.floor(radius*N_R).astype(int)
        assert np.all((0<=idx)&(idx<=N_R))
        assert np.all(idx/N_R<=radius)
        lower=(mean(V(table[idx]))/8).l[:,0]
        gap=D(lower-upper)
        k=int(np.argmin(gap))
        if gap[k]<minimum:minimum=float(gap[k]);arg=i+k
        assert np.all(np.isfinite(gap)) and np.all(gap>0), (i,gap.min())
    print('COVERAGE PASS',N_XI,'latitude cells,',N_PHASE,'phase panels per cell')
    print('MERCATOR UPPER',float(upper))
    print('LOWER GAP PASS',minimum,'latitude cell',arg)
    print('ALL PASS s <=',S)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    check()
