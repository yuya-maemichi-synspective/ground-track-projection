#!/usr/bin/env python3
"""Counterexample to Mercator optimality below the two-ring family transition.

A fixed p2 configuration: two equatorial points at longitudes +/- arccos(2/5),
and points at sine latitudes +/-15/16, both at longitude pi.
Use the established interval backend and logarithm/quadrature helpers. No
optimization, special-function floating-point evaluations, or numerical
integration error estimates are trusted in the proof. IEEE-754 assumptions
are as in the dependency modules.
"""
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from transverse_certificate import V, D, U, rat, PI, sinv, arithmetic_checks
from mixed_projection_certificate import sqrt, log, mean, LN2

START=Q(39,50)
END=Q(83,100)
W2=rat(Q(1,31))
W=sqrt(W2)
C=Q(2,5)
CE=2*C*C-1
CX=-C

def iv(l,h):
    return V(rat(l).l,rat(h).h)

def scalar(x):
    return float(np.asarray(x).item())

@lru_cache(None)
def phases(n):
    assert n>0 and n&(n-1)==0
    k=np.arange(n,dtype=float)
    return sinv(PI/2*V(k/n,(k+1)/n))

@lru_cache(None)
def coeff(c,n,add_one=False):
    # Exact Chebyshev coefficients: cos(j theta)=T_j(c).
    a,b=Q(1),c
    ans=[]
    for j in range(1,n+1):
        ans.append(rat((b+int(add_one))/(j*j)))
        a,b=b,2*c*b-a
    return ans

def series(r,c,n=128,add_one=False):
    """Re Li2(r exp(i arccos c)), optionally plus Li2(r).

    |sum_{j>n} T_j(c) r^j/j^2| <= r^(n+1)/n.
    For the sum with Li2(r) all coefficients are nonnegative and <=2/j^2.
    Positive real Li2 has nonnegative tail too.
    """
    assert -1<=c<=1 and np.all(r.l>=0) and np.all(r.h<=1)
    p=V(0)
    for v in reversed(coeff(c,n,add_one)):
        p=r*(p+v)
    tail=(r**(n+1)/n).h
    if add_one:
        return p+V(0,U(2*tail))
    if c==1:
        return p+V(0,tail)
    return p+V(-tail,tail)

def mercator(s,n=32):
    q=s/(1+sqrt(1-s.sq()));return series(q**4,Q(1),n)/2

def geom(s,n):
    Z=phases(n);x=s*Z
    a=(1-x)/(1+x)
    # Analytic bound a<=1, including the equator endpoint.
    a=V(a.l,np.minimum(1,a.h))
    f=(3*log(1+x)+log(1-x))/4
    return Z,x,a,f

def variance(s,n=8192,terms=256):
    _,x,a,f=geom(s,n)
    # a fixed center reduces interval dependency; its value is immaterial.
    mu=mean(f);f=f-V((mu.l+mu.h)/2)
    zonal=mean(f.sq())-mean(f).sq()
    eq=series(a,CE,terms,True)/4
    caps=(series(W2/a,Q(1),32)+series(W2*a,Q(1),32))/8
    cap_pair=series(W2,Q(1),32)/4
    cross=(series(W,CX,32)+series(W*a,CX,32))/2
    return zonal+mean(eq+caps+cap_pair+cross)

def derivative_upper(sl,sh,n=1024):
    s=iv(sl,sh);Z,x,a,f=geom(s,n)
    d=Z*(rat(Q(1,2))-x)/(1-x.sq())
    # The equatorial combination and the south-cap self term are
    # nonincreasing in s. Omit their nonpositive derivatives.
    zonal=2*(mean(f*d)-mean(f)*mean(d))
    b=W2/a
    cap=-Z*log(1-b)/(4*(1-x.sq()))
    v=W*a
    cross=Z*log(1+2*rat(C)*v+v.sq())/(2*(1-x.sq()))
    q=s/(1+sqrt(1-s.sq()))
    dm=-2*log(1-q**4)/(s*sqrt(1-s.sq()))
    return zonal+mean(cap+cross)-dm

def prerequisites():
    arithmetic_checks()
    # The logarithm helper uses a 17-term atanh series after binary
    # range reduction; verify its remainder and log(2) enclosure.
    t=Q(1,3)
    p=2*sum((t**(2*k+1)/Q(2*k+1) for k in range(40)),Q(0))
    tail=2*t**81/(81*(1-t*t))
    assert Q('0.69314718055994530941723212145817656')<p<p+tail<Q('0.69314718055994530941723212145817658')
    assert 2*t**35/(35*(1-t*t))<Q(1,2**59)
    assert Q.from_float(scalar(LN2.l))<=p and p+tail<=Q.from_float(scalar(LN2.h))
    assert 0<START<END<Q(15,16)<1
    print('ARITHMETIC AND GEOMETRY PASS',flush=True)

def run():
    prerequisites()
    s=rat(START);v=variance(s);m=mercator(s);gap=v-m
    print('WITNESS',str(START),'variance',v,'Mercator',m,'gap',gap,flush=True)
    assert scalar(gap.h)<0
    print('WITNESS PASS upper',scalar(gap.h),flush=True)
    count=20;worst=-np.inf
    for j in range(count):
        sl=START+(END-START)*j/count;sh=START+(END-START)*(j+1)/count
        g=derivative_upper(sl,sh)
        h=scalar(g.h);assert np.isfinite(h) and h<0,(sl,sh,g)
        worst=max(worst,h)
        print('DERIVATIVE PASS',str(sl),str(sh),'upper',h,flush=True)
    print('ALL PASS',count,'intervals; uniform derivative upper',worst,flush=True)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    run()
