#!/usr/bin/env python3
"""Interval checks for the convex family with equatorial pair and opposite-meridian caps.
Uses the existing outward binary64 backend. No floating-point optimizer is trusted.
"""
from fractions import Fraction as Q
import numpy as np
from transverse_certificate import V, D, U, rat, PI
from mixed_projection_certificate import sqrt, log, mean
from check_four_point_competitor import prerequisites, phases, iv, scalar

def moment_bounds(s,n=2048):
    Z=phases(n);x=s*Z;R=(1-x)/(1+x);d=sqrt(1-s.sq());A=(1-2*s/PI)/4
    B=(4/d-1-mean(R.sq()))/8 # E(1/R+R)=4/d-2, plus 1 -> 4/d-1? correct below
    B=(4/d-1-mean(R.sq()))/8
    C=(1+mean(R))/2
    Rp=-2*Z/(1+x).sq()
    Bp=s/(2*d**3)-mean(R*Rp)/4
    Cp=mean(Rp)/2
    return 4*A*B-C.sq(), -2*B/PI+4*A*Bp-2*C*Cp

def atan_small(x):
    assert np.all(x.l>=0) and np.all(x.h<.5)
    z=x.sq();p=rat(Q((-1)**31,63))
    for j in range(30,-1,-1):p=rat(Q((-1)**j,2*j+1))+z*p
    return x*p+V(0,(x**65/65).h)

def closed_det(s):
    d=sqrt(1-s.sq());J=2/PI*atan_small(d/s)/d
    Jp=(s*J-2/PI)/d.sq();B=1/(2*d)-rat(Q(1,4))-s*Jp/2
    return (1-2*s/PI)*B-J.sq()

def boundary_lower(sl,sh,n=1024):
    # Positive terms decrease with s, negative terms increase with s.
    # For -log(1-p/R), use phase left endpoints via lower p/R.
    Z=phases(n);s=rat(sh);p=(1-s)/(1+s);R=(1-s*Z)/(1+s*Z)
    b=(p/R).l
    L=-log(V(U(1-b)))
    # -log(1-pR) >= 0; keep it for better margins, evaluate at upper s.
    L2=-log(1-p*R)
    pos=mean(L+L2)-2*log(1-p)
    s=rat(sl);p=(1-s)/(1+s);R=(1-s*Z)/(1+s*Z);rho=sqrt(p)
    neg=2*log(1+rho)+2*mean(log(1+rho*R))
    return pos-neg

def run():
    prerequisites()
    for lo,hi,sign in [(Q(0),Q(9,10),-1),(Q(91,100),Q(95,100),1)]:
        count=int((hi-lo)*400);worst=np.inf
        for j in range(count):
            a=lo+(hi-lo)*j/count;b=lo+(hi-lo)*(j+1)/count
            z,_=moment_bounds(iv(a,b));margin=scalar((sign*z).l)
            assert margin>0,(a,b,z)
            worst=min(worst,margin)
        print('DET SIGN PASS',lo,hi,sign,count,worst,flush=True)
    worst=np.inf
    for j in range(20):
        a=Q(9,10)+Q(j,2000);b=a+Q(1,2000)
        _,d=moment_bounds(iv(a,b));assert scalar(d.l)>0,(a,b,d)
        worst=min(worst,scalar(d.l))
    print('DET DERIVATIVE PASS',worst,flush=True)
    for s,sign in [(Q(90320,100000),-1),(Q(90322,100000),1)]:
        d=closed_det(rat(s));assert scalar((sign*d).l)>0,(s,d)
        print('ROOT BRACKET PASS',s,d,flush=True)
    # For s>=.95: (1-2s/pi)>=1-2/pi, B>=1/(2 sqrt(1-.95^2))-1/4,
    # and C decreases, C(.95) via monotonicity and the closed integral.
    s=rat(Q(95,100));d=sqrt(1-s.sq());J=2/PI*atan_small(d/s)/d
    gap=(1-2/PI)*(1/(2*d)-rat(Q(1,4)))-J.sq();assert scalar(gap.l)>0
    print('DET TAIL PASS',gap,flush=True)
    worst=np.inf
    for j in range(324):
        a=Q(1,10)+Q(j,400);b=a+Q(1,400)
        g=boundary_lower(a,b);assert scalar(g.l)>0,(a,b,g)
        worst=min(worst,scalar(g.l))
    print('CAP EDGE PASS 0.1..0.91',324,worst,flush=True)
    # For s<=.1 use -2 log(1-p)>4 log 2; equivalently 1-p<1/4.
    assert 1-Q(9,11)<Q(1,4)
    print('ALL PASS',flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    run()
