#!/usr/bin/env python3
"""Extend the certified Mercator comparison to the convex family's full parameter range.
Requires earlier global non-attainment through 0.62 and the family classification.
"""
from fractions import Fraction as Q
import numpy as np
from transverse_certificate import V,rat,PI
from mixed_projection_certificate import sqrt,log,mean,LN2
from check_four_point_competitor import prerequisites,geom,series,mercator,iv,scalar
from check_two_band_comparison import evaluate
from check_two_band_stability import gradient
from explore_two_band_points import opt

RHO=Q(19243,100000); C=Q(44,100)

def derivative_upper(s,p,c,n=2048):
    # This upper bound is valid with p,c fixed, also uniformly over their boxes.
    Z,x,R,f=geom(s,n);d=Z*(rat(Q(1,2))-x)/(1-x.sq());rho=sqrt(p)
    zonal=2*(mean(f*d)-mean(f)*mean(d))
    cap=-Z*log(1-p/R)/(4*(1-x.sq()))
    v=rho*R
    cross=Z*log(1+2*c*v+v.sq())/(2*(1-x.sq()))
    q=s/(1+sqrt(1-s.sq()));dm=-2*log(1-q**4)/(s*sqrt(1-s.sq()))
    return zonal+mean(cap+cross)-dm

def pole_value(s,n=8192,terms=256):
    _,x,R,f=geom(s,n);mu=mean(f);f=f-V((mu.l+mu.h)/2)
    z=R.sq()
    z=V(np.maximum(0,z.l),np.minimum(1,z.h))
    return mean(f.sq())-mean(f).sq()+mean(series(z,Q(1),terms))/8

def run():
    prerequisites()
    # The fixed rational anchor is already certified below Mercator at .779.
    worst=-np.inf
    for j in range(21):
        s=iv(Q(779+j,1000),Q(780+j,1000));u=scalar(derivative_upper(s,rat(RHO**2),rat(C)).h)
        assert u<0;worst=max(worst,u)
    print('FIXED COMPETITOR DERIVATIVE PASS .779.. .800',worst,flush=True)
    # Pointwise sign near the crossing along the exact minimizing branch.
    worst=-np.inf
    for j in range(20):
        a=Q(778,1000)+Q(j,20000);b=a+Q(1,20000);s=iv(a,b)
        o=opt(float((a+b)/2),n=320);r=Q(round(o.x[0]*10**8),10**8);c=Q(round(o.x[1]*10**8),10**8)
        p,q=gradient(s,r,c);g=derivative_upper(s,p,sqrt(q));u=scalar(g.h);assert u<0,(a,b,g);worst=max(worst,u)
    print('BRANCH DERIVATIVE PASS .778.. .779',worst,flush=True)
    # Adaptive parameter subdivision for the sign of the GLOBAL family minimum.
    pending=[(Q(62,100),Q(778,1000),0)];count=0;worst=np.inf;maxdepth=0
    while pending:
        a,b,depth=pending.pop();mid=(a+b)/2;s=iv(a,b);o=opt(float(mid),n=160)
        r=Q(round(o.x[0]*10**7),10**7);c=Q(round(o.x[1]*10**7),10**7)
        # Avoid interval dependency on broad parameter boxes; start with narrow boxes.
        if b-a>Q(1,100):good=False
        else:
            n=2048 if a<Q(77,100) else 16384
            terms=128 if n==2048 else 512
            l,w,ep,eq=evaluate(s,r,c,n,terms);margin=scalar((l-mercator(s,64)).l);good=margin>0
        if good:count+=1;worst=min(worst,margin);maxdepth=max(maxdepth,depth)
        else:
            assert depth<18,(a,b,depth,margin if b-a<=Q(1,100) else None)
            pending.extend([(a,mid,depth+1),(mid,b,depth+1)])
    print('FAMILY ABOVE MERCATOR PASS .62.. .778',count,'boxes margin',worst,'maxdepth',maxdepth,flush=True)
    # At high inclinations compare a configuration with the two cap points at the poles.
    worst=np.inf
    for j in range(170):
        a=Q(800+j,1000);b=a+Q(1,1000);s=iv(a,b)
        gap=mercator(rat(a),128)-pole_value(s,2048,128);m=scalar(gap.l)
        assert m>0,(a,b,gap);worst=min(worst,m)
    print('POLE COMPETITOR PASS .8.. .97',worst,flush=True)
    # Tail: f(r)=r/2-log cosh r is 1/2-Lipschitz; r=g+log(1+x).
    # Hence Var f <= (sqrt(Mercator)+ln2/2)^2/4.
    # Li2(R^2) <= (pi^2/6) R^2; R decreases with s.
    s=rat(Q(97,100));M=mercator(s,128);_,_,R,_=geom(s,8192)
    az=PI.sq()/48*mean(R.sq());gap=M-(sqrt(M)+LN2/2).sq()/4-az
    assert scalar(gap.l)>0,(M,az,gap)
    # M -> M-(sqrt(M)+ln2/2)^2/4 is increasing here and beyond.
    assert scalar((3*sqrt(M)-LN2/2).l)>0
    print('POLE TAIL PASS .97..1',gap,flush=True)
    print('ALL ORDERING CHECKS PASS',flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    run()
