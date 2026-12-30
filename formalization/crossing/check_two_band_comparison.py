#!/usr/bin/env python3
"""Certified comparison of the convex family's minimum with Mercator near its crossing.
A supporting hyperplane at rational rho and c bounds the entire feasible cone.
"""
from fractions import Fraction as Q
import numpy as np
from transverse_certificate import V,rat,PI
from mixed_projection_certificate import sqrt,log,mean
from check_four_point_competitor import prerequisites,geom,series,mercator,iv,scalar
from check_two_band_points import atan_small

def atan_pos(x):
    # half-angle reduction works for the bounded positive arguments used here.
    return 2*atan_small(x/(1+sqrt(1+x.sq())))

def evaluate(s,rho,c,n=32768,terms=512):
    p=rat(rho*rho);q=rat(c*c);v=rat(rho*c);w=rat(rho)
    _,x,R,f=geom(s,n);mu=mean(f);f=f-V((mu.l+mu.h)/2)
    zonal=mean(f.sq())-mean(f).sq()
    W=zonal+mean(series(R,2*c*c-1,terms,True)/4+(series(p/R,Q(1),40)+series(p*R,Q(1),40))/8+series(p,Q(1),40)/4+(series(w,-c,40)+series(w*R,-c,40))/2)
    # Gradients of W in (p,q,v), evaluated at the feasible test point.
    a=2*q-1;d=sqrt(1-a.sq());gq=mean(atan_pos(R*d/(1-a*R))/d)/2
    b=sqrt(p-v.sq())
    def I(y):
        I0=atan_pos(y*b/(1+v*y))/b
        I1=(log(1+2*v*y+p*y.sq())-2*v*I0)/(2*p)
        return I0,I1
    i0,i1=I(V(1));j0,j1=I(R)
    gv=-(i0+mean(j0))/2
    gp=-(mean(log(1-p/R)+log(1-p*R))+2*log(1-p))/(8*p)-(i1+mean(j1))/4
    # Convex supporting tangent: -lambda * grad(v-sqrt(pq)) is nonnegative
    # on feasible displacement. The residual affine function gives a global bound.
    lam=-gv;assert scalar(lam.l)>0
    ep=gp-lam*v/(2*p);eq=gq-lam*v/(2*q)
    cap=(1-s)/(1+s)
    # For dp in [-p,cap-p] and dq in [-q,1-q].
    rp=ep*V(-p.h,(cap-p).h);rq=eq*V(-q.h,(1-q).h)
    low=W+rp+rq
    return low,W,ep,eq

def run():
    prerequisites()
    for t,r,c,sgn in [(Q(389,500),Q(19321,100000),Q(441,1000),1),(Q(779,1000),Q(19243,100000),Q(440,1000),-1)]:
        s=rat(t);l,w,ep,eq=evaluate(s,r,c);m=mercator(s,64)
        gap=V((l-m).l,(w-m).h);print('CROSSING COMPARISON',t,'bounds',gap,'residuals',ep,eq,flush=True)
        if sgn==1:assert scalar(gap.l)>0
        else:assert scalar(gap.h)<0
    print('CROSSING BRACKET PASS',flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    run()
