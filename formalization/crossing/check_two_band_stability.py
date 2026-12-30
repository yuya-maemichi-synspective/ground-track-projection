#!/usr/bin/env python3
"""Certify transverse Hessian blocks of the symmetric cap family near its Mercator crossing.
Optimizer coordinates are enclosed via strong convexity and interval gradient residuals.
SciPy only supplies rational anchors; no numerical optimization claim is trusted.
"""
from fractions import Fraction as Q
import numpy as np
from transverse_certificate import V,rat,PI,U
from mixed_projection_certificate import sqrt,log,mean
from check_four_point_competitor import prerequisites,geom,iv,scalar
from check_two_band_comparison import atan_pos
from explore_two_band_points import opt

def gradient(s,rho,c,n=32768):
    p=rat(rho*rho);q=rat(c*c);v=rat(rho*c)
    _,x,R,_=geom(s,n);a=2*q-1;d=sqrt(1-a.sq());gq=mean(atan_pos(R*d/(1-a*R))/d)/2
    b=sqrt(p-v.sq())
    def I(y):
        I0=atan_pos(y*b/(1+v*y))/b
        I1=(log(1+2*v*y+p*y.sq())-2*v*I0)/(2*p)
        return I0,I1
    i0,i1=I(V(1));j0,j1=I(R)
    gv=-(i0+mean(j0))/2
    gp=-(mean(log(1-p/R)+log(1-p*R))+2*log(1-p))/(8*p)-(i1+mean(j1))/4
    ep=gp+gv*v/(2*p);eq=gq+gv*v/(2*q)
    # G(p,q)=W(p,q,sqrt(pq)) strongly convex with weighted metric.
    # Li2''(z)>=1/2; D_cc(R,a)>=R^2/16 for a>=-1.
    mp=(mean(1/R.sq()+R.sq())/16+rat(Q(1,8))).l
    mq=(mean(R.sq())/16).l
    E0=ep.sq()/V(mp)+eq.sq()/V(mq);E=sqrt(V(np.maximum(0,E0.l),E0.h))
    dp=(E/sqrt(V(mp))).h;dq=(E/sqrt(V(mq))).h
    P=p+V(-dp,dp);Qv=q+V(-dq,dq)
    assert scalar(P.l)>0 and scalar(Qv.l)>0 and scalar(Qv.h)<1
    return P,Qv

def transverse(s,p,q,n=4096):
    _,x,R,_=geom(s,n);rho=sqrt(p);c=sqrt(q);h=1/(PI*s);a=2*q-1
    M=mean(log(1+x));G=-mean(log(1-x.sq()))/2;k=-2+4*h*(2*log(4*s)-M)
    Pe=mean((1-R.sq())/(1-2*a*R+R.sq()));Pc=(1+p)/(1-p)
    Np=1+2*rho*c+p;Nm=1+2*rho*c*R+p*R.sq()
    Pp=(1-p)/Np;Pm=mean((1-p*R.sq())/Nm);Px=(Pp+Pm)/2
    Je=rho/Np;Jm=mean(rho*R/Nm)
    ed=k/16+(-2*h*M+2*h*log(4*(1-q))+Pe-1)/8+2*(2*h*G+2*h*log(Np)+Px-1)/8
    ep=ed+Pe/8;em=ed-Pe/8
    cp=mean((p/R)/(1-p/R)+(p*R)/(1-p*R))/4+(Px-1)/4
    cross=(Pm-Pp)/8
    ell=(2-Pc-Px)/4
    mix=sqrt(1-q)*(Jm-Je)/4
    twist=(1-Px)/2
    # Non-family blocks: (+,-) indexing is explained in the research note.
    return [ep, cp, ep*cp-cross.sq(),em,ell,em*ell-mix.sq(),twist]

def run():
    prerequisites();worst=np.full(7,np.inf)
    count=20
    for j in range(count):
        a=Q(778,1000)+Q(j,20000);b=a+Q(1,20000);s=iv(a,b)
        o=opt(float((a+b)/2),n=320);rho=Q(round(o.x[0]*10**8),10**8);c=Q(round(o.x[1]*10**8),10**8)
        p,q=gradient(s,rho,c);B=transverse(s,p,q);l=np.array([scalar(x.l) for x in B]);assert np.all(l>0),(a,b,p,q,l)
        worst=np.minimum(worst,l)
    print('TRANSVERSE PASS',count,'intervals 0.778..0.779; component lower bounds',worst,flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    run()
