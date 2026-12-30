#!/usr/bin/env python3
"""Existence bracket for a crossing of the infimum of the pole-triangle
family and Mercator. Does not certify uniqueness of the zero or of a minimizer."""
from fractions import Fraction as F
import numpy as np
from transverse_certificate import V,rat
from mixed_projection_certificate import phase,atanh,log,mean
from check_four_point_competitor import prerequisites,mercator,series
from check_triangle_gap import absiv,certify

def exact_enclosure(s,xi,n=8192,terms=128):
    x=s*phase(n);T=atanh(x);t=atanh(s*xi)
    f=(T+3*absiv(T-t))/4+log(1-x.sq())/2
    mu=mean(f);f-=V((mu.l+mu.h)/2)
    H=(1+x)/(1-x);J=(1+s*xi)/(1-s*xi);A=H/J;B=J/H
    R=V(np.minimum(A.l,B.l),np.minimum(1,np.minimum(A.h,B.h)))
    z=R**3;z=V(np.maximum(0,z.l),np.minimum(1,z.h))
    return mean(f.sq())-mean(f).sq()+mean(series(z,F(1),terms))/8

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    prerequisites();total=0;worst=np.inf
    for k in range(3116,3128):
        l=F(k,4000);h=F(k+1,4000);ok,c,m,un=certify(l,h,n=8192,maxdepth=14)
        print('lower',l,h,ok,c,m,'unresolved',len(un),flush=True)
        assert ok
        total+=c;worst=min(worst,m)
    # Rational normalized latitude xi=sin(latitude)/s, longitude differences 2pi/3.
    s=F(157,200);xi=F(17,50);gap=exact_enclosure(rat(s),rat(xi))-mercator(rat(s))
    print('fixed competitor upper',s,xi,gap,flush=True);assert gap.h.item()<0
    print('PASS',total,worst,flush=True)
