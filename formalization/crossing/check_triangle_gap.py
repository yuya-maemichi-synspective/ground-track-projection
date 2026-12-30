#!/usr/bin/env python3
"""Outward interval lower bounds on the complete pole-triangle family.
All boxes use rational dyadic subdivisions; phase integral enclosed by Riemann panels.
Only nonnegative Li2 series terms are needed for the lower bound.
"""
import numpy as np
from fractions import Fraction as F
from transverse_certificate import V,D,U,rat
from mixed_projection_certificate import phase,atanh,log,mean
from check_four_point_competitor import prerequisites,mercator,series

def absiv(a): return V(np.maximum(0,np.maximum(a.l,-a.h)),np.maximum(-a.l,a.h))
def variance(s,xi,n=2048,terms=48):
    x=s*phase(n); T=atanh(x); t=atanh(s*xi)
    f=(T+3*absiv(T-t))/4+log(1-x.sq())/2
    m=mean(f); f-=V((m.l+m.h)/2)
    zon=mean(f.sq())-mean(f).sq()
    H=(1+x)/(1-x); J=(1+s*xi)/(1-s*xi)
    A=H/J; B=J/H
    R=V(np.minimum(A.l,B.l),np.minimum(1,np.minimum(A.h,B.h)))
    z=R**3; z=V(np.maximum(0,z.l),np.minimum(1,z.h))
    # lower series: omit positive tail (no need to bound it for this proof)
    p=V(0)
    for j in range(terms,0,-1): p=z*(p+rat(F(1,j*j)))
    return zon+mean(p)/8

def certify(sl,sh,n=2048,maxdepth=12):
    s=V(rat(sl).l,rat(sh).h); m=mercator(rat(sh)).h
    todo=[(-1.,1.)]; margin=np.inf; leaves=0; depth=0
    while todo:
        nxt=[]
        for j in range(0,len(todo),64):
            a=np.array(todo[j:j+64]); v=variance(s,V(a[:,0,None],a[:,1,None]),n).l[:,0]; d=D(v-m)
            for (l,h),g in zip(a,d):
                if g>0: leaves+=1; margin=min(margin,g)
                else:
                    mid=(l+h)/2; nxt.extend([(l,mid),(mid,h)])
        depth+=1
        if depth>maxdepth: return False,leaves,margin,nxt
        todo=nxt
    return True,leaves,margin,[]

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    prerequisites(); total=0; margin=np.inf
    # coarser slices away from the narrow gap at the right endpoint
    cuts=[F(620,1000)]+[F(k,1000) for k in range(625,761,5)]+[F(k,1000) for k in range(761,780)]
    for a,b in zip(cuts[:-1],cuts[1:]):
        ok,c,m,un=certify(a,b)
        print(a,b,ok,c,m,'unresolved',len(un),flush=True)
        if not ok: raise RuntimeError((a,b,un[:4]))
        total+=c; margin=min(margin,m)
    print('PASS',total,margin,flush=True)
