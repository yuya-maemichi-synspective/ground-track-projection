#!/usr/bin/env python3
"""Interval comparison of equatorial-pair and two-ring family infima.
Uses classification in the two-ring and equatorial-pair notes, and the
existing Mercator ordering. Floating point roots only propose brackets.
All interval integration is enclosure of whole phase panels, not quadrature.
"""
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from transverse_certificate import V,rat,PI,sinv,panels,centered_slope,root, D,U
from mixed_projection_certificate import sqrt,log,mean,maximum,minimum
from check_four_point_competitor import prerequisites,geom,iv,scalar,series,phases

def unit(z):
    return V(np.maximum(0,z.l),np.minimum(1,z.h))

def li2(z,n=48):
    # Use reflection for z>1/2, with endpoints, avoiding log(0) at 1.
    z=unit(z)
    def endpoint(x,upper):
        x=V(x); hi=x.h>.5; one=x.l==1
        a=V(np.where(hi,0.5,x.l)); low=series(a,Q(1),n)
        y=V(np.where(hi & ~one,1-x.l,.5)); # exact? 1-x exact by Sterbenz if x>=.5
        ref=PI.sq()/6-log(V(np.where(hi & ~one,x.l,.5)))*log(y)-series(y,Q(1),n)
        return np.where(one,(PI.sq()/6).h if upper else (PI.sq()/6).l,np.where(hi,ref.h if upper else ref.l,low.h if upper else low.l))
    return V(endpoint(z.l,False),endpoint(z.h,True))

def negli2(z,n=32):
    # Monotonicity and alternating series; direct interval Horner with
    # endpoint evaluation (z in [0,1]). For -Li2(z), use even/odd sum.
    z=unit(z)
    def endpoint(x):
        x=V(x);p=V(0)
        for k in range(n,0,-1):p=x*(p+rat(Q((-1)**k,k*k)))
        tail=x**(n+1)/(n+1)**2
        return p+V(-tail.h,0) # n even
    return V(endpoint(z.h).l,endpoint(z.l).h)

def ring_panels(s,a,n):
    # Split at stationary phase; no abs or moving-boundary ambiguity.
    u=panels(n);t=sinv(a);y=s*t;B=(1-y)/(1+y);p=2*a/PI
    for inside in [True,False]:
        z=sinv(a*u if inside else a*(1-u)+PI/2*u);x=s*z
        A=unit((1-x)/(1+x))
        f=log((1+y)/(1-y))/2+log(1-x.sq())/2 if inside else log(1+x)
        z1=unit((B/A if inside else A/B).sq());z2=unit((A*B).sq());z3=unit((B if inside else A).sq())
        yield p if inside else 1-p,z,x,y,t,f,z1,z2,z3

def ring_value(s,a,n=2048):
    rows=list(ring_panels(s,a,n));mu=sum(w*mean(f) for w,z,x,y,t,f,*_ in rows);center=V((mu.l+mu.h)/2)
    second=V(0);first=V(0);az=V(0)
    for w,z,x,y,t,f,z1,z2,z3 in rows:
        f=f-center;first+=w*mean(f);second+=w*mean(f.sq());az+=w*mean((li2(z1)+li2(z2))/8+negli2(z3,64)/4)
    return second-first.sq()+az

def pole(s,n=2048):
    _,x,R,f=geom(s,n);mu=mean(f);f=f-V((mu.l+mu.h)/2)
    return mean(f.sq())-mean(f).sq()+mean(li2(R.sq()))/8

def phase_box(a,b,n=2048):
    # Established unique minimum root in (0,3/4); sign change encloses it.
    r=[root(float(x)) for x in (a,(a+b)/2,b)]
    for pad in [.00005,.0001,.0002,.0003,.0006,.001,.002,.004,.008,.016]:
        lo=Q(int(np.floor((min(r)-pad)*10**6)),10**6);hi=Q(int(np.ceil((max(r)+pad)*10**6)),10**6)
        if lo<=0 or hi>=Q(3,4):continue
        L=centered_slope(a,b,rat(lo),n);H=centered_slope(a,b,rat(hi),n)
        if L.h<0 and H.l>0:return iv(lo,hi)
    raise ValueError(('phase box',a,b,L,H))

def pole_derivative(s,n=8192):
    z,x,R,f=geom(s,n);d=z*(rat(Q(1,2))-x)/(1-x.sq());center=V((mean(f).l+mean(f).h)/2);f=f-center
    cov=mean(f*d)-mean(f)*mean(d)
    # z log(1-R^2)=z log z + z log(4s)-2z log(1+x).
    # First phase panel contains z=0: z log z >= h log h for h<1/e.
    zz=V(z.l[1:],z.h[1:]);zl=zz*log(zz);h=V(z.h[0]);first=V((h*log(h)).l,0)
    zlog=V(np.r_[first.l,zl.l],np.r_[first.h,zl.h])
    az=mean((zlog+z*log(4*s)-2*z*log(1+x))/(1-x.sq()))/2
    return 2*cov+az

def ring_derivative_upper(s,a,n=2048):
    # Drop the nonpositive derivatives of the two positive Li2 terms.
    rows=[]
    for w,z,x,y,t,f,z1,z2,z3 in ring_panels(s,a,n):
        mp=t/(1-y.sq()) if not rows else z/(1-x.sq())
        fp=mp-x*z/(1-x.sq()) if not rows else z/(1+x)
        rows.append((w,f,fp,mp*log(1+z3)))
    mu=sum(w*mean(f) for w,f,fp,k in rows);center=V((mu.l+mu.h)/2)
    return 2*(sum(w*mean((f-center)*fp) for w,f,fp,k in rows)-sum(w*mean(f-center) for w,f,fp,k in rows)*sum(w*mean(fp) for w,f,fp,k in rows))+sum(w*(mean(k) if k.l.ndim else k) for w,f,fp,k in rows)

def certify_region(a,b,kind,maxdepth=18):
    stack=[(a,b,0)];count=0;worst=np.inf;leaves=[]
    while stack:
        l,h,depth=stack.pop();s=iv(l,h)
        try:
            if h-l>Q(1,1000):raise ValueError('wide')
            A=phase_box(l,h,2048 if h<Q(95,100) else 4096)
            if kind=='below':gap=ring_value(s,A,2048)-pole(s,2048)
            elif kind=='above':
                # fixed phase gives an upper bound for ring infimum
                anchor=rat(Q(round(root(float((l+h)/2))*100000),100000))
                gap=pole(s,4096)-ring_value(s,anchor,2048)
            elif kind=='derivative':gap=pole_derivative(s,4096)-ring_derivative_upper(s,A,2048)
            else:raise AssertionError(kind)
            margin=scalar(gap.l)
        except (AssertionError,ValueError,FloatingPointError) as exc:
            margin=-np.inf
        if margin>0:
            count+=1;worst=min(worst,margin);leaves.append([str(l),str(h),float(margin)])
            if count%25==0:print('progress',kind,count,float(h),worst,flush=True)
        else:
            if depth>=maxdepth:raise RuntimeError(('unresolved',kind,l,h,margin))
            m=(l+h)/2;stack.extend([(m,h,depth+1),(l,m,depth+1)])
    print('PASS',kind,a,b,count,worst,flush=True);return leaves

def main():
    prerequisites()
    # A_P sufficient from .815 (below s_a) through .935. For higher s
    # the equatorial family minimum is exactly A_P (s_P<.90322).
    import argparse,json
    parser=argparse.ArgumentParser();parser.add_argument('part',choices=['bracket','below','above','derivative']);args=parser.parse_args()
    if args.part=='bracket':
        for a in [Q(940,1000),Q(944,1000)]:
            s=rat(a);A=phase_box(a,a,8192);g=pole(s,32768)-ring_value(s,A,32768);print('BRACKET',a,A,g,flush=True)
            assert (g.h<0 if a<Q(942,1000) else g.l>0)
    else:
        lo,hi={'below':(Q(815,1000),Q(935,1000)),'derivative':(Q(935,1000),Q(95,100)),'above':(Q(95,100),Q(99,100))}[args.part]
        leaves=certify_region(lo,hi,args.part)
        with open('equatorial-ring-'+args.part+'.json','w') as f:json.dump(leaves,f)
if __name__=='__main__':main()
