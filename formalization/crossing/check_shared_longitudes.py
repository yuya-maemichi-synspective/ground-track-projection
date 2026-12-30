#!/usr/bin/env python3
"""Outward interval verification with a fixed angular cell for all phase panels."""
from fractions import Fraction as F
from math import comb
import time
import numpy as np
from transverse_certificate import V,D,rat,arithmetic_checks
from mixed_projection_certificate import sqrt,mean,atanh
from mercator_bound_check import lower_table
from two_point_bound_check import pair_table,cos_grid,NR,NA
from joint_variance_check import setup,upper,absiv,batch,feasible
START=F(61,100);END=F(62,100);NS=4;P=512;R=2048

def tables():
    angles=[cos_grid(n) for n in range(1,41)]
    out=[]
    for m in (32,40):
        c=[rat(F(comb(2*m,m+n),comb(2*m,m))) for n in range(1,m+1)]
        den=V(0)
        for n in range(1,m+1):den+=2*(n*c[n-1]).sq()*angles[n-1]
        assert np.all(den.h>0)
        p=np.empty((R+1,NA))
        for i in range(0,R+1,64):
            r=V(np.arange(i,min(i+64,R+1),dtype=float)[:,None]/R);q=V(0)
            for n in range(m,0,-1):q=r*(q+c[n-1]*angles[n-1])
            p[i:i+len(q.l)]=np.maximum(0,q.l)
        out.append((p,den.h))
    return out

def shared(b,sd,st,tabs,up):
    sv,T,M,su,H=sd;f=-M;idx=[]
    for j in range(2):
        xi=V(b[2*j],b[2*j+1]);f+=absiv(T-atanh(sv*xi))/4
        y=su*xi;J=(1+y)/(1-y);rr=np.minimum((H/J).l,(J/H).l)
        r=sqrt(V(rr)).l;i=np.floor(r*R).astype(int)
        assert np.all((i>=0)&(i<=R)) and np.all(i/R<=r);idx.append(i)
    mf=mean(f);f-=V((mf.l+mf.h)/2)
    zv=max(0,(mean(f.sq())-mean(f).sq()).l.item());a,c=idx
    low=np.broadcast_to(st[np.maximum(a,c)*(NR//R)][:,None],(P,NA)).copy()
    for p,den in tabs:
        z=np.maximum(0,D(D(p[a]+p[c])-2));v=D(D(z*z)/den);low=np.maximum(low,v)
    # Exact summation of nonnegative lower endpoints quantized downward.
    assert np.all(np.isfinite(low)) and np.all((low>=0)&(low<16))
    q=np.floor(low*2**40).astype(np.int64);assert np.all(q*2.**-40<=low)
    sums=q.sum(axis=0,dtype=np.int64);assert np.all(sums<2**53)
    az=float(sums.min())*2.**-40/P/8
    return float(D(D(zv+az)-up))

def run():
    arithmetic_checks();st=lower_table();pt=pair_table();tabs=tables();start=time.monotonic();print('TABLES READY',flush=True)
    total=0;small=1.;shared_count=0
    for i in range(NS):
        sl=START+(END-START)*i/NS;sh=START+(END-START)*(i+1)/NS;up=upper(sh);sd=setup(sl,sh,P)
        for k in (2,3,4):
            pending=[(-1.,1.)*k];count=skip=used=0;margin=1.;depth=0
            while pending:
                nxt=[]
                for j0 in range(0,len(pending),128):
                    bs=pending[j0:j0+128];g=batch(bs,k,sd,st,pt,up)
                    for b,v in zip(bs,g):
                        if v<=0 and k==2 and max(b[1]-b[0],b[3]-b[2])<=1/8:
                            v=max(v,shared(b,sd,st,tabs,up));used+=1
                        if v>0:
                            count+=1;margin=min(margin,float(v));continue
                        j=max(range(k),key=lambda j:b[2*j+1]-b[2*j]);m=(b[2*j]+b[2*j+1])/2
                        assert b[2*j]<m<b[2*j+1]
                        l=list(b);r=list(b);l[2*j+1]=m;r[2*j]=m
                        for child in (tuple(l),tuple(r)):
                            if feasible(child,k):nxt.append(child)
                            else:skip+=1
                pending=nxt;depth+=1
                if depth>25 or len(pending)>200000:raise RuntimeError(('unresolved',sl,sh,k,depth,len(pending)))
            total+=count;small=min(small,margin);shared_count+=used
            print('PASS',sl,sh,'k',k,'leaves',count,'pruned',skip,'shared evaluations',used,'margin',margin,'seconds',round(time.monotonic()-start,2),flush=True)
    print('ALL PASS',total,'minimum',small,'shared evaluations',shared_count,'s <=',END,flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    run()
