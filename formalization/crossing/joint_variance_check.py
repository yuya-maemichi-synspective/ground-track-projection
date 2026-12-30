#!/usr/bin/env python3
"""Joint zonal/azimuthal bound for at least two points in the band,
with at most one point in each cap. Interval arithmetic, no optimizer.
The band ordinates are sorted; for k=2,4 reflection also removes half.
Reuses the two-point test table and existing interval helpers.
"""
import time
from fractions import Fraction as F
import numpy as np
from transverse_certificate import V,D,rat,arithmetic_checks
from mixed_projection_certificate import phase,sqrt,mean,log,atanh
from mercator_bound_check import lower_table
from two_point_bound_check import pair_table,NR,NP

START=F(59,100); END=F(61,100)
NS=8
NPHASE=512

def upper(s):
    s=rat(s);q=s/(1+sqrt(1-s.sq()));z=q**4;p=V(0)
    for k in range(12,0,-1):p=z*(p+rat(F(1,k*k)))
    return float(((p+z**13/(169*(1-z)))/2).h)

def absiv(a):
    return V(np.maximum(0,np.maximum(a.l,-a.h)),np.maximum(-a.l,a.h))

def setup(sl,sh,n):
    sv=V(rat(sl).l,rat(sh).h);x=sv*phase(n)
    T=atanh(x);M=-log(1-x.sq())/2
    # Azimuthal bound nonincreasing in s for fixed normalized latitude.
    su=rat(sh);x=su*phase(n);H=(1+x)/(1-x)
    return sv,T,M,su,H

def batch(bs,k,setupdata,st,pt,up):
    sv,T,M,su,H=setupdata
    a=np.array(bs,dtype=float);f=-M-(T/4 if k==3 else 0)
    radii=[]
    for j in range(k):
        xi=V(a[:,2*j:2*j+1],a[:,2*j+1:2*j+2]);t=atanh(sv*xi)
        f=f+absiv(T-t)/4
        y=su*xi;J=(1+y)/(1-y)
        rr=np.minimum((H/J).l,(J/H).l);r=sqrt(V(rr)).l
        idx=np.floor(r*NR).astype(int)
        assert np.all((0<=idx)&(idx<=NR)) and np.all(idx/NR<=r)
        radii.append(idx)
    ri=np.sort(np.stack(radii),axis=0);az=(mean(V(np.maximum(st[ri[-1]],pt[ri[-2]//(NR//NP)])))/8).l[:,0]
    # Any fixed center gives the same variance identity. The midpoint
    # of the interval mean is only a heuristic choice of center.
    mf=mean(f); f=f-V((mf.l+mf.h)/2)
    zv=(mean(f.sq())-mean(f).sq()).l[:,0]
    return D((V(np.maximum(zv,0))+V(az)).l-up)

def feasible(b,k):
    # Necessary for sorted coordinates. For even k, by reflection and
    # reordering we can require xi_1+xi_k >= 0.
    if any(b[2*j]>b[2*(j+1)+1] for j in range(k-1)):return False
    if k%2==0 and b[1]+b[-1]<0:return False
    return True

def run():
    arithmetic_checks();st=lower_table();pt=pair_table();start=time.monotonic()
    print('TABLES READY',flush=True)
    globalmargin=1.;tot=0
    for i in range(NS):
        sl=START+(END-START)*i/NS;sh=START+(END-START)*(i+1)/NS;up=upper(sh)
        setupdata=setup(sl,sh,NPHASE)
        for k in (2,3,4):
            root=(-1.,1.)*k;pending=[root];count=0;skip=0;margin=1.;depth=0
            while pending:
                nxt=[]
                for i0 in range(0,len(pending),128):
                    bs=pending[i0:i0+128];g=batch(bs,k,setupdata,st,pt,up)
                    for b,v in zip(bs,g):
                        if v>0:
                            count+=1;margin=min(margin,float(v));continue
                        j=max(range(k),key=lambda j:b[2*j+1]-b[2*j]);m=(b[2*j]+b[2*j+1])/2
                        assert b[2*j]<m<b[2*j+1]
                        l=list(b);r=list(b);l[2*j+1]=m;r[2*j]=m
                        for c in (tuple(l),tuple(r)):
                            if feasible(c,k):nxt.append(c)
                            else:skip+=1
                depth+=1;pending=nxt
                if depth>30 or len(pending)>200000:
                    raise RuntimeError(('unresolved',sl,sh,k,depth,len(pending)))
            tot+=count;globalmargin=min(globalmargin,margin)
            print('PASS',str(sl),str(sh),'k',k,'leaves',count,'pruned',skip,'margin',margin,'seconds',round(time.monotonic()-start,2),flush=True)
    print('ALL PASS',tot,'minimum',globalmargin,'s <=',END)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    run()
