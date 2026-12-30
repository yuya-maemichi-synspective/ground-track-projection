#!/usr/bin/env python3
"""Try extending nonattainment by two-cap projection plus existing bounds.
Each phase panel is enclosed, not sampled. Reuses the proven bounds of §10
for k=2,3,4 and the new two-cap projection for k=2. No optimizer is trusted.
The search bisections cover each parameter box; failed slices are explicitly
reported and must not be treated as covered.
"""
from fractions import Fraction as F
import argparse, json, time
import numpy as np
from transverse_certificate import V,D,rat
from mixed_projection_certificate import sqrt,mean,phase,atanh,log
from mercator_bound_check import lower_table
from two_point_bound_check import pair_table,cos_grid
from joint_variance_check import setup,upper,absiv,batch,feasible
from check_four_point_competitor import prerequisites

def mid(v):return V((v.l+v.h)/2)

def project(bs,sd,up,N=6):
    sv,T,M,_,_=sd;H=(1+sv*phase(T.l.size))/(1-sv*phase(T.l.size));a=np.array(bs,float)
    f=-M; rr=[]
    for j in range(2):
        xi=V(a[:,2*j:2*j+1],a[:,2*j+1:2*j+2]);t=atanh(sv*xi);f=f+absiv(T-t)/4
        y=sv*xi;J=(1+y)/(1-y);A=H/J;B=J/H
        rr.append(sqrt(V(np.minimum(A.l,B.l),np.minimum(1,np.minimum(A.h,B.h)))))
    fc=f-mid(mean(f));z=(mean(fc.sq())-mean(fc).sq()).l
    rH=sqrt(H);az=V(np.zeros((len(bs),512)))
    for n in range(1,N+1):
        e=rH**n;ei=1/e; C=(e+ei)/2;S=(e-ei)/2;C2=mean(C.sq());S2=mean(S.sq());g=[];gc=[];gs=[];q=[]
        for r in rr:
            r=r**n;a0=mid(mean(r*C)/C2);b0=mid(mean(r*S)/S2);g0=r-a0*C-b0*S
            c0=mean(g0*C);s0=mean(g0*S);g.append(g0);gc.append(c0);gs.append(s0);q.append(mean(g0.sq())-c0.sq()/C2-s0.sq()/S2)
        d=mean(g[0]*g[1])-gc[0]*gc[1]/C2-gs[0]*gs[1]/S2
        c=cos_grid(n)-1
        a0=(q[0]+q[1]+2*d*c)/int(n*n)
        az+=V(np.maximum(0,a0.l),np.maximum(0,a0.h))
    return (V(np.maximum(z,0))+V(az.l.min(axis=1)[:,None])/8-V(up)).l[:,0]

def certify(sl,sh,k,st,pt,n,maxdepth):
    up=upper(sh);sd=setup(sl,sh,n);todo=[(-1.,1.)*k];depth=0;count=skip=projected=0;minimum=np.inf
    while todo:
        nxt=[]
        for j0 in range(0,len(todo),64):
            bs=todo[j0:j0+64];vs=batch(bs,k,sd,st,pt,up)
            if k==2:
                ids=[i for i,b in enumerate(bs) if vs[i]<=0 and max(b[1]-b[0],b[3]-b[2])<=.25]
                if ids:
                    p=project([bs[i] for i in ids],sd,up);projected+=len(ids);vs[ids]=np.maximum(vs[ids],p)
            for b,v in zip(bs,vs):
                if v>0:count+=1;minimum=min(minimum,float(v));continue
                j=max(range(k),key=lambda j:b[2*j+1]-b[2*j]);midpoint=(b[2*j]+b[2*j+1])/2
                l=list(b);r=list(b);l[2*j+1]=midpoint;r[2*j]=midpoint
                for c in (tuple(l),tuple(r)):
                    if feasible(c,k):nxt.append(c)
                    else:skip+=1
        depth+=1;todo=nxt
        if depth>maxdepth or len(todo)>100000:return dict(ok=False,leaves=count,pruned=skip,projected=projected,margin=minimum,unresolved=len(todo),examples=todo[:4])
    return dict(ok=True,leaves=count,pruned=skip,projected=projected,margin=minimum,unresolved=0)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=620);ap.add_argument('--end',type=int,default=650);ap.add_argument('--step',type=int,default=5);ap.add_argument('--panels',type=int,default=1024);ap.add_argument('--maxdepth',type=int,default=26);ap.add_argument('--k',type=int,default=0);a=ap.parse_args()
    prerequisites();st=lower_table();pt=pair_table();print('tables ready',flush=True);start=time.monotonic();results=[]
    for i in range(a.start,a.end,a.step):
        sl=F(i,1000);sh=F(min(i+a.step,a.end),1000);ok=True
        for k in ([a.k] if a.k else [2,3,4]):
            r=certify(sl,sh,k,st,pt,a.panels,a.maxdepth);r.update(s_lo=str(sl),s_hi=str(sh),k=k);results.append(r);print(json.dumps(r),'elapsed',round(time.monotonic()-start,1),flush=True);ok &= r['ok']
        if not ok:break
    print('DONE',len(results),'all passed',all(r['ok'] for r in results),flush=True)
    if not all(r['ok'] for r in results): raise SystemExit(1)
