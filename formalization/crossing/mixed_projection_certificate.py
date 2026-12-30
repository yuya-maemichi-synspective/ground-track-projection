#!/usr/bin/env python3
"""Interval checker for an exterior pair plus at least one in-band singleton.

Analytic ingredients: north-cap zonal hinge representation; orthogonal projection
of the first two azimuthal modes; nonnegative weighted covariance of monotone
ratios; competitor and fixed-phase derivative bound in the landscape note.
Uses IEEE binary64 round-to-nearest, correctly rounded sqrt, nextafter, and
NumPy elementary operations (no fast math). The dyadic subdivision is encoded
as a binary tree, not a floating-point coverage test.
"""
import argparse,json,time,math
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from transverse_certificate import V,D,U,rat,PI,sinv,arithmetic_checks

# Exact dyadic endpoints. Second singleton: band parameter [-1,1], or
# south cap amplitude a in [0,1]. North cap is represented by b=+1.
S0=53/64
ANCHORS=[(F(53,64),F(411,10000)),(F(27,32),F(406,10000)),(F(55,64),F(401,10000)),(F(7,8),F(396,10000)),(F(57,64),F(391,10000))]
DOMAINS=[(k, (l,h,-1.,1.,c,d)) for k,c,d in [('band',-1.,1.),('south',0.,1.)] for l,h in [(1/4,S0),(S0,29/32)]]

def maximum(a,b):
    if not isinstance(b,V): b=V(b)
    return V(np.maximum(a.l,b.l),np.maximum(a.h,b.h))
def minimum(a,b):
    return -maximum(-a,-b)
def sqrt(a):
    assert np.all(a.l>=0)
    return V(np.maximum(0,D(np.sqrt(a.l))),U(np.sqrt(a.h)))
def mean(a):
    l,h=np.broadcast_arrays(a.l,a.h);n=l.shape[-1]
    assert n>0 and n&(n-1)==0
    while l.shape[-1]>1:
        l=D(l[...,::2]+l[...,1::2]);h=U(h[...,::2]+h[...,1::2])
    return V(D(l/n),U(h/n))
def midpoint(a):return (a.l+a.h)/2
# log via exact binary range reduction, and atanh series on [0,1/3].
LOGCOEFF=[rat(F(1,2*k+1)) for k in range(17)]
LN2=V(rat(F('0.69314718055994530941723212145817656')).l,rat(F('0.69314718055994530941723212145817658')).h)
def logend(a):
    m,k=np.frexp(a);m*=2;k-=1
    z=(V(m)-1)/(V(m)+1);z2=z.sq();p=LOGCOEFF[-1]
    for c in reversed(LOGCOEFF[:-1]):p=c+z2*p
    # 2*(1/3)^35/(35*(1-1/9)) < 2^-59.
    return 2*z*p+V(0,2.**-59)+k*LN2

def log(a):
    assert np.all(a.l>0)
    return V(logend(a.l).l,logend(a.h).h)
def atanh(a):return log((1+a)/(1-a))/2
@lru_cache(None)
def phase(n):
    # U is uniform on [-pi/2,pi/2]. Evaluate endpoints using odd symmetry.
    k=np.arange(n+1,dtype=float);q=(2*k/n)-1
    sin=sinv(PI/2*V(abs(q)))
    lo=np.where(q<0,-sin.h,sin.l);hi=np.where(q<0,-sin.l,sin.h)
    return V(lo[:-1],hi[1:])

def range_batch(boxes,n,kind):
    # Each row: s,b,c intervals. b denotes y_b/s, c y_c/s or cap amplitude.
    a=np.asarray(boxes,dtype=float)
    s=V(a[:,0:1],a[:,1:2]);b=V(a[:,2:3],a[:,3:4]);c=V(a[:,4:5],a[:,5:6]);
    x=s*phase(n);h=(1+x)/(1-x);T=log(h)/2;M=-log(1-x.sq())/2
    yb=s*b;tb=atanh(yb);vb=sqrt((1-yb)/(1+yb));
    if kind=='band':
        yc=s*c;tc=atanh(yc);vc=sqrt((1-yc)/(1+yc))
        gc=minimum(vc,1/(vc*h)); fc=maximum(tc-T,0)
    else:
        # e^{t_c}=c*exp(-beta), including south pole c=0.
        gc=c*sqrt((1-s)/(1+s))/h;fc=V(0)
    gb=minimum(vb,1/(vb*h));fb=maximum(tb-T,0)
    f=-M+(fb+fc)/2
    f=f-V(midpoint(mean(f))) # arbitrary fixed center per box
    zonal=mean(f.sq())-mean(f).sq()
    ds=[];ls=[]
    for n in (1,2):
        w=h**n;g=gb**n;j=gc**n;W=mean(w)
        # Fixed centers chosen heuristically; any centers are valid.
        g=g-V(midpoint(mean(w*g)/W));j=j-V(midpoint(mean(w*j)/W))
        mg=mean(w*g);mj=mean(w*j)
        dd=mean(w*g*j)-mg*mj/W
        ll=mean(w*(g-j).sq())-(mg-mj).sq()/W
        ds.append(V(np.maximum(dd.l,0)))
        ls.append(V(np.maximum(ll.l,0)))
    # min_{c in [-1,1]} 2 D1(1+c)+D2*c^2 >= min(D1,D2)
    az=(ls[0]+ls[1]/4+minimum(ds[0],ds[1]))/8
    return (V(np.maximum(zonal.l,0))+az).l[:,0]

def competitor(boxes):
    a=np.asarray(boxes,float);s=V(a[:,1]);q=s/(1+sqrt(1-s.sq()));z=q**4
    p=V(0)
    for k in range(8,0,-1):p=z*(p+rat(F(1,k*k)))
    C=(p+z**9/(81*(1-z)))/2
    # F_hat(s0, 267/500) < 0.0411, derivative < 3/10.
    upper=C.h.copy()
    for anchor,e in ANCHORS:
        f_hat_upper=rat(e)+rat(F(3,10))*(s-rat(anchor))
        upper=np.where(a[:,0]>=float(anchor),np.minimum(upper,f_hat_upper.h),upper)
    return upper

def bounds(boxes,n,kind):return D(range_batch(boxes,n,kind)-competitor(boxes))

def split(box,axis):
    k=2*axis;m=(box[k]+box[k+1])/2
    assert box[k]<m<box[k+1]
    a=list(box);b=list(box);a[k+1]=m;b[k]=m
    return tuple(a),tuple(b)

# Each leaf is identified by path from a fixed root. At an internal node,
# split along the stored axis. Children exactly cover parent (dyadic rationals).
def generate(maxdepth=28):
    start=time.monotonic();out=[]
    for kind,root in DOMAINS:
        pending=[('',root)];nodes={};count=0;margin=1.
        for depth in range(maxdepth+1):
            if not pending:break
            print('region',kind,root[:2],'depth',depth,'pending',len(pending),'passed',count,'elapsed',round(time.monotonic()-start,2),flush=True)
            nxt=[]
            # increase integration resolution when box refinement makes it useful
            n=64 if depth<9 else (128 if depth<15 else (256 if depth<21 else 512))
            for i in range(0,len(pending),256):
                batch=pending[i:i+256];vals=bounds([b for p,b in batch],n,kind)
                for (path,b),v in zip(batch,vals):
                    if v>0:
                        nodes[path]=['leaf',n];count+=1;margin=min(margin,float(v));continue
                    # cyclic dimension with emphasis on s (strong variation).
                    widths=np.array([b[1]-b[0],b[3]-b[2],b[5]-b[4]])
                    # scale by y sensitivity; in-band phase coordinate.
                    axis=int(np.argmax(widths*np.array([4.,1.,1.])))
                    nodes[path]=['split',axis];l,r=split(b,axis);nxt.extend([(path+'0',l),(path+'1',r)])
            pending=nxt
        if pending:
            print('UNRESOLVED',len(pending),flush=True);return None
        out.append({'kind':kind,'root':list(root),'nodes':nodes});print('REGION PASS',count,margin,flush=True)
    path=Path(__file__).with_name('mixed-projection-certificate.json')
    path.write_text(json.dumps(out,separators=(',',':'))+'\n');return out

def replay(data):
    start=time.monotonic();assert len(data)==len(DOMAINS)
    count=0;margin=1.
    for row,(kind,root) in zip(data,DOMAINS):
        assert row['kind']==kind and tuple(row['root'])==root
        nodes=row['nodes'];stack=[('',root)];seen=set();groups={}
        while stack:
            p,b=stack.pop();assert p not in seen;seen.add(p);tag,v=nodes[p]
            if tag=='leaf':
                assert v in (64,128,256,512);groups.setdefault(v,[]).append(b)
            else:
                assert tag=='split' and type(v)==int and 0<=v<=2
                l,r=split(b,v);assert F(l[2*v+1])==(F(b[2*v])+F(b[2*v+1]))/2;stack.extend([(p+'0',l),(p+'1',r)])
        assert seen==set(nodes)
        print('COVERAGE PASS',kind,root[:2],sum(map(len,groups.values())),flush=True)
        for n,bs in groups.items():
            for i in range(0,len(bs),256):
                vs=bounds(bs[i:i+256],n,kind);assert np.all(np.isfinite(vs)) and np.all(vs>0)
                count+=len(vs);margin=min(margin,float(vs.min()))
    print('PROJECTION PASS',count,margin,time.monotonic()-start,flush=True)

def prerequisites():
    arithmetic_checks()
    # Exact rational enclosure of log 2 by its atanh(1/3) series.
    q=F(1,3);p=2*sum((q**(2*k+1)/F(2*k+1) for k in range(40)),F(0))
    tail=2*q**81/(81*(1-q*q))
    assert F('0.69314718055994530941723212145817656')<p<p+tail<F('0.69314718055994530941723212145817658')
    assert 2*q**35/(35*(1-q*q))<F(1,2**59)
    assert F(7,40)+1/(10*F(S0))<F(3,10)
    # Existing independent mpmath.iv enclosure of fixed-phase competitor.
    # gap_bound(...,'upper') subtracts a Li2 partial sum, not an upper bound.
    # Adding back that same partial sum gives an enclosure of the upper bound of the variance.
    from two_ring_transition_certificate import gap_bound,li2_partial,mercator_argument,point
    for a,e in ANCHORS:
        g=gap_bound((a,a,F(267,500),F(267,500)),1024,'upper')
        p=li2_partial(mercator_argument(point(a)),12)/2
        upper=(g+p).b
        assert upper<point(e).a,(a,upper,e)
        print('COMPETITOR PASS',a,str(upper),'<',e,flush=True)
    print('LOG AND DERIVATIVE ARITHMETIC PASS',flush=True)

def main():
    if not __debug__:raise RuntimeError('Do not run with Python -O')
    prerequisites()
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');p.add_argument('--maxdepth',type=int,default=28);a=p.parse_args()
    if a.generate:
        data=generate(a.maxdepth);assert data is not None
    else:data=json.loads(Path(__file__).with_name('mixed-projection-certificate.json').read_text())
    replay(data)
if __name__=='__main__':main()
