#!/usr/bin/env python3
"""Validated stationary branch and transverse determinants, regular at p=0.
The arithmetic backend is the prior binary64 outward implementation.
Use p=rho^2 and eta=c/rho; F1=W_p-eta^2 W_q, F2=2 eta W_q+W_v.
The analytic extension of F to small negative p is used near the pole transition.
Krawczyk inclusion proves existence (via Brouwer) for each fixed s.
All numerical SciPy data are proposals only.
"""
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import root as scipy_root
from transverse_certificate import V,rat,PI,D,U
from mixed_projection_certificate import sqrt,log,mean
from check_four_point_competitor import prerequisites,iv,scalar,phases

NVAR=3

def mid(x):return (x.l+x.h)/2

def magnitude(x):return np.maximum(np.abs(x.l),np.abs(x.h))

def avg(x):return mean(x) if x.l.ndim else x

class J:
    def __init__(self,x,d=None):
        self.x=x if isinstance(x,V) else V(x)
        self.d=tuple(V(0) for _ in range(NVAR)) if d is None else tuple(d)
    @staticmethod
    def variable(x,i):return J(x,[V(int(i==j)) for j in range(NVAR)])
    def __add__(self,b):
        b=jval(b);return J(self.x+b.x,[a+c for a,c in zip(self.d,b.d)])
    __radd__=__add__
    def __neg__(self):return J(-self.x,[-a for a in self.d])
    def __sub__(self,b):return self+-jval(b)
    def __rsub__(self,b):return jval(b)+-self
    def __mul__(self,b):
        b=jval(b);return J(self.x*b.x,[a*b.x+self.x*c for a,c in zip(self.d,b.d)])
    __rmul__=__mul__
    def __truediv__(self,b):
        b=jval(b);x=self.x/b.x;return J(x,[(a-x*c)/b.x for a,c in zip(self.d,b.d)])
    def __rtruediv__(self,b):return jval(b)/self
    def sq(self):return J(self.x.sq(),[2*self.x*a for a in self.d])

def jval(a):return a if isinstance(a,J) else J(a)

def jsqrt(a):
    b=sqrt(a.x);return J(b,[d/(2*b) for d in a.d])

def jlog(a):return J(log(a.x),[d/a.x for d in a.d])

def jmean(a):return J(avg(a.x),[avg(d) for d in a.d])

COEFS=[rat(Q(1,2*k+1)) for k in range(24)]
DCOEFS=[rat(Q(k,2*k+1)) for k in range(1,24)]
def power_ratio(a):
    # S(a)=sum a^k/(2k+1), analytic for |a|<1.
    # Bound both series tails by the corresponding geometric sums.
    r=V(magnitude(a.x));assert np.all(r.h<.7)
    p=COEFS[-1];d=DCOEFS[-1]
    for b in reversed(COEFS[:-1]):p=b+a.x*p
    for b in reversed(DCOEFS[:-1]):d=b+a.x*d
    t=(r**24/(1-r)).h
    dt=(24*r**23/(1-r)+r**24/(1-r).sq()).h
    return J(p+V(-t,t),[(d+V(-dt,dt))*b for b in a.d])

def logratio(a):
    # log(1+a)/a, including at zero, from 2 atanh(a/(2+a)).
    z=a/(2+a)
    return 2/(2+a)*power_ratio(z.sq())

def atanratio(a):
    # atan(sqrt(a))/sqrt(a), analytically continued for -1<a<0.
    b=1+jsqrt(1+a);return 2/b*power_ratio(-a/b.sq())

def derivatives(s,p,e,n=1024):
    s=J.variable(s,0);p=J.variable(p,1);e=J.variable(e,2)
    Z=J(phases(n));x=s*Z;R=(1-x)/(1+x)
    # Exact analytic domain, including R=1 at Z=0.
    R=J(V(R.x.l,np.minimum(1,R.x.h)),R.d)
    q=p*e.sq();v=p*e;a=2*q-1
    A=1-a*R
    gq=jmean(R/A*atanratio(4*q*(1-q)*(R/A).sq()))/2
    def I(y):
        b=2*e*y+y.sq();I0=y/(1+v*y)*atanratio((p-v.sq())*(y/(1+v*y)).sq())
        I1=(b*logratio(p*b)-2*e*I0)/2
        return I0,I1
    i0,i1=I(J(1));j0,j1=I(R)
    gv=-(i0+jmean(j0))/2
    gp=(jmean(logratio(-p/R)/R+R*logratio(-p*R))+2*logratio(-p))/8-(i1+jmean(j1))/4
    F1=gp-e.sq()*gq;F2=2*e*gq+gv
    return [F1,F2]

@lru_cache(None)
def quad(n):
    a,b=roots_legendre(n);return np.sin(np.pi/4*(a+1)),b/2

def numeric_F(s,p,e,n=96):
    z,w=quad(n);x=s*z;R=(1-x)/(1+x);q=p*e*e;v=p*e;a=2*q-1
    def lr(u):
        u=np.asarray(u);return np.where(np.abs(u)<1e-6,1-u/2+u*u/3-u**3/4,np.log1p(u)/np.where(u==0,1,u))
    def ar(u):
        u=np.asarray(u);v=np.sqrt(np.abs(u));return np.where(np.abs(u)<1e-6,1-u/3+u*u/5-u**3/7,np.where(u>=0,np.arctan(v),np.arctanh(np.minimum(v,.999)))/np.where(v==0,1,v))
    A=1-a*R;gq=.5*(w@(R/A*ar(4*q*(1-q)*(R/A)**2)))
    def I(y):
        b=2*e*y+y*y;I0=y/(1+v*y)*ar((p-v*v)*(y/(1+v*y))**2);return I0,(b*lr(p*b)-2*e*I0)/2
    i0,i1=I(1.);j0,j1=I(R)
    gv=-(i0+w@j0)/2;gp=(w@(lr(-p/R)/R+R*lr(-p*R))+2*lr(-p))/8-(i1+w@j1)/4
    return np.array([gp-e*e*gq,2*e*gq+gv])

@lru_cache(None)
def proposal(s):
    # only a numerical proposal; no reliance on optimization success for proof
    from explore_two_band_points import opt
    x=float(s)
    if x<.9:
        o=opt(max(x,1e-5),n=96);guess=[o.x[0]**2,o.x[1]/o.x[0]]
    else:guess=[.294*(.9032105725-x),3.09]
    out=scipy_root(lambda y:numeric_F(x,*y),guess,tol=1e-10)
    assert np.linalg.norm(numeric_F(x,*out.x))<1e-8,(s,out)
    # binary64 points are exact rationals
    return out.x

def dot(a,b):return sum((x*y for x,y in zip(a,b)),V(0))

def enclosure(l,h,n=1024):
    S=iv(l,h);sm=(l+h)/2;z0=proposal(sm);z=[V(x) for x in z0]
    FM=derivatives(rat(sm),*z,n)
    A=np.array([[scalar(mid(f.d[j])) for j in (1,2)] for f in FM]);C=np.linalg.inv(A)
    C=[[V(x) for x in row] for row in C]
    assert not ( (C[0][0]*C[1][1]-C[0][1]*C[1][0]).l<=0 <= (C[0][0]*C[1][1]-C[0][1]*C[1][0]).h )
    # Centered parameter enclosure of F(s,z0).
    F0=derivatives(S,*z,n);ds=iv(l-sm,h-sm)
    f=[a.x+b.d[0]*ds for a,b in zip(FM,F0)]
    corr=[-dot(row,f) for row in C]
    rad=np.maximum([scalar(magnitude(x))*1.5 for x in corr],[1e-8,1e-8])
    for attempt in range(4):
        B=[v+V(-r,r) for v,r in zip(z,rad)]
        F=derivatives(S,*B,n)
        K=[]
        for i in range(2):
            k=corr[i]
            for j in range(2):k+=(V(int(i==j))-dot(C[i],[f.d[j+1] for f in F]))*V(-rad[j],rad[j])
            K.append(k)
        if all(scalar(k.l)>-r and scalar(k.h)<r for k,r in zip(K,rad)):
            # Use inclusion image as a tighter enclosure. Re-evaluate Jacobian
            # over it for implicit derivatives.
            B=[v+k for v,k in zip(z,K)]
            G=derivatives(S,*B,n)
            a,b=G[0].d[1:];c,d=G[1].d[1:];det=a*d-b*c
            sp,st=G[0].d[0],G[1].d[0]
            pp=(-d*sp+b*st)/det;ep=(c*sp-a*st)/det
            return B,pp,ep
        rad=np.maximum(rad*1.1,[scalar(magnitude(k))*1.3 for k in K])
    raise ValueError(('Krawczyk inclusion failed',l,h,n,rad,K))

def blocks(s,p,e,n=1024,small=False):
    # Scaled entries, so the determinants/p extend to p=0.
    s=J.variable(s,0);p=J.variable(p,1);e=J.variable(e,2)
    q=p*e.sq();v=p*e;x=s*J(phases(n));R=(1-x)/(1+x)
    R=J(V(R.x.l,np.minimum(1,R.x.h)),R.d)
    M=jmean(jlog(1+x));G=-jmean(jlog(1-x.sq()))/2
    Pe=jmean((1-R.sq())/((1+R).sq()-4*q*R))
    Np=1+2*v+p;Nm=1+2*v*R+p*R.sq()
    Sp=2*(e+1)/Np;Sm=2*jmean((e*R+R.sq())/Nm);Sx=(Sp+Sm)/2
    Px=1-p*Sx
    b=jlog(8*s) if not small else J(log(rat(Q(2,5)))) # ln(8s) <= ln(.4)
    term=b+jlog(1-q)/2-M+G+jlog(Np)
    # ed=-1/2+Pe/8+Px/4 + bracket/(2 pi s).
    if small:
        assert term.x.h<0
        # upper bound on term/(2 pi s) for 0<s<=.05; only upper used.
        t=term.x/(2*PI*rat(Q(1,20)))
        ed=J(V(-np.inf,scalar((-rat(Q(1,2))+Pe.x/8+Px.x/4+t).h)))
    else:ed=-J(rat(Q(1,2)))+Pe/8+Px/4+term/(2*J(PI)*s)
    cp=(jmean(1/(R-p)+R/(1-p*R))-Sx)/4
    ell=(Sx-2/(1-p))/4
    cross=(Sp-Sm)/8
    mix2=(1-q)*(jmean(R/Nm)-1/Np).sq()/16
    ep=ed+Pe/8;em=ed-Pe/8
    if small:
        # For negative ep,em and cp>0, ell<0, sign of determinants
        # follows from these scalar bounds. Avoid arithmetic with infinity.
        return [ep.x,cp.x,em.x,ell.x,mix2.x]
    detL=ep*cp-p*cross.sq();detM=em*ell-mix2
    return [ep,cp,detL,em,ell,detM,Sx/2]

def runpoint(s,n=2048):
    B,dp,de=enclosure(s,s,n);b=blocks(rat(s),*B,n)
    d=[z.d[0]+z.d[1]*dp+z.d[2]*de for z in b]
    print(s,'P eta',B,'derivatives',dp,de,'det/p',b[2].x,b[5].x,'det/p derivative',d[2],d[5],flush=True)


anchor=np.array([[0,.27,1.12],[.2,.2154,1.249],[.4,.1541,1.441],[.6,.0918,1.758],[.7,.06103,2.006],[.8,.0307,2.382],[.85,.01575,2.6605],[.88,.00685,2.881],[.9,.000945,3.064],[.90322,-.000003,3.0965]])
def fastprop(s):
    x=float(s);guess=[np.interp(x,anchor[:,0],anchor[:,i]) for i in [1,2]]
    out=scipy_root(lambda y:numeric_F(x,*y),guess,tol=1e-10)
    assert np.linalg.norm(numeric_F(x,*out.x))<1e-8
    return out.x

def vv(arr):return V(np.asarray(arr)[:,None])
def iiv(lo,hi):return V(np.array([rat(x).l for x in lo])[:,None],np.array([rat(x).h for x in hi])[:,None])

def enclosure_batch(ls,hs,n=512):
    sm=[(l+h)/2 for l,h in zip(ls,hs)];S=iiv(ls,hs);m=iiv(sm,sm);Z=np.array([fastprop(x) for x in sm]);z=[vv(Z[:,j]) for j in range(2)]
    FM=derivatives(m,*z,n)
    A=np.array([[np.asarray(mid(f.d[j])).reshape(-1) for j in (1,2)] for f in FM]).transpose(2,0,1)
    C=np.linalg.inv(A);C=[[vv(C[:,i,j]) for j in range(2)] for i in range(2)]
    D=C[0][0]*C[1][1]-C[0][1]*C[1][0]
    good=(D.l>0)|(D.h<0)
    F0=derivatives(S,*z,n);ds=iiv([l-m for l,m in zip(ls,sm)],[h-m for h,m in zip(hs,sm)])
    f=[a.x+b.d[0]*ds for a,b in zip(FM,F0)];corr=[-dot(row,f) for row in C]
    rad=[np.maximum(magnitude(k)*1.6,1e-8) for k in corr]
    B=[v+V(-r,r) for v,r in zip(z,rad)];F=derivatives(S,*B,n)
    K=[]
    for i in range(2):
        k=corr[i]
        for j in range(2):k+=(V(int(i==j))-dot(C[i],[f.d[j+1] for f in F]))*V(-rad[j],rad[j])
        K.append(k)
    good=good & (K[0].l>-rad[0])&(K[0].h<rad[0])&(K[1].l>-rad[1])&(K[1].h<rad[1]);good=good.reshape(-1)
    # For valid boxes use original B to obtain derivatives; subset good only.
    def pick(x):return V(x.l[good],x.h[good])
    if not np.any(good):return good,None,None,None
    B=[pick(v+k) for v,k in zip(z,K)];G=derivatives(pick(S),*B,n);a,b=G[0].d[1:];c,d=G[1].d[1:];det=a*d-b*c
    # If an interval determinant contains 0, fail that batch (caller can subdivide).
    sp,st=G[0].d[0],G[1].d[0];pp=(-d*sp+b*st)/det;ep=(c*sp-a*st)/det
    return good,B,pp,ep


# Sign conditions on rational regions.  L,T denote det/p; dL,dT denote
# their total s derivatives along the stationary branch.
REGIONS={
 'low':(Q(0),Q('0.05'),Q('0.01'),1024,['small']),
 'left':(Q('0.05'),Q('0.10'),Q('0.005'),1024,['-L','+T']),
 'rootL':(Q('0.10'),Q('0.12'),Q('0.001'),1024,['+dL','+T']),
 'rootT1':(Q('0.12'),Q('0.13'),Q('0.001'),1024,['+dL','-dT']),
 'middle':(Q('0.13'),Q('0.32'),Q('0.003'),1024,['+L','-T']),
 'rootT2':(Q('0.32'),Q('0.40'),Q('0.001'),1024,['+L','+dT']),
 'right1':(Q('0.40'),Q('0.60'),Q('0.005'),1024,['+L','+T']),
 'right2':(Q('0.60'),Q('0.78'),Q('0.003'),1024,['+L','+T']),
 'right3':(Q('0.78'),Q('0.90'),Q('0.0015'),1024,['+L','+T'])}

def valid_domain(S,P,E):
    # P>0, q=p eta^2 in (0,1), P below the cap edge.
    return ((P.l>0)&(E.l>0)&((P*E.sq()).h<1)&(P.h<((1-S)/(1+S)).l)).reshape(-1)

def assess_batch(rows,n,conditions):
    ls=[r[0] for r in rows];hs=[r[1] for r in rows];S=iiv(ls,hs)
    good,B,dp,de=enclosure_batch(ls,hs,n)
    results=[None]*len(rows)
    if B is None:return results
    S=V(S.l[good],S.h[good]);P,E=B;physical=valid_domain(S,P,E)
    if conditions==['small']:
        # Bounds for all s>0 in [0,.05].  At p>0, normalized signs are unchanged.
        ep,cp,em,ell,mix2=blocks(S,P,E,n,small=True)
        m=(V(em.h)*V(ell.h)-V(mix2.h)).l
        vals=np.concatenate([-ep.h,cp.l,-em.h,-ell.h,m],axis=1)
    else:
        H=blocks(S,P,E,n);D={k:z.x for k,z in [('L',H[2]),('T',H[5])]}
        D.update({k:z.d[0]+z.d[1]*dp+z.d[2]*de for k,z in [('dL',H[2]),('dT',H[5])]})
        vals=np.concatenate([(D[c[1:]] if c[0]=='+' else -D[c[1:]]).l for c in conditions],axis=1)
    for i,j in enumerate(np.nonzero(good)[0]):
        if physical[i] and np.all(np.isfinite(vals[i])) and np.all(vals[i]>0):
            results[j]=[float(x) for x in vals[i]]
    return results

def robust_assess(rows,n,conditions):
    # Isolate any failed interval operation to a single row.
    try:return assess_batch(rows,n,conditions)
    except (ValueError,AssertionError,FloatingPointError,np.linalg.LinAlgError):
        if len(rows)==1:return [None]
        m=len(rows)//2;return robust_assess(rows[:m],n,conditions)+robust_assess(rows[m:],n,conditions)

def region(name):
    a,b,w,n,conds=REGIONS[name];k=int(np.ceil(float((b-a)/w)))
    pending=[(a+(b-a)*i/k,a+(b-a)*(i+1)/k,0) for i in range(k)];out=[]
    while pending:
        r=pending[:16];del pending[:16]
        # increase phase resolution upon refinement to suppress quadrature width
        nnow=n*2**min(max(x[2] for x in r),3)
        ans=robust_assess(r,nnow,conds)
        for (l,h,dep),result in zip(r,ans):
            if result is None:
                assert dep<7,('unresolved',name,l,h,dep,nnow)
                m=(l+h)/2;pending.extend([(l,m,dep+1),(m,h,dep+1)])
            else:out.append((l,h,nnow,result))
        print('progress',name,len(out),'pending',len(pending),flush=True)
    out.sort();end=a
    for l,h,*_ in out:assert l==end and l<h;end=h
    assert end==b
    margins=np.min(np.array([r[3] for r in out]),axis=0)
    print('REGION PASS',name,len(out),'conditions',conds,'margins',margins,flush=True)
    return [[str(l),str(h),n,v] for l,h,n,v in out]

def points():
    out=[]
    for s,sgnL,sgnT in [(Q('.10'),-1,1),(Q('.12'),1,1),(Q('.13'),1,-1),(Q('.35'),1,-1),(Q('.37'),1,1)]:
        B,dp,de=enclosure(s,s,2048);S=rat(s);H=blocks(S,*B,2048)
        assert valid_domain(S,*B).all()
        assert scalar((sgnL*H[2].x).l)>0 and scalar((sgnT*H[5].x).l)>0
        if s==Q('.12'):assert scalar(H[1].x.l)>0 and scalar(H[4].x.h)<0
        if s==Q('.37'):assert scalar(H[4].x.l)>0
        print('POINT PASS',s,H[2].x,H[5].x,flush=True)
        out.append([str(s),[scalar(H[i].x.l) for i in [2,5]],[scalar(H[i].x.h) for i in [2,5]]])
    return out

def pole_end():
    # Krawczyk root in a box crossing p=0; at s_P the exact solution is
    # (p,eta)=(0,c_s/(2*a_s)).  Identify it via enclosure and use p'<0
    # throughout the parameter box.  This proves p>0 below s_P.
    a,b=Q('.9'),Q('.90322');S=iv(a,b);B,dp,de=enclosure(a,b,1024);P,E=B
    # Confirm the root at s_P belongs to the Krawczyk enclosure.
    SP=iv(Q('.90320'),Q('.90322'));z=SP*phases(4096);R=(1-z)/(1+z)
    etaP=(1+mean(R))/(1-2*SP/PI)
    assert scalar(P.l)<0<scalar(P.h)
    assert scalar(E.l)<scalar(etaP.l)<=scalar(etaP.h)<scalar(E.h)
    assert scalar(dp.h)<0
    assert scalar(E.l)>0 and scalar((P*E.sq()).h)<1
    assert scalar(P.h)<scalar(((1-S)/(1+S)).l)
    H=blocks(S,P,E,1024)
    assert scalar(H[2].x.l)>0 and scalar(H[5].x.l)>0
    print('POLE-END PASS',B,'etaP',etaP,'pprime',dp,'det/p',H[2].x,H[5].x,flush=True)
    return {'p':[scalar(P.l),scalar(P.h)],'eta':[scalar(E.l),scalar(E.h)],'etaP':[scalar(etaP.l),scalar(etaP.h)],'pprime':[scalar(dp.l),scalar(dp.h)],'margins':[scalar(H[2].x.l),scalar(H[5].x.l)]}

def main():
    import argparse,json
    from pathlib import Path
    pr=argparse.ArgumentParser();pr.add_argument('parts',nargs='+',choices=[*REGIONS,'points','pole_end']);a=pr.parse_args()
    prerequisites()
    for k in a.parts:
        data=points() if k=='points' else pole_end() if k=='pole_end' else region(k)
        Path(__file__).with_name('equatorial-transverse-'+k+'.json').write_text(json.dumps(data,indent=2))
        print('PASS',k,flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    main()
