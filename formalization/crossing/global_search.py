#!/usr/bin/env python3
"""Numerical search, not a certificate. Two regular stereographic charts per point.
Coordinates w on a chart of sign h=+1 (north) or -1 (south): t=-h log|w|.
Gradient in Cartesian chart coordinates, including at w=0. Phase splitting and
cubic grading, with stable differences at the moving endpoints.
"""
import os, argparse, json, itertools, time
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
from scipy.special import roots_legendre, spence
from scipy.optimize import minimize, minimize_scalar, root
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
PI=np.pi
@lru_cache(None)
def rule(n):
    a,b=roots_legendre(n);return (a+1)/2,b/2

def quadrature(s,t,n):
    z=np.tanh(t); inside=np.abs(z)<s; phases=np.arcsin(z[inside]/s)
    cuts=np.unique(np.r_[-PI/2,phases,PI/2]); a=cuts[:-1];b=cuts[1:];d=(b-a)/2
    x,w=rule(n); offset=d[:,None]*x**3
    c=np.r_[np.repeat(a,n),np.repeat(b,n)];delta=np.r_[offset.ravel(),-offset.ravel()];U=c+delta
    T=np.arctanh(s*np.sin(U)); W=np.tile((d[:,None]*3*x*x*w/PI).ravel(),2)
    D=t[None,:]-T[:,None]
    for j,u in zip(np.flatnonzero(inside),phases):
        du=(c-u)+delta; dx=-2*s*np.cos(u+du/2)*np.sin(du/2)
        D[:,j]=np.arctanh(dx/(1-z[j]*s*np.sin(U)))
    return T,W,D

def evalvg(s,q,h,n=24,grad=True):
    z=q.reshape(4,2);w=z[:,0]+1j*z[:,1];r0=np.abs(w);safe=np.maximum(r0,1e-150);t=-h*np.log(safe)
    T,W,D=quadrature(s,t,n);far=(D*h<0);Dabs=np.abs(D)
    # f subtracts the chart-dependent constant -sum log|w|/4
    f=(-T[:,None]*h+2*np.maximum(0,-D*h)).sum(axis=1)/4-np.log(np.cosh(T));fc=f-W@f
    # exact at poles, with no finite latitude surrogate
    near=np.exp(T[:,None]*h);fac=np.where(far,np.exp(-T[:,None]*h)/safe**2,near)
    u=fac*w; rr=np.exp(-Dabs); rr[:,r0==0]=0
    R=rr*rr; v=W@(fc*fc)+W@spence(-np.expm1(-2*Dabs)).sum(axis=1)/8
    if grad:
        # C multiplies du in the real part of the variation of the azimuthal term
        # -log(1-R)/R -> 1 at R=0
        l=np.log(np.maximum(-np.expm1(-2*Dabs),1e-300));k=np.ones_like(R);np.divide(-l,R,out=k,where=R>1e-12)
        C=k*np.conj(u)/4
    for j in range(4):
        for k in range(j):
            a=u[:,j]*np.conj(u[:,k]);v+=W@spence(1-a).real/4
            if grad:
                L=np.log1p(-a);K=np.ones_like(a);np.divide(-L,a,out=K,where=abs(a)>1e-12)
                C[:,j]+=K*np.conj(u[:,k])/4; C[:,k]+=np.conj(K*u[:,j])/4
    if not grad:return float(v)
    g=np.empty((4,2));
    for j in range(4):
        # du/dx = fac - 2 u x / |w|^2 on the far side; analogous dy.
        dfx=np.where(far[:,j],2*z[j,0]/safe[j]**2,0.0);dfy=np.where(far[:,j],2*z[j,1]/safe[j]**2,0.0)
        g[j,0]=W@(np.real(C[:,j]*(fac[:,j]-u[:,j]*dfx))+.5*fc*dfx)
        g[j,1]=W@(np.real(C[:,j]*(1j*fac[:,j]-u[:,j]*dfy))+.5*fc*dfy)
    return float(v),g.ravel()

def xyz(q,h):
    w=q.reshape(4,2);r2=np.sum(w*w,axis=1);return np.c_[2*w/(1+r2[:,None]),h*(1-r2)/(1+r2)]
def charts(P):
    h=np.where(P[:,2]>=0,1.,-1.);return (P[:,:2]/(1+abs(P[:,2,None]))).ravel(),h

def fit(s,P,n=24):
    q,h=charts(P);total=0
    for i in range(3):
        r=minimize(lambda q:evalvg(s,q,h,n),q,jac=True,method='L-BFGS-B',bounds=[(-3,3)]*8,options={'ftol':2e-13,'gtol':3e-8,'maxiter':220,'maxls':30});total+=r.nit
        P=xyz(r.x,h);q2,h2=charts(P)
        if np.array_equal(h,h2) and np.max(abs(r.x))<1.1:break
        q,h=q2,h2
    q,h=charts(P);v,g=evalvg(s,q,h,64);sep=min(np.linalg.norm(P[i]-P[j]) for i in range(4) for j in range(i))
    return P,v,float(np.max(abs(g))),sep,total,bool(r.success)

def symmetry_distance(P,Q):
    # coordinates independent comparison modulo order, O(2) about axis and equator reflection
    best=np.inf
    for perm in itertools.permutations(range(4)):
        A=P[list(perm)]; x=A[:,0]+1j*A[:,1];y=Q[:,0]+1j*Q[:,1]
        for h in (-1,1):
            zz=np.sum((h*A[:,2]-Q[:,2])**2)
            for u in (x,x.conj()):
                d=zz+np.sum(abs(u)**2+abs(y)**2)-2*abs(np.vdot(u,y));best=min(best,max(0,d))
    return np.sqrt(best)

def numerical_hessian(s,P,n=80):
    q,h=charts(P);v,g=evalvg(s,q,h,n);step=2e-5;H=np.column_stack([(evalvg(s,q+e,h,n)[1]-evalvg(s,q-e,h,n)[1])/(2*step) for e in np.eye(8)*step]);H=(H+H.T)/2
    # unit tangent metric in each chart: ds=2|dw|/(1+|w|^2)
    M=np.repeat((1+np.sum(q.reshape(4,2)**2,axis=1))/2,2);H=M[:,None]*H*M[None,:]
    rot=np.c_[-P[:,1],P[:,0]].ravel(); # in tangent coordinates: rotation generator
    if np.linalg.norm(rot)>1e-9:
        from scipy.linalg import null_space
        B=null_space(rot[None,:]);H=B.T@H@B
    return np.linalg.eigvalsh(H)

def triangle(s,n=96):
    def P(t):
        z=np.tanh(t);a=np.arange(3)*2*PI/3;return np.r_[[[0.,0.,-1.]],np.c_[np.sqrt(1-z*z)*np.cos(a),np.sqrt(1-z*z)*np.sin(a),np.full(3,z)]]
    def f(t):
        q,h=charts(P(t));return evalvg(s,q,h,n,False)
    r=minimize_scalar(f,bounds=(0,np.arctanh(s)),method='bounded',options={'xatol':1e-10});return r.fun,r.x,P(r.x)

def family(s):
    # exact poles allowed, compare known equatorial-pair configurations
    def P(a):
        rho,c=a;y=(1-rho*rho)/(1+rho*rho);r=2*rho/(1+rho*rho);si=np.sqrt(max(0,1-c*c));return np.array([[c,si,0],[c,-si,0],[-r,0,y],[-r,0,-y]])
    def f(a):
        q,h=charts(P(a));return evalvg(s,q,h,64,False)
    top=np.sqrt((1-s)/(1+s));res=min((minimize(f,x,method='Nelder-Mead',bounds=[(0,top),(0,1)],options={'xatol':1e-8,'fatol':1e-13}) for x in ([top*.5,.4],[0.,0.])),key=lambda r:r.fun);return res.fun,P(res.x)

def ring(s):
    def P(o):
        y=s*np.sin(o);r=np.sqrt(1-y*y);return np.array([[r,0,y],[-r,0,y],[0,r,-y],[0,-r,-y]])
    def f(o):
        q,h=charts(P(o));return evalvg(s,q,h,64,False)
    r=minimize_scalar(f,bounds=(0,.75),method='bounded',options={'xatol':1e-9});return r.fun,P(r.x)

def merc(s):return float(spence(1-(s/(1+np.sqrt(1-s*s)))**4)/2)
def run(task):
    s,N,n=task;rng=np.random.default_rng(20261205+int(round(s*100000)));Vt,t,Pt=triangle(s);Ve,Pe=family(s);Vr,Pr=ring(s);v_mercator=merc(s);refs={'pole-triangle':Pt,'equatorial-pair':Pe,'two-ring':Pr}; found=[];raw=[]
    for i in range(N+3):
        if i<N:
            P=rng.normal(size=(4,3));P/=np.linalg.norm(P,axis=1)[:,None];kind='random'
        else:P=list(refs.values())[i-N].copy();kind=list(refs)[i-N]
        try:P,v,g,sep,it,success=fit(s,P,n)
        except (ValueError,FloatingPointError) as e:raw.append({'kind':kind,'error':str(e)});continue
        row={'kind':kind,'P':P.tolist(),'variance':v,'residual':g,'min_chord':sep,'iterations':it,'optimizer_success':success};raw.append(row)
        if sep<.002:row['classification']='near-collision';continue
        if not np.isfinite(v+g):row['classification']='nonfinite';continue
        for cl in found:
            if abs(cl['variance']-v)<2e-6 and symmetry_distance(P,np.asarray(cl['P']))<.015:
                cl['counts'][kind]=cl['counts'].get(kind,0)+1;break
        else:
            ds={name:symmetry_distance(P,Q) for name,Q in refs.items()};name=min(ds,key=ds.get);name=name if ds[name]<.015 else 'other';
            eig=numerical_hessian(s,P) if g<1e-4 else np.full(7,np.nan)
            cl={'classification':name,'P':P.tolist(),'variance':v,'residual':g,'min_chord':sep,'eigenvalues':eig.tolist(),'counts':{kind:1},'delta_M':v-v_mercator,'delta_e':v-Ve,'delta_triangle':v-Vt};found.append(cl)
        row['classification']=cl['classification']
    found.sort(key=lambda a:a['variance']);return {'s':s,'random_starts':N,'v_mercator':v_mercator,'v_pair_min':Ve,'v_triangle_inf':Vt,'v_two_ring_finite':Vr,'triangle_t':t,'clusters':found,'raw':raw}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--starts',type=int,default=10);ap.add_argument('--nodes',type=int,default=24);ap.add_argument('--workers',type=int,default=4);ap.add_argument('--output',default='global-search.jsonl');ap.add_argument('--grid',default='full');a=ap.parse_args()
    grid=sorted(set([k/100 for k in range(62,100)]+[.775,.778,.779,.783,.784,.806,.807,.974,.975,.976])) if a.grid=='full' else [float(x) for x in a.grid.split(',')]
    with ProcessPoolExecutor(max_workers=a.workers) as ex, open(a.output,'w') as f:
        for r in ex.map(run,[(s,a.starts,a.nodes) for s in grid]):
            f.write(json.dumps(r)+'\n');f.flush();print(r['s'],[(c['classification'],round(c['variance'],8),c['counts'],round(c['residual'],7)) for c in r['clusters']],flush=True)
