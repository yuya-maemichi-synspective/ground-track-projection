#!/usr/bin/env python3
"""Numerical continuation only. Analytic first variations; split phase quadrature.
No interval arithmetic is used here. Re-run with different --nodes to test convergence.
"""
import numpy as np
from scipy.special import roots_legendre, spence
from scipy.optimize import root
from scipy.linalg import null_space
from functools import lru_cache
from check_equatorial_transverse_roots import fastprop
from explore_two_band_points import merc
import argparse,csv

@lru_cache(None)
def rule(n):
    x,w=roots_legendre(n);return (x+1)/2,w/2

# Split at all moving cusps, then grade both ends cubically. The analytic
# first derivative of each self term has an integrable endpoint logarithm.
def quadrature(s,t,n):
    x,w=rule(n); ts=np.tanh(t); cuts=np.unique(np.r_[-np.pi/2,np.arcsin(ts[np.abs(ts)<s]/s),np.pi/2]);
    l=cuts[:-1];h=cuts[1:];d=(h-l)/2
    u=np.r_[(l[:,None]+d[:,None]*x**3).ravel(),(h[:,None]-d[:,None]*x**3).ravel()]
    w=np.tile((d[:,None]*3*x*x*w/np.pi).ravel(),2)
    T=np.arctanh(s*np.sin(u))
    centers=np.r_[np.repeat(l,n),np.repeat(h,n)]
    offsets=np.r_[(d[:,None]*x**3).ravel(),(-d[:,None]*x**3).ravel()]
    D=t[None,:]-T[:,None]
    for j in range(len(t)):
        if abs(ts[j])<s:
            v=np.arcsin(ts[j]/s)
            du=(centers-v)+offsets
            dx=-2*s*np.cos(v+du/2)*np.sin(du/2)
            D[:,j]=np.arctanh(dx/(1-ts[j]*s*np.sin(u)))
    return T,w,D

def evaluate(s,z,n=48,with_value=False):
    t,l=z[:4],z[4:];T,w,D=quadrature(s,t,n);e=np.sign(D);d=np.abs(D)
    f=d.mean(axis=1)-np.log(np.cosh(T));fc=f-w@f
    g=np.zeros(8);g[:4]=.5*(w*fc)@e
    # For smooth graded quadrature no nodes are on a break point.
    logs=np.log(-np.expm1(-2*d));g[:4]+=.25*w@(e*logs)
    if with_value:v=w@(fc*fc)+w@spence(-np.expm1(-2*d)).sum(axis=1)/8
    for j in range(4):
        for k in range(j):
            a=np.exp(-d[:,j]-d[:,k]+1j*(l[j]-l[k]));L=np.log1p(-a)
            g[j]+=.25*w@(L.real*e[:,j]);g[k]+=.25*w@(L.real*e[:,k]);u=.25*w@L.imag;g[4+j]+=u;g[4+k]-=u
            if with_value:v+=w@spence(1-a).real/4
    return (v,g) if with_value else g

# coordinates (b,tc,theta,chi) in Fix(sigma tau)
B=np.zeros((8,4));B[:2,0]=[1,-1];B[2:4,1]=[1,-1];B[4:6,2]=[1,-1];B[6:8,3]=[1,-1]
base=np.array([0,0,0,0,0,0,np.pi,np.pi])
# Fix(tau) coordinates (b,tc,theta,d), b = mean latitude first pair,
# d = mean latitude second pair.
L=B.copy();L[:2,0]=[1,1];L[6:8,3]=0;L[2:4,3]=[1,1]
rotation=np.r_[np.zeros(4),np.ones(4)]/2
quot=null_space(rotation[None,:])

def G(s,x,n=48,A=B):return A.T@evaluate(s,base+A@x,n)
def value(s,x,n=48,A=B):return evaluate(s,base+A@x,n,True)[0]
def jac(fun,x,h=1e-5):
    return np.column_stack([(fun(x+v)-fun(x-v))/(2*h) for v in np.eye(len(x))*h])
def full_eigs(s,x,n=64,A=B,h=1e-5):
    z=base+A@x
    H=jac(lambda u:quot.T@evaluate(s,z+quot@u,n),np.zeros(7),h)
    return np.linalg.eigvalsh((H+H.T)/2)
def family(s):
    p,e=fastprop(s);return np.array([0.,-.5*np.log(p),np.arccos(np.sqrt(p)*e),0.])
def fixed_amplitude(sguess,xguess,chi,n=48,A=B):
    def f(y):return G(y[0],np.r_[y[1:],chi],n,A)
    out=root(f,np.r_[sguess,xguess[:3]],tol=1e-9)
    assert np.linalg.norm(out.fun,np.inf)<2e-8,(chi,out.message,out.x,out.fun)
    return np.r_[out.x[0],out.x[1:],chi]

def tangent(y,n=48,A=B):
    j=jac(lambda v:G(v[0],v[1:],n,A),y);_,_,vh=np.linalg.svd(j);return vh[-1]
def path(y,ds,n=48,A=B,nsteps=300):
    # pseudo-arclength predictor/corrector, step oriented towards positive amplitude
    tv=tangent(y,n,A);tv*=np.sign(tv[-1]);rows=[]
    for i in range(nsteps):
        s=y[0];x=y[1:];v=value(s,x,n,A);e=full_eigs(s,x,n,A);z=base+A@x
        beta=np.arctanh(s);edge=np.min(np.abs(np.abs(z[:4])-beta));caps=np.sum(np.abs(z[:4])>beta)
        res=np.linalg.norm(G(s,x,n,A),np.inf)
        row=[s,*x,v,merc(s),*e,edge,caps,res,*tv];rows.append(row)
        if i%10==0:print('path',i,'s,x',y,'eig',e,'edge',edge,'res',res,flush=True)
        if s<.005 or s>.995 or np.max(np.abs(z[:4]))>8 or abs(x[-1])>3.2 or edge<1e-7:break
        step=ds
        while step>1e-6:
            pred=y+step*tv
            def fun(q):
                if not 0<q[0]<1:return np.ones(5)*1e2
                return np.r_[G(q[0],q[1:],n,A),tv@(q-pred)]
            out=root(fun,pred,tol=1e-9)
            if np.linalg.norm(out.fun,np.inf)<1e-8 and np.linalg.norm(out.x-pred)<step*.8:break
            step/=2
        else:print('corrector failed',y,flush=True);break
        y=out.x;tt=tangent(y,n,A);tv=tt*np.sign(tt@tv)
    return np.array(rows)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--nodes',type=int,default=48);ap.add_argument('--step',type=float,default=.01);ap.add_argument('--steps',type=int,default=300);ap.add_argument('--branch',choices=['s1','s2','s3'],default='s3');ap.add_argument('--output',default='branch.csv');a=ap.parse_args();n=a.nodes
    ss={'s1':.1194271143,'s2':.1230722902,'s3':.3607756063}[a.branch];A=L if a.branch=='s1' else B;x=family(ss);H=jac(lambda z:G(ss,z,n,A),x);print('s0',ss,'x0',x,'gradient',G(ss,x,n,A),'restricted Hessian',H,flush=True)
    # Solve directly at fixed amplitude with near-null tangent prediction.
    ev,vec=np.linalg.eigh((H+H.T)/2);u=vec[:,np.argmin(abs(ev))];chi=.02;x=x+u*(chi/u[-1]);y=fixed_amplitude(ss,x,chi,n,A);print('initial broken solution',y,flush=True)
    rows=path(y,a.step,n,A,a.steps)
    hdr=['s','b','tc','theta','chi_or_d','variance','mercator',*[f'eig{i}' for i in range(7)],'turning_edge_distance','outside_band','residual',*[f'tangent{i}' for i in range(5)]]
    np.savetxt(a.output,rows,delimiter=',',header=','.join(hdr),comments='')
    print('wrote',a.output,len(rows),flush=True)
