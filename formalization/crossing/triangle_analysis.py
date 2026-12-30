#!/usr/bin/env python3
"""Pole-triangle numerical evaluation, exact family formula and derived Hessian blocks.
The scalar second derivative is evaluated by differencing the first variation.
All results in this file are numerical, not interval certificates.
"""
from global_search import *
from scipy.optimize import brentq

def vgrad(s,t,n=96):
    T,w,D=quadrature(s,np.array([t]),n);d=D[:,0];eps=np.sign(d);f=(T+3*abs(d))/4-np.log(np.cosh(T));fc=f-w@f
    V=w@(fc*fc)+w@spence(-np.expm1(-6*abs(d)))/8
    G=1.5*w@(fc*eps)+.75*w@(eps*np.log(-np.expm1(-6*abs(d))))
    return V,G

def tmin(s,n=96):
    t=brentq(lambda t:vgrad(s,t,n)[1],np.arctanh(s*np.sin(.2)),np.arctanh(s*np.sin(.6)),xtol=1e-14)
    return vgrad(s,t,n)[0],t

def blocks(s,t,n=96):
    T,w,D=quadrature(s,np.array([t]),n);d=D[:,0];eps=np.sign(d);r=np.exp(-abs(d));R=r*r;N=1+R+R*R;P=(1-R*R)/N;ep=w@P;m=w@eps
    vtt=(vgrad(s,t+1e-5,n)[1]-vgrad(s,t-1e-5,n)[1])/2e-5
    b=(ep-m*m)/8
    A=(w@np.exp(-2*T))/4
    B=vtt/3-3*b;C=3*(1-ep)/8
    D=-np.sqrt(3/2)*(w@(np.exp(-T)*r*eps))/4
    E=-np.sqrt(3/2)*(w@(np.exp(-T)*r))/4
    F=3*(w@(eps*R/N))/8
    H=np.array([[A,D,E],[D,B,F],[E,F,C]])
    # physical tangent metric: south chart w scaled by 1/2, and ring
    # Mercator ordinate & longitude scaled by cosh(t).
    m=np.array([.5,np.cosh(t),np.cosh(t)])
    Htan=m[:,None]*H*m[None,:]
    ev=np.linalg.eigvalsh(Htan)
    return H,vtt/3,np.sort(np.r_[ev,ev,(vtt/3)*np.cosh(t)**2])

if __name__=='__main__':
    for s in [.62,.64,.65,.7,.75,.775,.78,.8,.85,.9,.95,.975,.98,.99]:
        v,t=tmin(s);H,b,ev=blocks(s,t);_,_,Pt=triangle(s);num=numerical_hessian(s,Pt,96)
        print('s',s,'t',t,'V',v,'gradient',vgrad(s,t)[1],'trivial',b,'block',H.tolist(),'eigs',ev.tolist(),'direct_err',max(abs(ev-num)),flush=True)
    for name,f,lo,hi in [('Mercator',merc,.78,.79),('equatorial-pair',lambda s:family(s)[0],.80,.81),('two-ring',lambda s:ring(s)[0],.97,.98)]:
        a=brentq(lambda s:tmin(s)[0]-f(s),lo,hi,xtol=1e-12);print('crossing',name,a,tmin(a),f(a),flush=True)
