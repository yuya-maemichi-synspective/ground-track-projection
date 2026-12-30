#!/usr/bin/env python3
"""Analytic Hessian entries evaluated by floating-point quadrature.
Coordinates: four Mercator ordinates followed by four longitudes.
At poles, use stereographic complex cap coordinates instead.
"""
import numpy as np
from explore_two_band_points import quad,opt,hessian,merc,ring, family

def matrix(s,rho,c,n=512):
    T,w=quad(s,[0],n); r0=np.exp(-abs(T)); x=np.tanh(abs(T));h0=1/(np.pi*s)
    M=w@np.log1p(x);G=w@np.log(np.cosh(T));kappa=-2+4*h0*(2*np.log(4*s)-M)
    r=np.column_stack([r0,r0,rho*np.exp(T),rho*np.exp(-T)])
    ep=np.column_stack([-np.sign(T),-np.sign(T),np.ones_like(T),-np.ones_like(T)])
    m=w@ep;theta=np.arccos(c);lam=[theta,-theta,np.pi,np.pi];H=np.zeros((8,8))
    H[0,0]=H[1,1]=kappa/16
    for j in (2,3): H[j,j]=w@(r[:,j]**2/(1-r[:,j]**2))/2
    for j in range(4):
        for k in range(j):
            delta=lam[j]-lam[k]; C=np.cos(delta);S=np.sin(delta);R=r[:,j]*r[:,k];N=1-2*R*C+R**2;P=(1-R**2)/N
            a=w@(P-1);b=w@(ep[:,j]*ep[:,k]*P)-m[j]*m[k]
            H[j,k]+=b/8;H[k,j]+=b/8
            for u,v in [(j,k),(k,j)]:
                d=a
                if u<2:
                    fdiff=-M if v<2 else G
                    R0=1 if v<2 else rho
                    d+=2*h0*fdiff+2*h0*np.log(1-2*R0*C+R0**2)
                H[u,u]+=d/8
                mix=w@(2*ep[:,u]*R*S/N)/8
                H[u,4+j]+=mix;H[u,4+k]-=mix
                H[4+j,u]+=mix;H[4+k,u]-=mix
            H[4+j,4+j]-=a/8;H[4+k,4+k]-=a/8;H[4+j,4+k]+=a/8;H[4+k,4+j]+=a/8
    return H

def blocks(H):
    e=np.eye(8);z=np.sqrt(2);basis=[[(e[2]-e[3])/z,(e[4]-e[5])/z],[(e[0]+e[1])/z,(e[2]+e[3])/z],[(e[0]-e[1])/z,(e[6]-e[7])/z],[(e[4]+e[5]-e[6]-e[7])/2]]
    return [np.array(B)@H@np.array(B).T for B in basis]

def pole_blocks(s,n=512):
    T,w=quad(s,[0],n);x=np.tanh(abs(T));R=np.exp(-2*abs(T));h=1/(np.pi*s);M=w@np.log1p(x);G=w@np.log(np.cosh(T));k=-2+4*h*(2*np.log(4*s)-M)
    d=k/16+(-2*h*M+4*h*np.log(2)+w@x-1+4*h*G)/8
    hcommon=d+(w@x)/8;hdiff=d-(w@x)/8
    J2=(w@(1/R+R))/2;K2=(1+w@(R**2))/2;A=.5*(w@(R/(1+R)));B=(J2+1-K2)/4;C=(1+w@R)/2
    # coefficients of quadratic forms, not unit-coordinate Hessian eigenvalues.
    return [np.array([[A,C/2],[C/2,B]]),np.array([[hdiff,(1-w@R)/4],[(1-w@R)/4,B-.5+K2/2]]),np.array([[hcommon]]),np.array([[B-.5]]),np.array([[B+K2/2]])]

if __name__=='__main__':
    for s in [.01,.05,.1,.2,.3,.4,.5,.6,.62,.7,.75,.7788,.8,.83,.85,.88,.9,.903,.9032]:
        o=opt(s);H=matrix(s,*o.x);b=blocks(H);print(f'{s:.6f}', 'rho,c',o.x,'eigs',[list(np.linalg.eigvalsh(x)) for x in b], 'fd', hessian(s,*o.x,h=5e-4,n=320)[0] if s in [.62,.8,.9] else '',flush=True)
    for s in [.90322,.91,.94,.95,.98,.99,.999]:print('pole',s,[list(np.linalg.eigvalsh(x)) for x in pole_blocks(s)])
