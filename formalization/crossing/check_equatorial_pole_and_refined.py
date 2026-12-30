#!/usr/bin/env python3
"""Pole Hessian constant inequalities and refined transverse root brackets."""
from check_equatorial_transverse_roots import *
import json
from pathlib import Path
from scipy.optimize import brentq
from two_band_hessian import matrix,blocks as numeric_blocks

def pole():
    out=[]
    for l,h in [(Q(9,10),Q(95,100)),(Q(95,100),Q(1))]:
        L=rat(l);H=rat(h);d=sqrt(1-L.sq())
        B=log(8*L)-log(1+2*H/PI)-log((1+d)/2);assert scalar(B.l)>0
        d0=-rat(Q(1,4))+B/(2*PI*H);Y=(2/d-rat(Q(3,2)))/4
        off=H/(PI+2*H);det=d0*Y-off.sq();Xm=(2/d-3)/4
        print('POLE PASS',l,h,'d0',d0,'Yminus',Y,'det',det,'Xminus',Xm,flush=True)
        assert min(scalar(x.l) for x in (d0,Y,det,Xm))>0
        out.append([str(l),str(h),*[scalar(x.l) for x in (d0,Y,det,Xm)]])
    return out

def refine():
    out=[]
    for x,i,sg in [('0.1192',2,-1),('0.1197',2,1),('0.1228',5,1),('0.1234',5,-1),('0.3598',5,-1),('0.3618',5,1)]:
        s=Q(x);B,dp,de=enclosure(s,s,8192);assert valid_domain(rat(s),*B).all()
        H=blocks(rat(s),*B,8192);v=H[i].x
        print('REFINED PASS',x,i,v,flush=True);assert scalar((sg*v).l)>0
        out.append([x,i,scalar(v.l),scalar(v.h)])
    return out

def numerical():
    out=[]
    for a,b,i in [(.10,.12,1),(.12,.13,2),(.35,.37,2)]:
        def det(s):
            p,e=fastprop(Q(str(s)));rho=np.sqrt(p);c=rho*e
            return np.linalg.det(numeric_blocks(matrix(s,rho,c,n=512))[i])
        r=brentq(det,a,b,xtol=2e-14)
        print('NUMERICAL ROOT',i,repr(r),'inclination',np.degrees(np.arcsin(r)),flush=True)
        out.append([i,r,float(np.degrees(np.arcsin(r)))])
    return out

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    prerequisites();data={'pole':pole(),'refined':refine(),'numerical':numerical()}
    Path(__file__).with_name('equatorial-pole-and-refined.json').write_text(json.dumps(data,indent=2))
    print('ALL PASS',flush=True)
