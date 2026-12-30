#!/usr/bin/env python3
"""Independent floating-point check of the directional quartic, not a certificate."""
import numpy as np
from check_equatorial_transverse_roots import fastprop,numeric_F
from two_band_hessian import matrix,blocks
from explore_two_band_points import variance

s=.3607756063
p,eta=fastprop(s)
rho=np.sqrt(p);c=rho*eta
H=blocks(matrix(s,rho,c,512))
zeta=-H[2][0,1]/H[2][0,0]
print('zeta',zeta,'mixed-tilt Hessian',H[2])
def f(p,e,a,n):
    r=np.sqrt(p);th=np.arccos(r*e);t=-np.log(r)
    return variance(s,[zeta*a,-zeta*a,t,-t],[th,-th,np.pi+a,np.pi-a],n)

def qv(p,e):
    u=np.array([zeta,1.])
    return u@blocks(matrix(s,np.sqrt(p),np.sqrt(p)*e,512))[2]@u

def grad(p,e):
    f1,f2=numeric_F(s,p,e)
    return np.array([f1+e*f2,p*f2])

d=1e-5
g=np.array([(qv(p+d,eta)-qv(p-d,eta))/(2*d),(qv(p,eta+d)-qv(p,eta-d))/(2*d)])
J=np.column_stack([(grad(p+d,eta)-grad(p-d,eta))/(2*d),(grad(p,eta+d)-grad(p,eta-d))/(2*d)])
y=-np.linalg.solve(J,g);Q=qv(p,eta)
print('quadratic coefficient',Q,'grad',g,'H family',J,'normal displacement coefficient',y)
print('nodes amplitude direct_quartic reduced_quartic')
for n in [256,512,1024]:
    v=f(p,eta,0,n)
    for a in [.04,.02,.01]:
        direct=(f(p,eta,a,n)-v-Q*a*a)/a**4
        reduced=(f(p+y[0]*a*a,eta+y[1]*a*a,a,n)-v-Q*a*a)/a**4
        print(n,a,direct,reduced)
