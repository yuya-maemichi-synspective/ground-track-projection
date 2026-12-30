"""Independent numerical evaluation of direct and reduced quartics.
No interval claims. Uses general variance and gradient, not seven-term expansion.
"""
import numpy as np
from scipy.optimize import root,brentq
from occupancy_symmetry_branch_stable import *
np.set_printoptions(precision=10)
for name,A,ss in [('s1',L,.1194271143),('s2',B,.1230722902)]:
    n=160
    def sym(s):
        x=family(s);o=root(lambda v:G(s,np.r_[0,v,0],n,A)[1:3],x[1:3],tol=1e-11)
        return np.r_[0,o.x,0]
    def H(s,x):
        h=jac(lambda v:G(s,v,n,A),x,2e-6);return (h+h.T)/2
    def degeneracy(s):return np.linalg.det(H(s,sym(s))[np.ix_([0,3],[0,3])])
    s0=brentq(degeneracy,ss-.002,ss+.002,xtol=1e-13);x0=sym(s0);ev,U=np.linalg.eigh(H(s0,x0));u=U[:,np.argmin(abs(ev))];u=u/u[0]
    v0=value(s0,x0,n,A);print(name,'s0',s0,'u',u,flush=True)
    for a in [.008,.004,.002,.001]:
        x=x0+a*u
        direct=(value(s0,x,n,A)-v0)/a**4
        # Eliminate family directions and the noncritical latitude/longitude direction by stationarity.
        rr=root(lambda z:G(s0,np.r_[a,z],n,A)[1:],x[1:],tol=1e-11);y=np.r_[a,rr.x]
        red=(value(s0,y,n,A)-v0)/a**4
        # Solve for s and other coordinates at fixed equatorial amplitude.
        rr2=root(lambda z:G(z[0],np.r_[a,z[1:]],n,A),np.r_[s0,y[1:]],tol=1e-11)
        sb=rr2.x[0];xb=np.r_[a,rr2.x[1:]];e=full_eigs(sb,xb,n,A,h=2e-6)
        print('a',a,'direct',direct,'reduced',red,'branch slope',(sb-s0)/a**2,'Morse index',sum(e<0),'eigs',e,'res',np.max(abs(rr2.fun)),flush=True)
