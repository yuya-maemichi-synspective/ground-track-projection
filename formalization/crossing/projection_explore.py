import numpy as np
from scipy.special import roots_legendre,spence
from scipy.optimize import differential_evolution,minimize_scalar
from functools import lru_cache
@lru_cache(None)
def rule(n):
    a,b=roots_legendre(n);return np.pi/2*a,b/2

def lower(s,xi,lam_bc,n=24):
    U,w=rule(256);T=np.arctanh(s*np.sin(U));beta=np.arctanh(s);t=np.arctanh(s*np.asarray(xi));r=np.exp(-abs(T[:,None]-t));f=abs(T[:,None]-t).sum(axis=1)/4-np.log(np.cosh(T));v=w@((f-w@f)**2)
    for k in range(1,n+1):
        a=r[:,0]**k+r[:,1]**k*np.exp(1j*k*lam_bc)
        # orthogonal projection onto even and odd cap exponentials
        c=np.cosh(k*T);d=np.sinh(k*T)
        b=a-c*(w@(c*a))/(w@(c*c))-d*(w@(d*a))/(w@(d*d))
        v+=w@(abs(b)**2)/(8*k*k)
    return v
if __name__=='__main__':
    for s in [.62,.65,.67,.7,.73,.75,.77,.779]:
        r=differential_evolution(lambda z:lower(s,z[:2],z[2]),[(-1,1),(-1,1),(0,np.pi)],seed=34,tol=1e-6)
        m=spence(1-(s/(1+np.sqrt(1-s*s)))**4)/2
        print(s,r.fun,m,r.fun-m,r.x,flush=True)
