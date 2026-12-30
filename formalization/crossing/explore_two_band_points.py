import numpy as np
from scipy.special import spence, roots_legendre
from scipy.optimize import minimize, minimize_scalar, brentq
from functools import lru_cache
@lru_cache(None)
def nodes(n):
    z,w=roots_legendre(n);return z,w

def quad(s,ts=(),n=160):
    z,w=nodes(n); cuts=sorted(set([-np.pi/2,np.pi/2]+[np.arcsin(np.tanh(t)/s) for t in ts if abs(np.tanh(t))<s]));
    u=np.concatenate([(b+a)/2+(b-a)/2*z for a,b in zip(cuts,cuts[1:])]); ww=np.concatenate([(b-a)/(2*np.pi)*w for a,b in zip(cuts,cuts[1:])]);return np.arctanh(s*np.sin(u)),ww

def li(r):return spence(1-r)
def D(r,c):return spence(1-r*(c+1j*np.sqrt(max(0,1-c*c)))).real

def variance(s,t,l,n=160):
    T,w=quad(s,t,n);r=np.exp(-abs(T[:,None]-np.array(t)));f=abs(T[:,None]-t).mean(axis=1)-np.log(np.cosh(T));v=w@((f-w@f)**2);v+=w@li(r*r).sum(axis=1)/8
    for j in range(4):
        for k in range(j):v+=w@D(r[:,j]*r[:,k],np.cos(l[j]-l[k]))/4
    return v

def family(s,rho,c,n=160):
    if rho==0:return variance(s,[0,0,30,-30],[np.arccos(c),-np.arccos(c),np.pi,np.pi],n)
    return variance(s,[0,0,-np.log(rho),np.log(rho)],[np.arccos(c),-np.arccos(c),np.pi,np.pi],n)
def opt(s,cap=True,n=160):
    lim=np.sqrt((1-s)/(1+s)) if cap else 1.
    return min([minimize(lambda a:family(s,*a,n),x,bounds=[(1e-7,lim),(0,1)],method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-13}) for x in [[lim*.4,.4],[lim*.9,.8],[lim*.1,.1]]],key=lambda r:r.fun)
def merc(s):return .5*li((s/(1+np.sqrt(1-s*s)))**4)
def ring(s,n=160):
    def fun(omega):
        t=np.arctanh(s*np.sin(omega));return variance(s,[t,t,-t,-t],[0,np.pi,np.pi/2,-np.pi/2],n)
    return minimize_scalar(fun,bounds=(0,.75),method='bounded').fun

def hessian(s,rho,c,h=1e-3,n=240):
    # fix the longitude of the last point, retaining four latitudes and three longitudes
    x=np.array([0.,0.,-np.log(rho),np.log(rho),np.arccos(c),-np.arccos(c),np.pi]);
    def f(x):return variance(s,x[:4],np.r_[x[4:],np.pi],n)
    I=np.eye(7)*h;v=f(x); H=np.empty((7,7))
    for j in range(7):
        H[j,j]=(f(x+I[j])-2*v+f(x-I[j]))/h**2
        for k in range(j):H[j,k]=H[k,j]=(f(x+I[j]+I[k])-f(x+I[j]-I[k])-f(x-I[j]+I[k])+f(x-I[j]-I[k]))/(4*h*h)
    return np.linalg.eigvalsh(H)
if __name__=='__main__':
    for s in [.62,.7,.75,.77,.78,.8,.83,.85,.88,.9,.92,.94,.96,.98]:
        o=opt(s);p=opt(s,False); print(s,*o.x,o.fun,merc(s),ring(s), 'all',*p.x,p.fun,'H',hessian(s,*o.x)[0],flush=True)
    for f,hi in [(lambda s:opt(s).fun-merc(s),.94),(lambda s:opt(s).fun-ring(s),.98)]:
        print('crossing',brentq(f,.7,hi,xtol=1e-10))
