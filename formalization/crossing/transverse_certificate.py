#!/usr/bin/env python3
"""Binary64 outward interval certificate for transverse stability on the two-ring minimum branch.
Uses NumPy for vectorized interval Riemann sums. Each elementary arithmetic
operation is widened by nextafter; transcendental functions use convergent
series with explicit remainders. Requires IEEE-754 round-to-nearest binary64,
correct nextafter, no fast-math, and analytic identities in the accompanying text.
Generation uses SciPy only to propose phase brackets; replay does not trust them.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import argparse,json,time,math
import numpy as np

D=lambda x: np.nextafter(x,-np.inf)
U=lambda x: np.nextafter(x,np.inf)
class V:
    __array_priority__=1000
    def __init__(self,l,h=None):
        self.l=np.asarray(l,dtype=np.float64); self.h=np.asarray(l if h is None else h,dtype=np.float64)
    def __add__(self,o):
        o=val(o); return V(D(self.l+o.l),U(self.h+o.h))
    __radd__=__add__
    def __neg__(self): return V(-self.h,-self.l)
    def __sub__(self,o): return self+-val(o)
    def __rsub__(self,o): return val(o)+-self
    def __mul__(self,o):
        o=val(o); a=self.l*o.l; b=self.l*o.h; c=self.h*o.l; d=self.h*o.h
        return V(D(np.minimum(np.minimum(a,b),np.minimum(c,d))),U(np.maximum(np.maximum(a,b),np.maximum(c,d))))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=val(o)
        if np.any((o.l<=0)&(o.h>=0)): raise ValueError('division by interval containing zero')
        return self*V(D(1/o.h),U(1/o.l))
    def __rtruediv__(self,o): return val(o)/self
    def sq(self):
        a=self.l*self.l; b=self.h*self.h
        return V(np.where((self.l<=0)&(self.h>=0),0,D(np.minimum(a,b))),U(np.maximum(a,b)))
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        if n==0:return V(1)
        if n==1:return self
        w=(self**(n//2)).sq()
        return w*self if n%2 else w
    def __repr__(self):return f'[{self.l}, {self.h}]'
def val(x): return x if isinstance(x,V) else V(x)
def rat(x):
    q=F(x); f=float(q)
    # Convert the rational exactly to an enclosure, not a nearest-only point.
    fq=F.from_float(f)
    return V(D(f) if fq>q else f,U(f) if fq<q else f)
def box(l,h):return V(rat(l).l,rat(h).h)
PI=box(F('3.14159265358979323846264338327950288'),F('3.14159265358979323846264338327950289'))
L=PI/2
# Degree-26/25 Taylor polynomial bounds valid for |x| <= 2.
# A symmetric 2^-60 remainder dominates the first omitted term in each case.
ERR=rat(F(1,2**60))
COEFF={j:[rat(F((-1)**k,math.factorial(2*k+j))) for k in range(13 if j==1 else 14)] for j in (0,1)}
# sinc uses sin coefficients; sin itself uses x*sinc(x).
def poly_end(x,j):
    assert np.all(np.abs(x)<=2)
    xx=V(x); z=xx.sq(); cs=COEFF[j]; w=cs[-1]
    for c in reversed(cs[:-1]):w=c+z*w
    return w+V(-ERR.h,ERR.h)
def sinv(x):
    # Inputs are phases in [0, pi/2]. Clip only using this analytic domain.
    lo=np.clip(x.l,0,L.l); hi=np.clip(x.h,0,L.h)
    l=V(lo)*poly_end(lo,1); h=V(hi)*poly_end(hi,1)
    return V(np.maximum(0,l.l),np.where(x.h>=L.l,1,np.minimum(1,h.h)))
def cosv(x):
    assert np.all(x.h<=.751)
    lo=np.maximum(0,x.l); hi=np.maximum(0,x.h)
    return V(poly_end(hi,0).l,np.minimum(1,poly_end(lo,0).h))
def sinc(x):
    assert np.all(x.h<=.751)
    lo=np.maximum(0,x.l); hi=np.maximum(0,x.h)
    return V(poly_end(hi,1).l,np.minimum(1,poly_end(lo,1).h))
AT=[rat(F(1,2*k+1)) for k in range(40)]
def at_end(x):
    xx=V(x); z=xx.sq(); w=AT[-1]
    for c in reversed(AT[:-1]): w=c+z*w
    y=xx*w
    tail=V(np.abs(x))**81/(81*(1-z))
    return y+V(-tail.h,tail.h)
def atanh(x):
    assert np.all(x.l>-1) and np.all(x.h<1)
    return V(at_end(x.l).l,at_end(x.h).h)
def log(x):
    assert np.all(x.l>0)
    # All log arguments here are in (0,2]; ln(16s) is evaluated as 4ln2+ln(s).
    z=(x-1)/(x+1)
    return 2*atanh(z)
LN2=log(V(2))
@lru_cache(None)
def panels(n):
    assert n>0 and n&(n-1)==0
    k=np.arange(n,dtype=np.float64)
    return V(k/n,(k+1)/n)
def integral(x):
    l,h=np.broadcast_arrays(x.l,x.h)
    n=l.size
    assert n>0 and n&(n-1)==0
    while l.size>1:
        l=D(l[::2]+l[1::2]); h=U(h[::2]+h[1::2])
    return V(l[0],h[0])/n
@lru_cache(None)
def q0point(s):
    s=rat(s); n=128; k=np.arange(n,dtype=np.float64)
    # concavity: composite trapezoid <= integral <= composite midpoint.
    f=lambda x:log(1+s*sinv(L*V(x)))
    low=integral((f(k/n)+f((k+1)/n))/2).l
    high=integral(f((k+.5)/n)).h
    return 4*LN2+log(s)-2*V(low,high)-PI*s+s.sq()
def q0(lo,hi):
    # d/ds Q(s,0)=1/s+2s-pi-2M'(s)<0 for 1/2<=s<=1.
    return V(q0point(hi).l,q0point(lo).h)
def series_A(s,a,r):
    # A(y)/a, with y=a*r; regular even at a=0.
    mom=V(1); A=V(0)
    for k in range(1,13):
        mom=mom*rat(F(2*k,2*k+1))
        A+=(PI-s**(2*k+1)*mom)*r**(2*k+1)*a**(2*k)/(2*k+1)
    y=s*sinv(a)
    tail=PI*r**27*a**26/(27*(1-y.sq()))
    return A+V(0,tail.h)
def slope(lo,hi,a,n):
    s=box(lo,hi); x=panels(n); y=s*sinv(a); r=s*sinc(a); ax=a*x
    R=s*sinv(ax)
    diff=(2*integral(log(cosv(ax)))+(s.sq()-PI*s)*(sinc(a)-1)-series_A(s,a,r)
          +integral(log(1-R*y))-4*a.sq()/PI*integral(x*s*cosv(ax)/(1-R.sq()))
          +log(1+y.sq())-2*log(1-y.sq()))
    return q0(lo,hi)+diff

def slope_s(s,a,n):
    x=panels(n); ax=a*x; si=sinv(ax); co=cosv(ax); sa=sinv(a); r=s*sinc(a); y=s*sa; R=s*si
    Mprime=integral(sinv(L*x)/(1+s*sinv(L*x)))
    d0=1/s-2*Mprime-PI+2*s
    dA=V(0); mom=V(1)
    for k in range(1,13):
        mom=mom*rat(F(2*k,2*k+1))
        dA+=(PI-2*s**(2*k+1)*mom)*r**(2*k+1)*a**(2*k)/s
    tail=PI*r**27*a**26/(s*(1-y.sq()))
    dA+=V(0,tail.h)
    return (d0+(2*s-PI)*(sinc(a)-1)-dA
            -integral(2*s*si*sa/(1-R*y))
            -4*a.sq()/PI*integral(x*co*(1+R.sq())/(1-R.sq())**2)
            +2*y*sa/(1+y.sq())+4*y*sa/(1-y.sq()))

def centered_slope(lo,hi,a,n):
    m=(lo+hi)/2
    return slope(m,m,a,n)+slope_s(box(lo,hi),a,min(256,n))*box(lo-m,hi-m)

def derivative_over_phase(s,a,n):
    x=panels(n); ax=a*x; si=sinc(ax); co=cosv(ax); sa=sinc(a); ca=cosv(a)
    y=s*sinv(a); yp=s*ca; r=s*sa; tp=yp/(1-y.sq())
    clausen=-2*integral(x.sq()*si/co)
    linear=(PI*s-s.sq())*integral(x.sq()*si)
    rem=V(0); mom=V(1)
    for k in range(1,13):
        mom=mom*rat(F(2*k,2*k+1))
        rem+=(PI-s**(2*k+1)*mom)*r**(2*k)*a**(2*k-2)*(yp-r/(2*k+1))
    tail=PI*r**26*a**24*(yp+r)/(1-y.sq())
    rem+=V(-tail.h,tail.h)
    inner=-integral(s.sq()*x*(co*sa+si*ca)/(1-s.sq()*sinv(ax)*sinv(a)))
    return clausen+linear-rem+inner-4/PI*tp+r*yp*(2/(1+y.sq())+4/(1-y.sq()))

def tilt_entries(lo,hi,b,c,n):
    s=box(lo,hi); a=box(b,c); x=panels(n); p=2*a/PI; y=s*sinv(a); yp=s*cosv(a); tp=yp/(1-y.sq())
    R1=s*sinv(a*x); R2=s*sinv(a*(1-x)+L*x)
    # Pair X=+R and X=-R in P_s.  The integrands are regular including s=1.
    ps=p*integral(y*(1-R1.sq())/(1-(R1*y).sq()))+(1-p)*integral(R2*(1-y.sq())/(1-(R2*y).sq()))
    k=2*y/(1+y.sq()); pc=p*k+(1-p)*integral(2*R2/(1+R2.sq()))
    C=(1-p)*integral(2*R2/(1+R2.sq()))-p*k+p.sq(); S=ps-p.sq(); qc=p*(1-y.sq())/(1+y.sq()); ab=2-pc-ps
    ell4=p*a*derivative_over_phase(s,a,n)/tp
    # ell4 is used ONLY at stationary points. No claim about off-branch Hessians.
    return ell4+C-S, ab, qc

def det(lo,hi,b,c,n):
    x,z,q=tilt_entries(lo,hi,b,c,n)
    return x*z-q.sq()

# Numerical proposal only; its output is checked independently in certify().
def root(s):
    from scipy.optimize import brentq
    from scipy.special import roots_legendre
    x,w=nodes(); a0=1e-5
    def f(a):
        y=s*np.sin(a); t=np.arctanh(y); h=np.pi/2-a
        r1=s*np.sin(a*x); r2=s*np.sin(a+h*x)
        M=np.dot(w,np.log1p(s*np.sin(np.pi/2*x)))
        N=M+2*a*a/np.pi*np.dot(w,x*s*np.cos(a*x)/(1-r1*r1))
        U=np.dot(w,np.log1p(-(r1*y)**2)/2)+h/a*np.dot(w,np.arctanh(r2*y))
        return np.log(2*s)+2*np.dot(w,np.log(2*np.cos(a*x)))+U-np.pi*t/a-2*N+np.log(2*(1+y*y))-2*np.log1p(-y*y)
    if f(a0)>=0:return 0.
    return brentq(f,a0,.75,xtol=1e-12)
@lru_cache(None)
def nodes():
    from scipy.special import roots_legendre
    x,w=roots_legendre(64); return (x+1)/2,w/2
@lru_cache(None)
def proposed(s):return root(float(s))

def certify(row):
    l,h,b,c=map(F,row['box']); n=row['panels']
    assert F(69,100)<=l<h<=1 and 0<=b<c<=F(3,4)
    # b=0 needs no strict slope check, since positive root existence is a prerequisite.
    bl=centered_slope(l,h,rat(b),n) if b else None
    cr=centered_slope(l,h,rat(c),n)
    v=det(l,h,b,c,min(n,2048))
    assert all(np.isfinite(w.l) and np.isfinite(w.h) and w.l<=w.h for w in [cr,v]+([] if bl is None else [bl]))
    return (bl is None or bl.h<0) and cr.l>0 and v.l>0,bl,cr,v

def generate():
    stack=[(F(69,100),F(1))]; rows=[]; tries=0; start=time.monotonic()
    while stack:
        l,h=stack.pop(); mid=(l+h)/2
        roots=[proposed(l),proposed(mid),proposed(h)]
        # Try wider brackets if the slope enclosure is inconclusive.  Exact rational endpoints.
        n=1024 if l<F(9,10) else 4096
        passed=False
        for pad in ([.002,.005,.012,.025] if l<F(9,10) else [.0004,.0007,.001,.0015,.0025,.005]):
            b=max(F(0),F(math.floor((min(roots)-pad)*1000000),1000000)); c=min(F(3,4),F(math.ceil((max(roots)+pad)*1000000),1000000))
            row={'box':list(map(str,(l,h,b,c))),'panels':n}; tries+=1
            try: ok,bl,cr,v=certify(row)
            except (ValueError,AssertionError,FloatingPointError):ok=False
            if ok:
                row.update({'det_lower':float(v.l),'left_upper':None if bl is None else float(bl.h),'right_lower':float(cr.l)})
                rows.append(row);passed=True
                if len(rows)%20==0: print('progress',len(rows),'pending',len(stack),'s',float(h),'seconds',time.monotonic()-start,flush=True)
                break
        if not passed:
            if h-l<F(1,2**22):
                raise RuntimeError(('unresolved',str(l),str(h),roots,bl,cr,v))
            stack.extend([(mid,h),(l,mid)])
    return {'domain':['69/100','1'],'rows':rows,'tries':tries,'elapsed':time.monotonic()-start}

def coverage(data):
    assert list(map(F,data['domain']))==[F(69,100),F(1)]
    end=F(69,100)
    for row in sorted(data['rows'],key=lambda r:F(r['box'][0])):
        l,h,b,c=map(F,row['box']); assert l==end and l<h and 0<=b<c<=F(3,4); end=h
    assert end==1

def arithmetic_checks():
    # Rational validation of the pi enclosure via Machin's identity, and
    # the uniform Taylor truncation bounds on [0,2].
    def atan_bounds(q):
        k=40
        p=sum(((-1)**j*q**(2*j+1)/F(2*j+1) for j in range(k)),F(0))
        return p,p+q**(2*k+1)/F(2*k+1)
    a,b=atan_bounds(F(1,5)); c,d=atan_bounds(F(1,239))
    assert F('3.14159265358979323846264338327950288') < 16*a-4*d < 16*b-4*c < F('3.14159265358979323846264338327950289')
    assert F(2**26,math.factorial(27))<F(1,2**60)
    assert F(2**28,math.factorial(28))<F(1,2**60)
    assert np.finfo(np.float64).nmant==52 and np.finfo(np.float64).iexp==11
    assert np.float64(1)+np.float64(2**-53)==np.float64(1)
    print('ARITHMETIC PASS (Machin pi enclosure, Taylor tails, basic binary64 checks)',flush=True)

def main():
    if not __debug__:raise RuntimeError('Do not run with Python -O: checks use assertions')
    arithmetic_checks()
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--generate',action='store_true');parser.add_argument('--coverage-only',action='store_true');parser.add_argument('--certificate',default=str(Path(__file__).with_name('transverse-certificate.json')));args=parser.parse_args()
    path=Path(args.certificate); start=time.monotonic()
    if args.generate:
        data=generate(); coverage(data); path.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8'); print('GENERATED',len(data['rows']),data['tries'],data['elapsed'],flush=True)
    else:
        data=json.loads(path.read_text());coverage(data); print('COVERAGE PASS',len(data['rows']),flush=True)
        if not args.coverage_only:
            margin=math.inf
            for row in data['rows']:
                ok,bl,cr,v=certify(row);assert ok,(row,bl,cr,v);margin=min(margin,float(v.l))
            print('REPLAY PASS',len(data['rows']),'minimum determinant margin',margin,'seconds',time.monotonic()-start,flush=True)
if __name__=='__main__': main()
