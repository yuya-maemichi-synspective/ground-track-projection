#!/usr/bin/env python3
"""Quartic reduced coefficient at s2, normalized by equatorial Mercator ordinate b.
Uses existing root-count certificate for unique s3 and existing interval backend.
See derivation in accompanying research note. SciPy proposes anchors only.
"""
from check_equatorial_transverse_roots import *

# Complex rectangular intervals, with explicit real arithmetic.
class C:
    def __init__(self,re,im=0): self.re= re if isinstance(re,V) else V(re); self.im=im if isinstance(im,V) else V(im)
    def __add__(self,b):
        b=cc(b);return C(self.re+b.re,self.im+b.im)
    __radd__=__add__
    def __neg__(self):return C(-self.re,-self.im)
    def __sub__(self,b):return self+-cc(b)
    def __mul__(self,b):
        b=cc(b);return C(self.re*b.re-self.im*b.im,self.re*b.im+self.im*b.re)
    __rmul__=__mul__
    def __truediv__(self,b):
        b=cc(b);d=b.re.sq()+b.im.sq();return C((self.re*b.re+self.im*b.im)/d,(self.im*b.re-self.re*b.im)/d)
    def __pow__(self,n):
        r=C(1)
        for _ in range(n):r=r*self
        return r

def cc(b):return b if isinstance(b,C) else C(b)
def lim1(z):return z/(C(1)-z)**2
def lim2(z):return z*(C(1)+z)/(C(1)-z)**3

def quartic(s,p,e,n):
    q=p*e.sq();c=sqrt(q);rho=sqrt(p);v=p*e
    Z=phases(n);x=s*Z;R=(1-x)/(1+x)
    h=1/(PI*s);h2=h*(1/s.sq()-2);M=mean(log(1+x));G=-mean(log(1-x.sq()))/2
    Np=1+2*v+p;Nm=1+2*v*R+p*R.sq()
    S=(2*(e+1)/Np+2*mean((e*R+R.sq())/Nm))/2
    off=sqrt(p*(1-q))*(mean(R/Nm)-1/Np)/4
    ll=p*(S-2/(1-p))/4
    assert ll.h<0
    em0=blocks(s,p,e,n)[3].x
    
    k=V(1); angle=-off/ll  # normalize equatorial ordinate, not cap longitude
    # direct quartic coefficient
    gamma=-24*h.sq()-4*h+4*h2*(2*log(4*s)-M-4)
    L1=-log(4*(1-q))/2;L3=-1/(4*(1-q))
    z=C(-rho*c,-rho*sqrt(1-q));zr=z*C(R)
    a=C(k,-angle);b=C(k,angle)
    direct=[k**4*gamma/192,k**4*(-h/6-h.sq()-M*h2/6)/8,k**4*(-2*h*L3-h2*L1/6)/4,k**4*(h2*G-h)/24,
            ((lim2(z)*a**4).re+mean((lim2(zr)*b**4).re))/48,
            h*k/6*(lim1(z)*C(-k**3+3*k*angle.sq(),2*k.sq()*angle)).re+k**4*h2*log(Np)/24,
            angle**4*p*(1+p)/(6*(1-p)**3)]
    direct_sum=sum(direct,V(0))
    # derivative of Q=k^2 e_-+2k off+ll holding k fixed.
    sj=J.variable(s,0);pj=J.variable(p,1);ej=J.variable(e,2)
    qj=pj*ej.sq();vj=pj*ej;xx=sj*J(Z);r=(1-xx)/(1+xx)
    npj=1+2*vj+pj;nmj=1+2*vj*r+pj*r.sq()
    sjj=(2*(ej+1)/npj+2*jmean((ej*r+r.sq())/nmj))/2
    offj=jsqrt(pj*(1-qj))*(jmean(r/nmj)-1/npj)/4
    llj=pj*(sjj-2/(1-pj))/4
    em=blocks(s,p,e,n)[3]
    Qj=em+2*J(angle)*offj+J(angle.sq())*llj
    g1,g2=Qj.d[1:]
    f1,f2=derivatives(s,p,e,n)
    h11=f1.d[1]+e*f2.d[1];h12=p*f2.d[1];h22=p*f2.d[2]
    det=h11*h22-h12.sq();assert h11.l>0 and det.l>0
    corr=(h22*g1.sq()-2*h12*g1*g2+h11*g2.sq())/(2*det)
    print('s,p,eta,k',s,p,e,angle,flush=True)
    print('direct terms',direct,'sum',direct_sum,flush=True)
    print('H family',h11,h12,h22,'det',det,'grad Q',g1,g2,flush=True)
    print('correction',corr,'reduced quartic',direct_sum-corr,flush=True)
    reduced=direct_sum-corr
    print("unit-direction cubic coefficient",reduced/(1+angle.sq()).sq(),flush=True)
    return reduced

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--part',choices=['endpoints','quartic','all'],default='all')
    args=parser.parse_args()
    prerequisites()
    l,h=Q(12304,100000),Q(12310,100000)
    if args.part in ('endpoints','all'):
        for a,sign in ((l,1),(h,-1)):
            B,*_=enclosure(a,a,32768)
            assert valid_domain(rat(a),*B).all()
            d=blocks(rat(a),*B,32768)[5].x
            print('endpoint',a,d,flush=True)
            assert (sign*d).l>0
        print('PASS refined root bracket (using existing root count)',flush=True)
    if args.part in ('quartic','all'):
        n=32768
        S=iv(l,h);B,dp,de=enclosure(l,h,n)
        assert valid_domain(S,*B).all()
        coef=quartic(S,*B,n)
        assert coef.h<0,'inconclusive quartic sign'
        p,e=B
        H=blocks(S,p,e,n);det=H[5]
        ds=det.d[0]+det.d[1]*dp+det.d[2]*de
        qp=ds/H[4].x  # at the root, derivative of Schur complement
        assert qp.l>0
        print('delta_T derivative',ds,'Q derivative at s2',qp,flush=True)
        print('leading amplitude coefficient',sqrt(-qp/(2*coef)),flush=True)
        print('PASS: reduced quartic sign and transversality',coef,flush=True)
