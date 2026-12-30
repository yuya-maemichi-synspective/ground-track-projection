#!/usr/bin/env python3
"""Latitude-shift pitchfork at s1. Uses prior binary64 interval primitives.
Coordinates: (t1,t2,t3,t4)=(a,a,tc+k*a,-tc+k*a), longitudes fixed.
At s1 k=-H12/H22; normalization is equatorial ordinate a.
All integration bounds use phase panels from the original checker.
"""
from check_equatorial_bifurcation import C,cc,lim1,lim2
from check_equatorial_transverse_roots import *

def quartic(s,p,e,n):
    q=p*e.sq();c=sqrt(q);rho=sqrt(p);v=p*e
    Z=phases(n);x=s*Z;R=(1-x)/(1+x);R=V(R.l,np.minimum(1,R.h))
    h=1/(PI*s);h2=h*(1/s.sq()-2);M=mean(log(1+x));G=-mean(log(1-x.sq()))/2
    Np=1+2*v+p;Nm=1+2*v*R+p*R.sq()
    Sp=2*(e+1)/Np;Sm=2*mean((e*R+R.sq())/Nm);S=(Sp+Sm)/2
    cp=(mean(1/(R-p)+R/(1-p*R))-S)/4
    cross=(Sp-Sm)/8
    assert cp.l>0
    k=-cross/cp
    gam=-24*h.sq()-4*h+4*h2*(2*log(4*s)-M-4)
    zee=C(2*q-1,2*sqrt(q*(1-q)))
    z=C(-rho*c,-rho*sqrt(1-q));zr=z*C(R)
    def li2neg(x):return x*(1+x)/(1-x)**3
    direct=[gam/192,
      (-h/6-h.sq()-M*h2/6)/8,
      mean(lim2(zee*C(R)).re)/6+h2*log(4*(1-q))/48+h/(24*(1-q)),
      (h2*G-h)/24,
      ((1-k)**4*lim2(z).re+(1+k)**4*mean(lim2(zr).re))/48,
      -h*(3*k.sq()-2*k+1)*lim1(z).re/6+h2*log(Np)/24,
      k**4*mean(li2neg(p/R)+li2neg(p*R))/12]
    C4=sum(direct,V(0))
    sj=J.variable(s,0);pj=J.variable(p,1);ej=J.variable(e,2)
    qj=pj*ej.sq();vj=pj*ej;xx=sj*J(Z);r=(1-xx)/(1+xx)
    npj=1+2*vj+pj;nmj=1+2*vj*r+pj*r.sq()
    spj=2*(ej+1)/npj;smj=2*jmean((ej*r+r.sq())/nmj);sjx=(spj+smj)/2
    cpj=(jmean(1/(r-pj)+r/(1-pj*r))-sjx)/4
    crossj=(spj-smj)/8
    ep=blocks(s,p,e,n)[0]
    Qj=ep+2*J(k)*pj*crossj+J(k.sq())*pj*cpj
    g1,g2=Qj.d[1:]
    f1,f2=derivatives(s,p,e,n)
    h11=f1.d[1]+e*f2.d[1];h12=p*f2.d[1];h22=p*f2.d[2]
    det=h11*h22-h12.sq();assert h11.l>0 and det.l>0
    corr=(h22*g1.sq()-2*h12*g1*g2+h11*g2.sq())/(2*det)
    reduced=C4-corr
    print('s,p,eta,k',s,p,e,k,flush=True)
    print('direct terms',direct,'sum',C4,flush=True)
    print('H family',h11,h12,h22,'det',det,'grad Q',g1,g2,flush=True)
    print('correction',corr,'reduced quartic',reduced,flush=True)
    return reduced

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    prerequisites();l,h=Q(11935,100000),Q(11950,100000);n=32768
    for a,sgn in ((l,-1),(h,1)):
        B,*_=enclosure(a,a,n);assert valid_domain(rat(a),*B).all()
        d=blocks(rat(a),*B,n)[2].x;print('endpoint',a,d,flush=True);assert (sgn*d).l>0
    S=iv(l,h);B,dp,de=enclosure(l,h,n);assert valid_domain(S,*B).all()
    coef=quartic(S,*B,n);assert coef.h<0
    p,e=B;H=blocks(S,p,e,n);det=H[2];ds=det.d[0]+det.d[1]*dp+det.d[2]*de
    qp=ds/H[1].x;assert qp.l>0
    print('delta_L derivative',ds,'Q derivative at s1',qp,flush=True)
    print('leading amplitude coefficient',sqrt(-qp/(2*coef)),flush=True)
    print('PASS: reduced quartic sign and transversality',coef,flush=True)
