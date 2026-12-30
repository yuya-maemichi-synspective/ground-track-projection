#!/usr/bin/env python3
"""Replay the transition certificate of the two-ring family (mpmath.iv, 25 digits).

Analytic prerequisites: reduced variance, root-count theorem and phase bound
0 < omega_min < 3/4, Mercator monotonicity, and the Gruss/derivative argument
in the accompanying research discussion. This checks the numerical enclosures
and exact rectangle coverage, not those analytic prerequisites.

Usage: uv run --locked python two_ring_transition_certificate.py [--coverage-only]
The data file is expected beside this script; stored margins are not trusted.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import argparse
import json
import time
from mpmath import iv
import iv_outward as ivo

iv.dps = 25
L = iv.pi / 2
DOMAINS = [(F(2,5), F(139,200), F(0), F(0)),
           (F(69,100), F(163,200), F(0), F(3,4))]


def point(q):
    q = F(q)
    return iv.mpf(q.numerator) / q.denominator


def interval(a, b):
    return iv.mpf([point(a).a, point(b).b])


def atanh(x):
    return ivo.ln((1+x)/(1-x))/2


def maximum(x, y):
    return iv.mpf([max(x.a,y.a), max(x.b,y.b)])


@lru_cache(None)
def panels(n):
    return [iv.sin(L*iv.mpf([i,i+1])/n) for i in range(n)]


def li2_partial(z, n):
    p = iv.mpf(0)
    for k in range(n,0,-1):
        p = z*(p + iv.mpf(1)/(k*k))
    return p


def li2_upper(z, n):
    """Pointwise upper bound at the upper endpoint of a nonnegative argument."""
    z = z.b
    tail = (iv.mpf(1)/n).b
    if z < 1:
        tail = min(tail, (z**(n+1)/((n+1)**2*(1-z))).b)
    return li2_partial(z,n)+tail


def mercator_argument(s):
    return (s/(1+iv.sqrt(1-s*s)))**4


def gap_bound(box, n, side):
    """Return an interval whose lower/upper endpoint bounds the true gap.

    Each phase panel encloses its whole integrand range. The variance uses
    a fixed arbitrary center (chosen from the interval mean). Positive Li2
    is bounded by a finite series and a tail bound; negative Li2 is bounded
    by alternating partial sums. Monotonicity of Mercator permits using the
    appropriate endpoint of the s interval. No sampled quadrature is used.
    """
    l,h,b,d = map(F, box)
    s,a = interval(l,h),interval(b,d)
    t = atanh(s*iv.sin(a))
    fs=[]
    w=iv.mpf(0)
    for z in panels(n):
        x=s*z
        r=atanh(x)
        H=-ivo.ln(1-x*x)/2
        m=maximum(r,t)
        fs.append(maximum(ivo.ln(1+x),t-H))
        z1=ivo.exp(-4*abs(r-t))
        z2=ivo.exp(-4*(r+t))
        z3=ivo.exp(-4*m)
        if side=='lower':
            v=z3.b
            w+=(li2_partial(z1.a,12)+li2_partial(z2.a,12))/8
            w+=(-v+v**2/4-v**3/9+v**4/16-v**5/25)/4
        elif side=='upper':
            v=z3.a
            w+=(li2_upper(z1,64)+li2_upper(z2,64))/8
            w+=(-v+v**2/4)/4
        else:
            raise ValueError(side)
    c=(sum(fs)/n).mid
    fs=[f-c for f in fs]
    e=sum(f**2 for f in fs)/n-(sum(fs)/n)**2+w/n
    if side=='lower':
        z=mercator_argument(point(h))
        C=(li2_partial(z,12)+z**13/(169*(1-z)))/2
    else:
        C=li2_partial(mercator_argument(point(l)),12)/2
    return e-C


def cover(domain, rows):
    l,h,b,d=domain
    boxes=[tuple(map(F,r['box'])) for r in rows]
    assert boxes
    for x,y,u,v in boxes:
        assert l<=x<y<=h and b<=u<=v<=d
        assert (u<v) if b<d else (u==v==b)
    xs=sorted({l,h,*[v for x,y,u,v in boxes for v in (x,y)]})
    for x,y in zip(xs,xs[1:]):
        spans=sorted((u,v) for p,q,u,v in boxes if p<=x and y<=q)
        if b==d:
            assert spans==[(b,d)]
        else:
            end=b
            for u,v in spans:
                assert u==end
                end=v
            assert end==d


def arithmetic():
    s=F(163,200)
    # sqrt(1-s^2) < 29/50, and s*sqrt(1-s^2) decreases for s >= s0.
    assert s*s>F(1,2) and 1-s*s<F(29,50)**2
    q=s/(1+F(29,50)); x=q**4
    mercator_lower=2*(x+x*x/2)/(s*F(29,50))
    two_ring_slope_upper=F(7,40)+1/(10*s)
    assert ivo.ln(2).b<point(F(7,10)).a
    assert ivo.ln(2).a>point(F(68,100)).b
    assert iv.sin(point(F(3,4))).b<point(F(7,10)).a
    assert (-ivo.ln(point(F(51,100)))/2).b<point(F(34,100)).a
    assert ivo.ln(1+point(s)).a>point(F(34,100)).b
    assert F(34,100)*F(49,51)/2 < F(17,100)
    assert F(49,289)/2 < F(17,100)
    assert mercator_lower-two_ring_slope_upper>F(1,100)
    print('ARITHMETIC PASS',float(mercator_lower),float(two_ring_slope_upper),flush=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--coverage-only',action='store_true')
    args=p.parse_args()
    path=Path(__file__).with_name('two-ring-transition-certificate.json')
    data=json.loads(path.read_text(encoding='utf-8'))
    assert len(data['regions'])==len(DOMAINS)
    for domain,region in zip(DOMAINS,data['regions']):
        assert tuple(map(F,region['domain']))==domain
        assert all(type(r['panels']) is int and r['panels']>0 for r in region['leaves'])
        cover(domain,region['leaves'])
        print('COVERAGE PASS',region['domain'],len(region['leaves']),flush=True)
    arithmetic()
    if args.coverage_only:
        return
    start=time.monotonic()
    for region in data['regions']:
        margin=float('inf')
        for row in region['leaves']:
            v=gap_bound(row['box'],row['panels'],'lower')
            assert v.a>0,(row,v)
            margin=min(margin,float(v.a))
        print('POSITIVITY PASS',region['domain'],len(region['leaves']),margin,flush=True)
    witness=(F(83,100),F(83,100),F(267,500),F(267,500))
    v=gap_bound(witness,1024,'upper')
    assert v.b<0,v
    print('NEGATIVE WITNESS PASS',str(v),flush=True)
    print('ALL PASS',time.monotonic()-start,flush=True)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    main()
