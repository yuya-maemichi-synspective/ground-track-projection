#!/usr/bin/env python3
"""Replay certificates for the variance along the two-ring family.
Requires mpmath. The JSON contains rational rectangles and predicate tags;
reported margins are not trusted by this checker. This is an interval-
arithmetic check, not a proof-assistant proof. Analytic prerequisites:
phase slope and centered identities, the signs of Q(s,0) and Q(s,pi/2),
the uniform turning strip estimate, and the existing local bifurcations.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import argparse
import json
import time
import mpmath
from mpmath import iv
import iv_outward as ivo

iv.dps = 30
L = iv.pi / 2


def point(q):
    q = F(q)
    return iv.mpf(q.numerator) / q.denominator


def interval(a, b):
    return iv.mpf([point(a).a, point(b).b])


def atanh(z):
    return ivo.ln((1 + z) / (1 - z)) / 2


@lru_cache(None)
def panels(n):
    return [iv.mpf([k, k + 1]) / n for k in range(n)]


def I(f, n):
    return sum((f(x) for x in panels(n)), iv.mpf(0)) / n


def sinc(a):
    # sinc is decreasing on [0, 3/4]. This avoids 0/0 on the first panel.
    def f(x):
        return iv.mpf(1) if x == 0 else iv.sin(x) / x
    return iv.mpf([f(a.b).a, f(a.a).b])


def Q(s, a, n, form):
    y = s * iv.sin(a)
    t = atanh(y)
    h = L - a
    M = I(lambda x: ivo.ln(1 + s * iv.sin(L * x)), n)
    if form == 'pivot1':
        # The original, separately executed fixed-phase check at omega=1.
        z2 = lambda x: s * iv.sin(a + h * x) * y
    else:
        z2 = lambda x: s * iv.sin(a * (1 - x) + L * x) * y
    U = (I(lambda x: ivo.ln(1 - (s * iv.sin(a * x) * y)**2) / 2, n)
         + h / a * I(lambda x: atanh(z2(x)), n))
    common = ivo.ln(2 * s) + 2 * I(lambda x: ivo.ln(2 * iv.cos(a * x)), n) + U
    if form == 'positive_ibp':
        # N=M+(2a/pi)t-(2/pi)int_0^a t(u)du; combine t terms.
        avg = I(lambda x: atanh(s * iv.sin(a * x)), n)
        return (common - 2 * M - (iv.pi - 2 * a)**2 / (iv.pi * a) * t
                + ivo.ln(2 * (1 + y*y)) - 4 * ivo.ln(1 + y)
                + 4 * a / iv.pi * avg)
    N = M + 2 * a*a / iv.pi * I(
        lambda x: x * s * iv.cos(a*x) / (1 - (s*iv.sin(a*x))**2), n)
    if form == 'pivot1':
        return common - iv.pi*t/a - 2*N + ivo.ln(2*(1+y*y)) - 2*ivo.ln(1-y*y)
    return common - 2*N + (4-iv.pi/a)*t + ivo.ln(2*(1+y*y)) - 4*ivo.ln(1+y)


def Qprime(s, a, n):
    y = s * iv.sin(a)
    yp = s * iv.cos(a)
    t = atanh(y)
    tp = yp / (1-y*y)
    h = L - a
    R1 = lambda x: s * iv.sin(a*x)
    R2 = lambda x: s * iv.sin(a+h*x)
    U = I(lambda x: ivo.ln(1-(R1(x)*y)**2)/2, n) + h/a*I(lambda x: atanh(R2(x)*y), n)
    V = 2/iv.pi * (a*I(lambda x: -R1(x)**2*y/(1-(R1(x)*y)**2), n)
                   + h*I(lambda x: R2(x)/(1-(R2(x)*y)**2), n))
    B = -(iv.pi-2*a)**2/(iv.pi*a) - 2*(1-y) - 2*(1-y)**2/(1+y*y)
    return (-2*I(lambda x: x*iv.sin(a*x)/iv.cos(a*x), n)
            + (2*ivo.ln(1+y)+iv.pi/2*yp*V-U)/a
            + (iv.pi-2*a)*t/(a*a) + tp*B)


def Qprime_over_phase(s, a, n):
    # Exact regularization of the derivative of the centered representation.
    y = s * iv.sin(a)
    yp = s * iv.cos(a)
    r = s * sinc(a)
    tp = yp/(1-y*y)
    clausen = -2*I(lambda x: x*x*sinc(a*x)/iv.cos(a*x), n)
    linear = (iv.pi*s-s*s)*I(lambda x: x*x*sinc(a*x), n)
    rem = iv.mpf(0)
    mom = iv.mpf(1)
    for k in range(1, 13):
        mom = mom*2*k/(2*k+1)
        rem += (iv.pi-s**(2*k+1)*mom)*r**(2*k)*a**(2*k-2)*(yp-r/(2*k+1))
    # Absolute tail of (d/d a)(A_s(y)/a)/a, k >= 13.
    rem += iv.mpf([-1, 1])*iv.pi*r**26*a**24*(yp+r)/(1-y*y)
    inner = -I(lambda x: s*s*x*(iv.cos(a*x)*sinc(a)+sinc(a*x)*iv.cos(a))
               /(1-s*s*iv.sin(a*x)*iv.sin(a)), n)
    return clausen+linear-rem+inner-4/iv.pi*tp+r*yp*(2/(1+y*y)+4/(1-y*y))


def enclosure(box, mode, n):
    l,h,b,d = map(F, box)
    s,a = interval(l,h),interval(b,d)
    if mode == 'rising':
        return Qprime_over_phase(s,a,n)
    if mode == 'descending':
        return -Qprime(s,a,n)
    if mode in ('positive','positive_ibp','pivot1'):
        return Q(s,a,n,mode)
    raise ValueError(f'Unknown predicate: {mode}')


def generate(root, mode, n):
    """Generate one partition, for the rising strip or the fixed omega=1 line."""
    l0,h0,b0,d0 = root
    stack = [root]
    leaves=[]
    tests=0
    while stack:
        l,h,b,d = stack.pop()
        tests += 1
        v = enclosure((l,h,b,d),mode,n)
        if v.a > 0:
            leaves.append({'box':list(map(str,(l,h,b,d))), 'predicate':mode,
                           'panels':n, 'displayed_margin':float(v.a)})
            continue
        if max(h-l,d-b)<F(1,100000):
            raise RuntimeError(f'Unresolved box {(l,h,b,d)}')
        if b0==d0 or (h-l)/(h0-l0)>(d-b)/(d0-b0):
            m=(l+h)/2
            stack.extend([(m,h,b,d),(l,m,b,d)])
        else:
            m=(b+d)/2
            stack.extend([(l,h,m,d),(l,h,b,m)])
    return leaves,tests


def check_cover(domain, rows):
    """Exact rational sweep: no gaps or overlaps of interiors."""
    l,h,b,d=map(F,domain)
    boxes=[tuple(map(F,r['box'])) for r in rows]
    assert boxes
    for x,y,u,v in boxes:
        assert l<=x<y<=h and b<=u<=v<=d
        assert (u<v) if b<d else (u==v==b)
    xs=sorted({l,h,*[z for x,y,u,v in boxes for z in (x,y)]})
    for x,y in zip(xs,xs[1:]):
        spans=sorted((u,v) for p,q,u,v in boxes if p<=x and y<=q)
        if b==d:
            assert spans==[(b,d)]
        else:
            end=b
            for u,v in spans:
                assert u==end, (x,y,end,u)
                end=v
            assert end==d


def endpoint():
    # Arithmetic supporting the analytic uniform upper bound in the text.
    assert iv.pi.b < point(F(22,7)).a
    assert ivo.ln(7).a > point(F(19,10)).b
    assert ivo.ln(2).b < point(F(7,10)).a
    assert ivo.ln(42).b < 4
    bound = -F(133,55)+F(7,5)+F(784,1175)+F(16,63)
    assert bound == -F(78968,814275) < 0
    return bound


def coverage(data):
    expected = [
        (('69/100','1','0','3/4'), {'rising'}),
        (('69/100','1','3/4','3/4'), {'positive','positive_ibp'}),
        (('69/100','1','3/4','1'), {'positive','positive_ibp'}),
        (('69/100','1','1','5/4'), {'positive','positive_ibp','descending'}),
        (('69/100','1','5/4','3/2'), {'positive','positive_ibp','descending'}),
        (('69/100','1','1','1'), {'pivot1'}),
    ]
    assert len(data['regions']) == len(expected)
    for region,(domain,modes) in zip(data['regions'],expected):
        assert tuple(map(F,region['domain'])) == tuple(map(F,domain))
        assert all(r['predicate'] in modes for r in region['leaves'])
        assert all(isinstance(r['panels'],int) and r['panels'] > 0 for r in region['leaves'])
        check_cover(region['domain'],region['leaves'])
        print('COVERAGE PASS',region['name'],len(region['leaves']),flush=True)
    print('ENDPOINT ARITHMETIC PASS',endpoint(),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate',nargs='?',default=str(Path(__file__).with_name('supercritical-two-root-certificate.json')))
    parser.add_argument('--coverage-only',action='store_true')
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int)
    args=parser.parse_args()
    data=json.loads(Path(args.certificate).read_text(encoding='utf-8'))
    coverage(data)
    if args.coverage_only:
        return
    rows=[r for region in data['regions'] for r in region['leaves']]
    lo,hi=args.start,args.stop if args.stop is not None else len(rows)
    assert 0<=lo<=hi<=len(rows)
    start=time.monotonic()
    margin=float('inf')
    for row in rows[lo:hi]:
        v=enclosure(row['box'],row['predicate'],row['panels'])
        assert v.a>0, (row,v)
        margin=min(margin,float(v.a))
    print('REPLAY PASS',f'{lo}:{hi}/{len(rows)}',f'minimum displayed margin={margin:.12g}',f'seconds={time.monotonic()-start:.2f}',f'mpmath={mpmath.__version__}',flush=True)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    main()
