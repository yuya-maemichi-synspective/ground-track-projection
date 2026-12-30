#!/usr/bin/env python3
"""Single-crossing certificate for the variance along the two-ring family.
Requires mpmath. Run with argument endpoint, right, left, left1, left2, left3a, left3b1, left3b2,
or all. Bounds are on the intersection with [1/3,s_plus].
Analytic prerequisites: phase slope identity, unimodality of Q(s,0),
critical root brackets, endpoint estimates. Not a kernel-checked proof.
"""
from mpmath import iv
import iv_outward as ivo
import time
L=iv.pi/2
n=32
xs=[iv.mpf([k,k+1])/n for k in range(n)]
def I(f): return sum((f(x) for x in xs),iv.mpf(0))/n
def atanh(z): return ivo.ln((1+z)/(1-z))/2
def evalD(s,a):
 y=s*iv.sin(a); yp=s*iv.cos(a); t=atanh(y); tp=yp/(1-y*y); h=L-a
 # W/a derivative via W' and W/p
 W=I(lambda x:ivo.ln(1-(s*iv.sin(a*x)*y)**2)/2)+h/a*I(lambda x:atanh(s*iv.sin(a+h*x)*y))
 def v1(x):
  R=s*iv.sin(a*x); return -R**2*y/(1-(R*y)**2)
 def v2(x):
  R=s*iv.sin(a+h*x); return R/(1-(R*y)**2)
 V=2/iv.pi*(a*I(v1)+h*I(v2))
 return -2*I(lambda x:x*iv.sin(a*x)/iv.cos(a*x))+(ivo.ln(1-y*y)+iv.pi/2*yp*V-W)/a-iv.pi*(tp-t/a)/a+tp*(2*y+4*y/(1+y*y)-4*a/iv.pi)
from functools import lru_cache
def evalDiff(s,a):
 y=s*iv.sin(a); z2=y*y; sinc=iv.sin(a)/a
 # W and ordinate atanh remainders combined; tail negative
 rem=iv.mpf(0); mom=iv.mpf(1)
 for n in range(1,13):
  mom=mom*(2*n)/(2*n+1)
  rem+=y**(2*n+1)/(2*n+1)*(iv.pi-s**(2*n+1)*mom)
 tail=iv.pi*y**27/(27*(1-y*y))
 rem+=iv.mpf([0,1])*tail
 def inner(x):
  R=s*iv.sin(a*x); z=R*y
  return ivo.ln(1-z*z)/2-atanh(z)
 return (2*I(lambda x:ivo.ln(iv.cos(a*x)))+(s*s-iv.pi*s)*(sinc-1)-rem/a+I(inner)
 -4*a*a/iv.pi*I(lambda x:x*s*iv.cos(a*x)/(1-(s*iv.sin(a*x))**2))
 +ivo.ln(1+z2)-2*ivo.ln(1-z2))


from fractions import Fraction as F
import argparse, json, mpmath
iv.dps=25
L=iv.pi/2
xs=[iv.mpf([k,k+1])/n for k in range(n)]
def point(q):
    q=F(q)
    return iv.mpf(q.numerator)/q.denominator
def interval(a,b):
    return iv.mpf([point(a).a,point(b).b])
@lru_cache(None)
def Q0(s):
    s=point(s); mom=[iv.mpf(1),2/iv.pi]
    for k in range(2,42): mom.append(mom[k-2]*(k-1)/k)
    m=sum(((-1)**(k+1)*s**k*mom[k]/k for k in range(1,41)),iv.mpf(0))
    m+=iv.mpf([0,1])*s**41*mom[41]/41
    return ivo.ln(16*s)-2*m-iv.pi*s+s*s

def run(root,mode):
    s0,s1,a0,a1=root
    start=time.monotonic(); stack=[root]; leaves=[]; tests=0; margin=float('inf')
    while stack:
        lo,hi,b,c=stack.pop(); s=interval(lo,hi); a=interval(b,c); tests+=1
        try:
            if mode=='right': enclosure=-evalD(s,a)
            else:
                # Q0 is unimodal; on the target domain it is also nonnegative.
                q0=max(iv.mpf(0),min(Q0(lo).a,Q0(hi).a))
                enclosure=q0+evalDiff(s,a)
            ok=bool(enclosure.a>0)
        except (ValueError,ZeroDivisionError): ok=False
        if ok:
            margin=min(margin,float(enclosure.a)) # for reporting only
            leaves.append({'box':[str(q) for q in (lo,hi,b,c)],'lower':str(enclosure.a)})
            continue
        if max(hi-lo,c-b)<F(1,100000): raise RuntimeError(f'Unresolved box: {lo,hi,b,c}')
        if (hi-lo)/(s1-s0)>(c-b)/(a1-a0):
            m=(lo+hi)/2; stack.extend([(m,hi,b,c),(lo,m,b,c)])
        else:
            m=(b+c)/2; stack.extend([(lo,hi,m,c),(lo,hi,b,m)])
    print(f'{mode}: tests={tests}, leaves={len(leaves)}, margin={margin:.12g}, seconds={time.monotonic()-start:.2f}',flush=True)
    return {'mode':mode,'domain':[str(q) for q in root],'tests':tests,'leaves':len(leaves),'minimum_displayed_margin':margin,'certified_boxes':leaves}

def coefficient(l,h,r):
    return (-1/(3*(1-r*r/2)**2)-h*h/6-h*h/(2*(1-h**4*r*r))
            -h**4*r*r/(6*(1-h**4*r**4))+3*l*(F(1,6)-r*r/120)
            -F(22,7)*h**3/(3*(1-h*h*r*r))-2*h/3
            +3*l*l*(1-r*r/6)**2-h**4*r*r/2)

def endpoint():
    assert Q0(F(9,100)).b<0<Q0(F(1,10)).a
    assert Q0(F(69,100)).a>0>Q0(F(139,200)).b
    s=F(1,3); pi=F(22,7)
    B=pi*s/(3*(1-s*s))+s*(6*s-4/pi)+pi/6*(s**4/(1-s**4)+2*s**6/(1-s**4)**2)
    assert F(2,3)-B==F(5757,246400)
    r=F(1,4)
    for l,h,b in [(F(1,3),F(1,2),F(22,100)),(F(1,2),F(3,5),F(108,1000)),
                  (F(3,5),F(13,20),F(51,1000)),(F(13,20),F(7,10),F(0))]:
        C=coefficient(l,h,r)
        if b:
            assert min(Q0(l).a,Q0(h).a)>point(b).b
            assert b+min(C,F(0))*r*r>0
        else: assert C>0
        print(f'origin [{l},{h}]: C >= {float(C):.12g}; Q0 >= {float(b):.6g}',flush=True)
    s=F(7,10)
    W=F(22,21)*s*s/10/(1-s**4)+s**4/(3*(1-s**4))
    H=F(7,51)*(F(21,5)-F(21,11))
    E=-F(21,11)+F(88,63)+W+H
    assert E == -F(73004,2925615)<0
    print('turning strip upper bound:',E,flush=True)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('region',choices=['endpoint','right','left','left1','left2','left3a','left3b1','left3b2','all'],default='all',nargs='?')
    parser.add_argument('--json',help='Optional output for the rectangle partition')
    args=parser.parse_args()
    print('mpmath',mpmath.__version__,'interval dps',iv.dps,'panels',n,flush=True)
    regions={'right':(F(1,3),F(139,200),F(9,8),F(3,2)),
             'left':(F(1,3),F(139,200),F(1,4),F(9,8)),
             'left1':(F(1,3),F(1,2),F(1,4),F(9,8)),
             'left2':(F(1,2),F(3,5),F(1,4),F(9,8)),
             'left3a':(F(3,5),F(13,20),F(1,4),F(9,8)),
             'left3b1':(F(13,20),F(27,40),F(1,4),F(9,8)),
             'left3b2':(F(27,40),F(139,200),F(1,4),F(9,8))}
    results=[]
    if args.region in ('all','endpoint'): endpoint()
    for name,root in regions.items():
        if args.region == name or (args.region == 'all' and name in ('right','left')): results.append(run(root,'right' if name=='right' else name))
    if args.json:
        with open(args.json,'w',encoding='utf-8') as f: json.dump({'mpmath':mpmath.__version__,'dps':iv.dps,'panels':n,'regions':results},f,indent=2)
    print('PASS',args.region,flush=True)
