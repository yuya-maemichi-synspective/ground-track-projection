#!/usr/bin/env python3
"""Independent three-band projection enclosure. Python-flint tables, integer cover."""
import argparse
from fractions import Fraction
from pathlib import Path
import platform
import subprocess
import tempfile
import time
import flint
from flint import arb, ctx

ctx.prec = 128
M, A, N = 1024, 216, 40
Q = 1 << 40
B = 1 << 30
pi = arb.pi()
du = pi/M
da = 2*pi/A
ph = [du*(i-M//2) for i in range(M+1)]
ilo, ihi = 331, 448
jlo, jhi = 66, 77


def ball(x):
    return arb(x.numerator)/x.denominator


def ceil(x):
    return int(x.upper().ceil().unique_fmpz())


def quant(x, unit=Q):
    z = x*unit
    i = int(z.mid().floor().unique_fmpz())
    assert abs(z-i) < 2
    return i


def geometry():
    assert ph[ilo] > arb('-0.5584') and ph[ihi] < arb('-0.1948')
    assert da*jlo > arb('1.9144') and da*jhi < arb('2.2580')
    assert da*(A-jhi) > arb('4.0252') and da*(A-jlo) < arb('4.3688')
    print('inner phase interval', ph[ilo],ph[ihi])
    print('inner angular limits', *(da*k for k in (jlo,jhi,A-jhi,A-jlo)))
    # Interface with the interior theorem at the exact anchor, for the whole H.
    root = arb('-0.352178477751431') + arb(0, '1e-15')
    theta = arb('1.9144').union(arb('2.2580'))
    psi = arb('4.0252').union(arb('4.3688'))
    # Avoid evaluating at a wide ball when monotonicity suffices.
    dt = max(abs((arb(23)/25*arb(u).sin()).atanh()-root).upper()
             for u in ('-0.5584','-0.1948'))
    gap = max(abs(x-2*pi/3).upper() for x in (theta,psi-theta,2*pi-psi))
    assert dt < arb('0.185') and gap < arb('0.361')
    print('full H upper bounds at 23/25: ordinate',dt,'gap',gap)


def moments(s):
    # Six-point Gauss on each phase panel, normalized by pi.
    # Left and right exponential integrals are anchored at opposite panel ends.
    rad = arb('0.06')
    assert s*s*(2*rad).cosh() < arb(8)/9
    assert (80*rad*arb(3)/2).exp() < 1600
    ratio = du/(2*rad)
    err = 3200*ratio**12/(1-ratio)
    assert err < arb('3e-16')
    error = arb(0,err/M)
    nodes = [arb.legendre_p_root(6,k,weight=True) for k in range(6)]
    t = [(s*u.sin()).atanh() for u in ph]
    # Prefix moments of T, T^2, h, hT, h^2.
    prefix = [[arb(0)]*5]
    left, right = [[arb(0)]*N], [None]*M+[[arb(0)]*N]
    segments = []
    for i in range(M):
        l, r = [error]*N, [error]*N
        vals = [error]*5
        for z,w in nodes:
            T = (s*(ph[i]+du*(1+z)/2).sin()).atanh()
            h = -T/4-T.cosh().log()
            w = w/(2*M)
            for k,f in enumerate((T,T*T,h,T*h,h*h)):
                vals[k] += w*f
            el, er = (2*(T-t[i+1])).exp(), (2*(t[i]-T)).exp()
            a,b = w,w
            for k in range(N):
                a *= el
                b *= er
                l[k] += a
                r[k] += b
        prefix.append([a+b for a,b in zip(prefix[-1],vals)])
        factor = (2*(t[i]-t[i+1])).exp()
        powers = [factor]
        for k in range(1,N):
            powers.append(powers[-1]*factor)
        left.append([a+b*c for a,b,c in zip(l,powers,left[-1])])
        segments.append((r,powers))
    for i in reversed(range(M)):
        r,powers = segments[i]
        right[i] = [a+b*c for a,b,c in zip(r,powers,right[i+1])]
    return t,prefix,left,right


def make_table(s, path, reserve):
    t,pre,L,R = moments(s)
    beta = s.atanh()
    assert beta < arb('1.66')
    W = 2*beta+beta.cosh().log()
    assert W < arb('4.5')
    T,T2,H,HT,H2 = pre[-1]
    assert T.contains(0)
    varh = H2-H*H
    g = L[M]
    rows, costs = [], []
    for i in range(M+1):
        p = arb(i)/M
        f,f2,h,ht,_ = pre[i]
        m = (2*p-1)*t[i]-2*f
        hq = (2*h-H)*t[i]+HT-2*ht
        single = varh/3+(T2+t[i]**2-m*m)/16+(hq-H*m)/2
        z = (t[i]-beta).exp()
        assert z > arb('0.036') and z < arb('1.001')
        data = []
        if i<M:
            u = ph[i].union(ph[i+1])
            x = s*u.sin()
            v = abs(s*u.cos()/(1-x*x)).upper()
            b = abs(x*(2*s*s-1-x*x)/(1-x*x)**2).upper()
            cost = v*v/8+W*b/4+W*v/pi
            ratio = (t[i+1]-t[i]).exp()
            scale = arb(1)
        power = arb(1)
        for k in range(N):
            n = k+1
            power *= z
            c = power*(L[i][k]+1-p)
            d = c/g[k]
            assert d < 2
            single += (L[i][k]+R[i][k]-c*d)/(8*n*n)
            data.extend(map(quant,(L[i][k],R[i][k],c,d)))
            if i<M:
                scale *= ratio
                assert d*scale < 2
                # Integral of r^n bounded by that of r^(2 floor(n/2)).
                J = arb(1) if n==1 else (L[i][n//2-1]+R[i][n//2-1])*scale
                delta = max(arb(1), (2*power*scale).upper())
                cost += v*v*J + 3*b*J/(2*n) + 3*v*delta/(2*pi*n)
        rows.append([quant(a) for a in (z,t[i],f,f2,m,single)]+data)
        if i<M:
            costs.append(ceil(cost*du**2*B/8))
    print('phase unit charges (2^-30) min/max',min(costs),max(costs),
          'in core',min(costs[ilo:ihi]),max(costs[ilo:ihi]),flush=True)
    with open(path,'w') as out:
        print(M,A,N,ilo,ihi,jlo,jhi,quant(T2),ceil(da**2*Q/32),reserve,file=out)
        print(*costs,file=out)
        for row in rows:
            print(*row,file=out)
        for n in range(1,N+1):
            print(*(quant((da*j*n).cos(),B) for j in range(A//2+1)),file=out)


def main():
    if not __debug__:
        raise SystemExit('Assertions required')
    parser = argparse.ArgumentParser()
    parser.add_argument('--lo',type=Fraction,default=Fraction(23,25))
    parser.add_argument('--hi',type=Fraction)
    args = parser.parse_args()
    lo,hi = args.lo,args.hi if args.hi is not None else args.lo
    assert Fraction(91,100)<=lo<=hi<=Fraction(93,100)
    reserve = ceil(150000*ball(hi-lo)**2*B/8)
    assert reserve < B
    print('Python',platform.python_version(),'python-flint',flint.__version__,
          'FLINT',flint.__FLINT_VERSION__,'bits',ctx.prec)
    print('s range',lo,hi,'s charge (2^-30)',reserve)
    geometry()
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder)/'cover'
        source = Path(__file__).resolve().with_name('cover.cpp')
        subprocess.run(['g++','-std=c++17','-O3','-Wall','-Wextra',str(source),'-o',str(exe)],check=True)
        for s in sorted({lo,hi}):
            print('anchor',s,flush=True)
            table = Path(folder)/'input'
            make_table(ball(s), table, reserve)
            with open(table) as f:
                subprocess.run([exe],stdin=f,check=True)


if __name__=='__main__':
    start = time.monotonic()
    main()
    print(f'runtime_seconds={time.monotonic()-start:.3f}')
    print('PASS')
