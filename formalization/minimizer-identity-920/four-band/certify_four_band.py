#!/usr/bin/env python3
"""Four points in the closed band. Enclosed tables and a norm transfer in s."""
from pathlib import Path
import subprocess
import tempfile
import platform
import time
import flint
from flint import arb, ctx

ctx.prec = 128
M, A, D = 256, 48, 1 << 30
pi = arb.pi()
s = arb(23)/25
du, da = pi/M, 2*pi/A
phase = [du*(i-M//2) for i in range(M+1)]
t = [(s*u.sin()).atanh() for u in phase]
orders = (1, 2, 3, 4, 6, 8)


def lower(x):
    return int((D*x).lower().floor().unique_fmpz())


def upper(x):
    return int((D*x).upper().ceil().unique_fmpz())


def panels():
    """Prefix integrals and one-sided exponential averages with Cauchy errors."""
    rad = arb(3)/50
    assert s*s*(2*rad).cosh() < arb(8)/9
    ratio = du/(2*rad)
    err = 32*ratio**16/(1-ratio)
    assert err < arb('5.11e-15')
    print('cell average error <=',err)
    zero = arb(0,err/M)
    rule = [arb.legendre_p_root(8,j,weight=True) for j in range(8)]
    pre = [(arb(0),)*5]
    L, R = [{n:arb(0) for n in orders}], [None]*M+[{n:arb(0) for n in orders}]
    backward = []
    for i in range(M):
        inc = [zero]*5
        left = {n:zero for n in orders}
        right = left.copy()
        for x,w in rule:
            u = phase[i]+du*(1+x)/2
            T = (s*u.sin()).atanh()
            h = -T.cosh().log()
            weight = w/(2*M)
            for j,p in enumerate((T,T*T,h,h*T,h*h)):
                inc[j] += weight*p
            for n in orders:
                left[n] += weight*(n*(T-t[i+1])).exp()
                right[n] += weight*(n*(t[i]-T)).exp()
        pre.append(tuple(x+y for x,y in zip(pre[-1],inc)))
        decay = {n:(n*(t[i]-t[i+1])).exp() for n in orders}
        L.append({n:left[n]+decay[n]*L[i][n] for n in orders})
        backward.append((right,decay))
    for i in reversed(range(M)):
        right,decay = backward[i]
        R[i] = {n:right[n]+decay[n]*R[i+1][n] for n in orders}
    return pre,L,R


def curvature(L,R):
    W = 2*s.atanh()
    charges = []
    for i in range(M):
        u = phase[i].union(phase[i+1])
        x = s*u.sin()
        v = abs(s*u.cos()/(1-x*x)).upper()
        b = abs(x*(2*s*s-1-x*x)/(1-x*x)**2).upper()
        C = v*v/8 + W*b/4 + W*v/pi
        def J(k):
            return (L[i][k]+R[i][k])*(k*(t[i+1]-t[i])).exp()
        for n in range(1,5):
            C += v*v*(J(2*n)+4*J(n))/4 + b*J(n)/n + v/(pi*n)
        charges.append(upper(C*du**2/8))
    print('phase charges, min/max in 2^-30 units',min(charges),max(charges))
    return charges


def write_table(path):
    pre,L,R = panels()
    costs = curvature(L,R)
    meanT,T2,H,HT,H2 = pre[-1]
    assert meanT.contains(0) and HT.contains(0)
    means, singles = [], []
    for i,(f,_,h,ht,_) in enumerate(pre):
        q = t[i]*(arb(2*i)/M-1)-2*f
        means.append(q)
        hq = t[i]*(2*h-H)-2*ht
        one = (H2-H**2)/4+(T2+t[i]**2-q*q)/16+(hq-H*q)/2
        one += sum((L[i][2*n]+R[i][2*n])/(8*n*n) for n in range(1,5))
        singles.append(lower(one))
    # At a longitude node each pair already includes its interpolation loss.
    factors = [[(n*a*da).cos()/(4*n*n)-da**2/32 for n in range(1,5)]
               for a in range(A//2+1)]
    with open(path,'w') as out:
        print(M,A,D,file=out)
        print(*costs,file=out)
        print(*singles,file=out)
        for i in range(M+1):
            f,f2 = pre[i][:2]
            for j in range(i,M+1):
                p = arb(j-i)/M
                y,y2 = pre[j][:2]
                cross = y2-f2-(t[i]+t[j])*(y-f)+t[i]*t[j]*p
                z = (T2+t[i]*t[j]-2*cross-means[i]*means[j])/8
                g = [(n*(t[i]-t[j])).exp()*(L[i][2*n]+p+R[j][2*n])
                     for n in range(1,5)]
                a,b,c,d = g
                table = [lower(z+a*u+b*v+c*w+d*x) for u,v,w,x in factors]
                print(*table,file=out)


def transfer(value):
    target = arb(270943)/10**7+arb(1)/4096
    assert 1/(1-(arb(93)/100)**2) < 8
    assert 24**2 + 4*64**2//8 < 52**2
    anchor = arb(value)/D
    change = arb(52)/20000
    assert anchor.sqrt()>change
    uniform = lower((anchor.sqrt()-change)**2)
    print('ceil target',upper(target),'scale',D)
    for label,k in [('23/25',value),('[18399/20000,18401/20000]',uniform)]:
        print(label,'lower numerator',k,'surplus numerator',k-upper(target))
        assert k > upper(target)


def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    print('Python',platform.python_version(),'python-flint',flint.__version__,
          'FLINT',flint.__FLINT_VERSION__,'bits',ctx.prec)
    with tempfile.TemporaryDirectory() as folder:
        source = Path(__file__).resolve().with_name('four_band.cpp')
        exe = Path(folder)/'cover'
        table = Path(folder)/'table'
        subprocess.run(['g++','-std=c++17','-O3','-Wall','-Wextra',str(source),'-o',str(exe)],check=True)
        write_table(table)
        with table.open() as src:
            result = subprocess.check_output([exe],stdin=src,text=True)
        print(result,end='')
        tag,num = result.splitlines()[-1].split()
        assert tag=='LOWER'
        transfer(int(num))


if __name__=='__main__':
    start=time.monotonic()
    main()
    print(f'runtime_seconds={time.monotonic()-start:.3f}')
    print('PASS')
