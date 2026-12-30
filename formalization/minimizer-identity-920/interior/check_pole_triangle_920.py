#!/usr/bin/env python3
"""Three-variable support certificate for the pole–triangle at s=23/25."""
from math import comb, factorial
import platform
import sys
import time
import traceback
import flint
from flint import arb, acb, arb_series, acb_series, ctx

ctx.prec = 144
N = 30
ctx.cap = N+4
pi = arb.pi()
s = arb(23)/25
beta = s.atanh()
alpha = 2*pi/3
center = arb(-352178477751431)/10**15
radius = arb(1)/10**15
width = arb(37)/200
angle_width = arb(361)/1000
penalty = arb(3)/40
zero = arb(0)


def track(u, analytic):
    z = s*u.sin()
    return ((1+z).log(analytic=analytic)-(1-z).log(analytic=analytic))/2


def integrate(fun, left, right):
    value = acb.integral(fun, left, right, rel_tol=1e-24, abs_tol=1e-25)/pi
    assert value.is_finite()
    return value


def moment(t):
    phase = (t.tanh()/s).asin()
    def field(u, analytic):
        T = track(u, analytic)
        return -T.cosh().log(analytic=analytic)-T/4
    left = integrate(track, -pi/2, phase).real
    hleft = integrate(field, -pi/2, phase).real
    hmean = integrate(field, -pi/2, pi/2).real
    slope = 2*phase/pi
    mean = t*slope-2*left
    covariance = 2*hleft-(1+slope)*hmean
    c_left = integrate(lambda u,a: (2*track(u,a)-beta-t).exp(), -pi/2, phase).real
    c_right = (t-beta).exp()*(1-slope)/2
    return slope,mean,hmean,covariance,c_left,c_right


def parallel_derivative(t):
    phase = (t.tanh()/s).asin()
    m1,m,_,cov,_,_ = moment(t)
    # J1 by the log-sine identity of kernel-diagonal.md §7.
    logsin = integrate(lambda u,a: (2*u.cos()).log(analytic=a),0,phase).real
    x = t.tanh()
    below = (1+m1)/2
    above = (1-m1)/2
    def extra(sign,lo,hi):
        def integrand(u,a):
            T = track(u,a)
            r = (2*sign*(T-t)).exp()
            return (1+r+r*r).log(analytic=a)-(1-sign*s*u.sin()).log(analytic=a)
        return integrate(integrand,lo,hi).real
    j3 = (m1*s.log()+4*logsin-below*(1+x).log()+above*(1-x).log()
          +extra(1,-pi/2,phase)-extra(-1,phase,pi/2))
    return 9*(t-m*m1)/8+3*cov/2+3*j3/4


def parallel_value():
    # Evaluate at the rational center, then allow the root displacement.
    phase = (center.tanh()/s).asin()
    first,second,azimuth = zero,zero,zero
    for sign,lo,hi in [(1,-pi/2,phase),(-1,phase,pi/2)]:
        def field(u,analytic):
            T = track(u,analytic)
            return -T.cosh().log(analytic=analytic)-T/4+3*sign*(center-T)/4

        def dilog(u,analytic):
            q = 6*sign*(center-track(u,analytic))
            if analytic or not u.imag.is_zero():
                if not q.real>0:
                    return acb('nan')
                return (-q).exp().polylog(2)
            # On a real subinterval, monotonicity includes q=0.
            low = max(zero,q.real.lower())
            high = max(zero,q.real.upper())
            upper_value = (-low).exp().polylog(2) if low>0 else pi**2/6
            lower_value = (-high).exp().polylog(2) if high>0 else pi**2/6
            return acb(lower_value.union(upper_value))

        first += integrate(field,lo,hi).real
        second += integrate(lambda u,a: field(u,a)**2,lo,hi).real
        azimuth += integrate(dilog,lo,hi).real
    result = second-first**2+azimuth/8+arb(0,10*radius)
    assert result>arb('0.02709429156') and result<arb('0.02709429158')
    return result


def analytic_data():
    lo,hi = center-radius,center+radius
    dl,dh = parallel_derivative(lo),parallel_derivative(hi)
    print('parallel derivative at bracket endpoints',dl,dh,flush=True)
    assert dl < 0 < dh
    root = lo.union(hi)
    assert arb("1.9144") < alpha < arb("2.2580") and arb("4.0252") < 2*alpha < arb("4.3688")
    assert (root.tanh()/s).asin() > arb("-0.5584") and (root.tanh()/s).asin() < arb("-0.1948")
    mercator_lower = (s/(1+(1-s*s).sqrt()))**4/2
    assert mercator_lower>arb("0.0270943")
    print("Mercator first term",mercator_lower)
    tmin = (s*arb('-0.5584').sin()).atanh()
    tmax = (s*arb('-0.1948').sin()).atanh()
    assert tmin>hi-width and tmax<lo+width
    angles = [arb('1.9144').union(arb('2.2580')), arb('4.0252').union(arb('4.3688'))]
    assert all(abs(a-alpha)<angle_width for a in [angles[0],angles[1]-angles[0],2*pi-angles[1]])
    rho = (tmax-beta).exp()
    g1 = (2/(1-s*s).sqrt()-1)*(-2*beta).exp()
    residual = g1-3*rho**2/(2*(1-rho))
    print('cap rho, g1, lower quadratic coefficient',rho,g1,residual,flush=True)
    assert residual>arb(1183)/10000>arb(1)/9
    print('north-pole parallel t',root,'latitude in degrees',root.tanh().asin()*180/pi)
    print('minimum variance',parallel_value(),flush=True)
    return root


def single_series(root):
    # Jets at an unknown stationary ordinate within the bracket.
    m1,m,hmean,_,left,right = moment(center)
    eps = arb(0,radius)
    t = arb_series([root,1])
    ex = t.exp()
    cosh = (ex+1/ex)/2
    sinh = (ex-1/ex)/2
    y = sinh/cosh
    den = s*s-(1-s*s)*sinh**2
    p = 1/(pi*cosh*den.sqrt())
    mean_prime = m1+eps+2*p.integral()
    mean = m+eps+mean_prime.integral()
    h = -cosh.log()-t/4
    jprime = 2*p*(4*den/s).log()-1+y*mean_prime
    diag = (1-mean_prime**2-2*mean*p)/8 + p*(h-hmean) + jprime/4
    # c'' = c - 2 p exp(t-beta).
    forcing = 2*p*(t-beta).exp()
    cap = [left+right+eps,right-left+2*eps]
    for n in range(N-1):
        cap.append((cap[n]-forcing[n])/((n+1)*(n+2)))
    c = arb_series(cap)
    single = diag.integral().integral()-9*c*c/8
    return p,mean,c,single


def outer_coefficients():
    # f(q)=Li_2(exp(-q+i alpha)). Compute its Taylor coefficients
    # integrated over the two fixed outer pieces at the reference ordinate.
    phase = (center.tanh()/s).asin()
    eta = acb(0,alpha).exp()
    left,right = {},{}
    poly = [0,1]
    for n in range(2,N+1):
        for sign,lower,upper,table in [(1,-pi/2,phase,left),(-1,phase,pi/2,right)]:
            def integrand(u,a):
                X = s*u.sin()
                z = eta*((1+X)/(1-X)*(-2*center).exp())**sign
                v = z/(1-z)
                result = acb(0)
                for b in reversed(poly):
                    result = result*v+b
                return result/factorial(n)
            val = integrate(integrand,lower,upper)
            assert val.rad()<arb('1e-16')
            # Cauchy bound on f' for radius 19/10 around real q>=0.
            err = radius*30/(arb(19)/10)**(n-1)
            table[n] = val + acb(arb(0,err),arb(0,err))
        new = [0]*(len(poly)+1)
        for j,b in enumerate(poly):
            new[j] -= j*b
            new[j+1] -= j*b
        poly = new
    return left,right


def pair_polynomial(root):
    # Coordinates x,y are ordinate offsets, a is the angular gap offset.
    # Omit degrees zero and one throughout the final polynomial.
    density,mean,cap,single = single_series(root)
    left,right = outer_coefficients()
    coeff = {}
    def add(i,j,k,value):
        if 2 <= i+j+k <= N:
            idx = (i,j,k)
            coeff[idx] = coeff.get(idx,zero)+value

    for n in range(2,N+1):
        add(n,0,0,single[n]/2)
        add(0,n,0,single[n]/2)
    add(2,0,0,-penalty/4)
    add(0,2,0,-penalty/4)
    add(1,1,0,-penalty+arb(1)/8)
    # Signed middle integral of (d-x)(d-y) and the product of the means.
    for m in range(N-2):
        for i,j,sign in [(1,0,1),(0,1,-1)]:
            factor = sign*density[m]/4
            add(i*(m+3),j*(m+3),0,factor/(m+3))
            add(i*(m+2)+1,j*(m+2),0,-factor/(m+2))
            add(i*(m+2),j*(m+2)+1,0,-factor/(m+2))
            add(i*(m+1)+1,j*(m+1)+1,0,factor/(m+1))
    cos = arb_series([alpha,1]).cos()
    for i in range(N+1):
        for j in range(N+1-i):
            add(i,j,0,-mean[i]*mean[j]/8)
            factor = -9*cap[i]*cap[j]/4
            for k in range(N+1-i-j):
                add(i,j,k,factor*cos[k])

    # Fixed outer intervals, with arguments shifted by +/-(x+y)-ia.
    minus_i = [acb(0,-1)**k for k in range(N+1)]
    for n in range(2,N+1):
        for k in range(n+1):
            b = ((left[n]+(-1)**(n-k)*right[n])*minus_i[k]).real*comb(n,k)/4
            for i in range(n-k+1):
                add(i,n-k-i,k,comb(n-k,i)*b)

    # Moving endpoints, integrated by parts. moments[m,j] is the
    # integral of v^m (1-2v)^j for 0 <= v <= 1.
    fp = (1-acb_series([acb(0,alpha),-1]).exp()).log()
    for m in range(1,N):
        moment = [sum(arb(comb(j,h)*(-2)**h)/(m+h+1) for h in range(j+1))
                  for j in range(N-m)]
        for n in range(N-m):
            for j in range(n+1):
                scale = density[m-1]*moment[j]*comb(n,j)/(2*m)
                for k in range(n-j+1):
                    b = scale*comb(n-j,k)*(fp[n]*minus_i[k]).real
                    add(m+1+j,n-j-k,k,b)
                    add(n-j-k,m+1+j,k,(-1)**(n-k)*b)
    return {idx:b*width**(idx[0]+idx[1])*angle_width**idx[2] for idx,b in coeff.items()}


# Restrict to the six faces in normalized coordinates. Along a ray
# the terms of degree n acquire the power n-2 after removing r^2.
D = 6


def bernstein(coeff,axis,sign):
    from itertools import product
    indices = list(product(range(D+1),repeat=3))
    table = dict.fromkeys(indices,zero)
    for powers,value in coeff.items():
        n = sum(powers)
        if n>D:
            continue
        i,j = [powers[k] for k in range(3) if k!=axis]
        key = (n-2,i,j)
        table[key] += value*sign**powers[axis]
    for dim in range(3):
        # Power monomials on [0,1] (radius) or [-1,1] (face),
        # expanded in the degree D Bernstein basis.
        matrix = []
        for i in range(D+1):
            row = []
            for j in range(D+1):
                if dim==0:
                    b = arb(comb(i,j))/comb(D,j)
                else:
                    b = sum(arb(comb(j,l)*2**l*(-1)**(j-l)*comb(i,l))/comb(D,l)
                            for l in range(j+1))
                row.append(b)
            matrix.append(row)
        table = {key:sum(matrix[key[dim]][k]*table[key[:dim]+(k,)+key[dim+1:]]
                         for k in range(D+1)) for key in indices}
    return table


def split(table,axis):
    left,right = {},{}
    for key in table:
        if key[axis]!=0:
            continue
        def at(i):
            return key[:axis]+(i,)+key[axis+1:]
        line = [table[at(i)] for i in range(D+1)]
        for level in range(D+1):
            left[at(level)] = line[0]
            right[at(D-level)] = line[-1]
            line = [(a+b)/2 for a,b in zip(line,line[1:])]
    return left,right


def run():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    start = time.monotonic()
    print('Python',platform.python_version(),'python-flint',flint.__version__,
          'FLINT',flint.__FLINT_VERSION__,'bits',ctx.prec,platform.platform())
    root = analytic_data()
    coeff = pair_polynomial(root)
    tail = sum(abs(v) for p,v in coeff.items() if sum(p)>D)
    cauchy = 1000/((arb(9)/4)**N*(arb(9)/4-1))
    print('degrees 7 to 30:',tail,'Cauchy tail:',cauchy)
    assert tail < arb(213)/10**8 and cauchy < arb(218)/10**10
    count = 0
    worst = 1
    for axis in range(3):
        for sign in (-1,1):
            stack = [(bernstein(coeff,axis,sign),0)]
            leaves = 0
            margin = 1
            while stack:
                table,depth = stack.pop()
                lower = min(v.lower() for v in table.values())-tail-cauchy
                if lower > arb(1)/100000:
                    leaves += 1
                    margin = min(margin,lower.lower())
                else:
                    if depth>=24:
                        raise ArithmeticError('unresolved Bernstein box')
                    stack.extend((part,depth+1) for part in split(table,depth%3))
            print('axis',axis,'sign',sign,'leaves',leaves,'margin',margin,flush=True)
            count += leaves
            worst = min(worst,margin)
    assert worst > arb(86)/10**6
    print('total leaves',count,'unresolved=0 least normalized margin',worst)
    print(f'runtime_seconds={time.monotonic()-start:.3f}')


if __name__=='__main__':
    try:
        run()
    except Exception:
        traceback.print_exc()
        print('FAIL')
        sys.exit(1)
    print('PASS')
