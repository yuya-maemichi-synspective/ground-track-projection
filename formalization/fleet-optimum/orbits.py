"""Validated occupancy variance and its first two variations on the symmetric family."""
from functools import lru_cache
from itertools import combinations
from flint import arb as R, acb as C, arb_mat as Mat, ctx

ctx.prec = 104
PI = R.pi()
I = C(0,1)
pairs = tuple(combinations(range(4), 2))
N = 28


class Divide(Exception):
    """The current complex panel has not certified an analytic branch."""


def positive(z):
    if not z.real > 0:
        raise Divide
    return z


@lru_cache(None)
def rule():
    return [R.legendre_p_root(N,k,weight=True) for k in range(N)]


def quadrature(fun, left, right, depth=0):
    """Vector Gauss integral; a complex square contains the radius-2 disk."""
    mid, half = (left+right)/2, (right-left)/2
    rad = 2 * half.abs_upper()
    try:
        sup = fun(C(mid + R(0,rad), R(0,rad)), True)
        if any(not z.is_finite() or not abs(z) < 10000 for z in sup):
            raise Divide
    except Divide:
        if depth >= 52:
            raise ArithmeticError(("unresolved analytic panel", left, right))
        a = quadrature(fun,left,mid,depth+1)
        b = quadrature(fun,mid,right,depth+1)
        return [x+y for x,y in zip(a,b)]
    total = [R(0) for z in sup]
    for z,w in rule():
        values = fun(C(mid+half*z), False)
        total = [a+w*b.real for a,b in zip(total,values)]
    return [half*(a+R(0,8*abs(b).abs_upper()*R(2)**(-2*N)))
            for a,b in zip(total,sup)]


def mirror_log(u, a, x, X, s, e, da):
    """Regular part of log(1-exp(-2d)) and its t derivative at fixed phase."""
    v = (u-a)/2
    c = positive(((u+a)/2).cos())
    # The integral of cos(v*y) over 0<=y<=1 encloses sinc on wide boxes.
    sinc = v.sinc()
    if not sinc.real > 0:
        sinc = (v*R(0.5,0.5)).cos()
    positive(sinc)
    B = (2*s).log()+c.log()+sinc.log()-(1+e*x).log()-positive(1-e*X).log()
    dsinc = -v/3 * (-v*v/4).hypgeom_0f1(R("2.5"))
    Bt = -da/2*(((u+a)/2).sin()/c + dsinc/sinc)-e*(1-e*x)
    return B,Bt


def dilog(z, bound):
    p = positive(1-z)
    if bound:
        # Li2(z) = z int_0^1 int_0^1 (1-xyz)^(-1) dx dy.
        return C(abs(z).abs_upper()/min(R(1),p.real.lower()))
    return z.polylog(2)


def diagonal_value(s,t,a):
    """Scalar diagonal integral with a short, bounded endpoint remainder."""
    def segment(left,right,e,at_left):
        length = right-left
        def integrand(v,bound):
            u = left+length*v if at_left else right-length*v
            X = s*u.sin()
            positive(1+X)
            positive(1-X)
            if a is not None:
                # Stable sine difference, including on complex test disks.
                delta = length*v if at_left else -length*v
                y = 2*s*((u+a)/2).cos()*(delta/2).sin()/(1-X*t.tanh())
                positive(1+y)
                positive(1-y)
                d = -e*y.atanh()
            else:
                d = e*(t-X.atanh())
            z = (-2*d).exp()
            if bound:
                if not d.real > 0:
                    raise Divide
                return [C(PI**2/6)]
            return [z.polylog(2)]
        if a is None:
            return length*quadrature(integrand,R(0),R(1))[0]
        # At real v in [0,cut] Li2 is between 0 and pi^2/6.
        cut = R(2)**-42
        ans = cut*R(0).union(PI**2/6)
        start = cut
        while start < 1:
            stop = min(2*start,R(1))
            ans += quadrature(integrand,start,stop)[0]
            start = stop
        return length*ans
    if a is None:
        return segment(-PI/2,PI/2,1 if t>0 else -1,True)/PI
    return (segment(-PI/2,a,1,False)+segment(a,PI/2,-1,True))/PI


def orbit(s,c,h,interior):
    """Order (0,0,c,-c; h,-h,pi,pi), in Mercator ordinates and radians."""
    t = [R(0),R(0),c,-c]
    lon = [h,-h,PI,PI]
    x = [z.tanh() for z in t]
    assert (x[2]<s if interior else x[2]>s)
    a = [(v/s).asin() if j<2 or interior else None for j,v in enumerate(x)]
    da = [(1-v*v)/(s*A.cos()) if A is not None else R(0) for v,A in zip(x,a)]
    m = [2*A/PI if A is not None else R(1 if j==2 else -1) for j,A in enumerate(a)]
    phases = [(C(0,lon[j]-lon[k]).exp(),C(0,lon[k]-lon[j]).exp()) for j,k in pairs]
    cuts = [-PI/2,a[3],R(0),a[2],PI/2] if interior else [-PI/2,R(0),PI/2]
    g = [R(0) for j in range(8)]
    H = [[R(0) for k in range(8)] for j in range(8)]
    mu = R(0)
    second = R(0)
    az = R(0)
    for lo,hi in zip(cuts[:-1],cuts[1:]):
        probe = (s*((lo+hi)/2).sin()).atanh()
        eps = [1 if v>probe else -1 for v in t]
        def moments(u,bound):
            X = s*u.sin()
            positive(1+X)
            positive(1-X)
            T = X.atanh()
            d = [e*(tj-T) for e,tj in zip(eps,t)]
            f = sum(d)/4+(positive(1-X).log()+positive(1+X).log())/2
            r = [(-v).exp() for v in d]
            data = [f,f*f]
            for j in range(4):
                if a[j] is not None:
                    B,Bt = mirror_log(u,a[j],x[j],X,s,eps[j],da[j])
                else:
                    rr = r[j]*r[j]
                    p = positive(1-rr)
                    B,Bt = p.log(),2*eps[j]*rr/p
                data.extend([eps[j]*B/4,eps[j]*Bt/4])
            azimuthal = C(0)
            for ((j,k),(p,q)) in zip(pairs,phases):
                zp,zm = r[j]*r[k]*p,r[j]*r[k]*q
                lp,lm = positive(1-zp).log(),positive(1-zm).log()
                wp,wm = zp/(1-zp),zm/(1-zm)
                data.extend([(lp+lm)/8,(lp-lm)/(8*I),(wp+wm)/8,(wp-wm)/(8*I)])
                if bound:
                    azimuthal += (dilog(zp,True)+dilog(zm,True))/8
                else:
                    azimuthal += dilog(zp,False).real/4
            return data+[azimuthal]
        vals = [v/PI for v in quadrature(moments,lo,hi)]
        fbar,f2 = vals[:2]
        mu += fbar
        second += f2
        az += vals[-1]
        for j,e in enumerate(eps):
            g[j] += (e-m[j])*fbar/2+vals[2+2*j]
            H[j][j] += vals[3+2*j]
            for k,b in enumerate(eps):
                H[j][k] += (e-m[j])*(b-m[k])*(hi-lo)/(8*PI)
        for idx,(j,k) in enumerate(pairs):
            L,P,W,Y = vals[10+4*idx:14+4*idx]
            for b,sgn in [(j,1),(k,-1)]:
                g[b] += eps[b]*L
                g[4+b] += sgn*P
                for z,sign in [(j,1),(k,-1)]:
                    H[b][z] += eps[b]*eps[z]*W
                    H[4+b][4+z] -= sgn*sign*W
                    H[b][4+z] += eps[b]*sign*Y
                    H[4+z][b] += eps[b]*sign*Y
    for j,A in enumerate(a):
        if A is None:
            continue
        l,r = PI/2+A,PI/2-A
        g[j] += (l*(l.log()-1)-r*(r.log()-1))/(4*PI)
        B = [(2*s*A.cos()/((1+e*x[j])*(1-e*x[j]))).log() for e in [1,-1]]
        H[j][j] += da[j]*(l.log()+r.log()+sum(B))/(4*PI)
        at = sum(abs(t[j]-z) for z in t)/4-t[j].cosh().log()
        H[j][j] += da[j]/PI*(at-mu)
        for k in range(4):
            if k!=j:
                z = C(-abs(t[j]-t[k]),lon[j]-lon[k]).exp()
                H[j][j] += da[j]/(2*PI)*(1-z).log().real
    diag = (diagonal_value(s,t[0],a[0])+diagonal_value(s,c,a[2]))/4
    return second-mu**2+az+diag, Mat([[v] for v in g]), Mat(H)
