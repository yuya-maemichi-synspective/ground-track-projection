"""Validated convex neighborhoods on the equatorial-pair midpoint-longitude slice."""
from functools import lru_cache
from itertools import combinations
import csv
from pathlib import Path
import sys
import time
import flint
from flint import arb as R, acb as C, arb_mat as M, ctx

ctx.prec = 88
PI = R.pi()
ONE = R(1)
PAIRS = tuple(combinations(range(4),2))
N = 512
# See the manuscript for the ordering of the seven free coordinates.
P = M([[0,0],[0,0],[1,0],[-1,0],[0,1],[0,0],[0,0]])


def interval(a,b):
    return R(a).union(R(b))


def uncertainty(r):
    return R(0,r.abs_upper())


@lru_cache(None)
def phase_grid(n):
    ends = [PI*(2*j-n)/(2*n) for j in range(n+1)]
    return [(a.union(b),a.sin().union(b.sin())) for a,b in zip(ends,ends[1:])]


@lru_cache(None)
def gauss():
    return [R.legendre_p_root(16,k,weight=True) for k in range(16)]


def positive(z):
    if not z.real>0:
        raise ValueError("logarithm outside the certified half plane")
    return z


def family_gradient(s,t,h):
    """Validated derivative in (t,h) at an anchor over an inclination slab."""
    r = (-t).exp()
    p = r*r
    ep = C(0,h).exp()
    eq = ep**2
    def terms(u,wide):
        x = s*u.sin()
        ratio = positive(1-x)/positive(1+x)
        a = positive(1+r*ep).log()+positive(1+r*ratio*ep).log()
        b = positive(1-ratio*eq).log()
        d = positive(1-p/ratio).log()+positive(1-p*ratio).log()+2*(1-p).log()
        if wide:
            # Also enclose conjugate-longitude extensions for Re/Im parts.
            ac = positive(1+r*ep.conjugate()).log()+positive(1+r*ratio*ep.conjugate()).log()
            bc = positive(1-ratio*eq.conjugate()).log()
            return ((d+a+ac)/4, (a+b-ac-bc)/(4*C(0,1)))
        return (d.real/4+a.real/2,(a.imag+b.imag)/2)
    result = [R(0),R(0)]
    for k in range(16):
        mid = PI*(2*k+1)/64
        half = PI/64
        rad = (2*half).abs_upper()
        sup = terms(C(mid+R(0,rad),R(0,rad)),True)
        vals = [R(0),R(0)]
        for z,w in gauss():
            g = terms(mid+half*z,False)
            for i in range(2):
                vals[i] += w*g[i]
        for i in range(2):
            assert sup[i].is_finite()
            result[i] += (vals[i]+uncertainty(8*abs(sup[i])*R(2)**-32))/32
    return M([[g] for g in result])


def hessian(s,ts,ls,n):
    """Interval slice Hessian; all four ordinates and three longitudes are free."""
    x = [t.tanh() for t in ts]
    assert x[2]>s and x[3]<-s and all(abs(v)<s for v in x[:2])
    angles = [(ls[j]-ls[k]).sin_cos() for j,k in PAIRS]
    cuts = [(v/s).asin() for v in x[:2]]
    derivatives = [(1-v*v)/(s*a.cos()) for v,a in zip(x,cuts)]
    # f omits the constant (t3-t4)/4; the two cap signs are fixed.
    mean = R(0)
    diagonal = [R(0) for j in range(4)]
    pair_moments = [[R(0) for i in range(4)] for jk in PAIRS]
    cap_signs = [ONE,-ONE]
    for u,sinu in phase_grid(n):
        X = s*sinu
        T = X.atanh()
        dist = [abs(T-ts[j]) for j in range(2)]+[ts[2]-T,T-ts[3]]
        rad = [(-v).exp() for v in dist]
        e = [ONE if a>u else -ONE if a<u else interval(-1,1) for a in cuts]+cap_signs
        mean += (dist[0]+dist[1])/4+(1-X*X).log()/2
        for j in range(2):
            a = cuts[j]
            v = (u-a)/2
            # On |v|<pi/2, sinc decreases with |v|.
            av = abs(v)
            assert av < PI/2
            sinc = av.upper().sinc().union(av.lower().max(R(0)).sinc())
            dsinc = -v/3 * (-v*v/4).hypgeom_0f1(R('2.5'))
            # e * [-e(1-e*x)] = -1+e*x on each actual sign.
            diagonal[j] += (-e[j]*derivatives[j]/2 *
                            (((u+a)/2).tan()+dsinc/sinc)-1+e[j]*x[j])/4
        for j in (2,3):
            rr = rad[j]**2
            diagonal[j] += rr/(2*(1-rr))
        for i,(j,k) in enumerate(PAIRS):
            sn,cs = angles[i]
            r = rad[j]*rad[k]
            den = 1-2*r*cs+r*r
            assert den>0
            W = r*(cs-r)/(4*den)
            Y = r*sn/(4*den)
            row = pair_moments[i]
            row[0] += W
            row[1] += e[j]*e[k]*W
            row[2] += e[j]*Y
            row[3] += e[k]*Y
    H = [[R(0) for k in range(8)] for j in range(8)]
    for j in range(4):
        H[j][j] += diagonal[j]/n
    for i,(j,k) in enumerate(PAIRS):
        W,Woff,Yj,Yk = [v/n for v in pair_moments[i]]
        H[j][j] += W
        H[k][k] += W
        H[j][k] += Woff
        H[k][j] += Woff
        for a,ea in [(j,1),(k,-1)]:
            for b,eb in [(j,1),(k,-1)]:
                H[a+4][b+4] -= ea*eb*W
            for b,Yb in [(j,Yj),(k,Yk)]:
                H[b][4+a] += ea*Yb
                H[4+a][b] += ea*Yb
    for j,a in enumerate(cuts):
        for k,b in enumerate(cuts):
            sign_product = ONE if j == k else 1-2*abs(a-b)/PI
            H[j][k] += (sign_product-4*a*b/PI**2)/8
        rho = derivatives[j]/PI
        at = sum(abs(ts[j]-ts[k]) for k in range(2) if k!=j)/4-ts[j].cosh().log()
        H[j][j] += rho*(at-mean/n)
        bcut = (2*s*a.cos()/(1-x[j]**2)).log()
        H[j][j] += rho*((PI/2+a).log()+(PI/2-a).log()+2*bcut)/4
        for k in range(4):
            if k!=j:
                z = C(-abs(ts[j]-ts[k]),ls[j]-ls[k]).exp()
                H[j][j] += rho*(1-z).log().real/2
    # The first five coordinates lift identically; lambda2 = -theta.
    lift = M([[int(i==j) for j in range(7)] for i in range(5)] + [
        [0,0,0,0,-1,0,0],
        [0,0,0,0,0,1,0],
        [0,0,0,0,0,0,1],
    ])
    return lift.transpose()*M(H)*lift


def norm(m):
    return max(sum(abs(m[i,j]) for j in range(m.ncols())).abs_upper()
               for i in range(m.nrows()))


def certify(lo,hi,t,h,root_radius,radius,mu,n):
    s = interval(lo,hi)/1000000
    assert 0 < root_radius < radius and mu > 0
    assert t+radius < 3 and h-radius>0 and h+radius<PI/2
    assert (t-radius).tanh()>s and radius.tanh()<s
    noise = uncertainty(radius)
    # Enclose the whole rectangular neighborhood about this tabulated anchor.
    H = hessian(s,[noise,noise,t+noise,-t+noise],[h+noise,-h+noise,PI+noise,PI+noise],n)
    J = P.transpose()*H*P
    inv = J.mid().inv().mid()
    residual = family_gradient(s,t,h)
    shift = norm(inv*residual)
    rate = norm(M([[1,0],[0,1]])-inv*J)
    assert shift+rate*root_radius < root_radius, ('root',lo,shift,rate)
    # Shift by mu I before testing positive definiteness.
    shifted = H-M([[mu if j==k else 0 for k in range(7)] for j in range(7)])
    pivots = []
    for j in range(7):
        pivot = shifted[j,j]
        pivots.append(pivot.lower())
        assert pivot>0, ('curvature',lo,j,pivot)
        for k in range(j+1,7):
            for m in range(j+1,7):
                shifted[k,m] -= shifted[k,j]*shifted[j,m]/pivot
    return shift+rate*root_radius,rate,min(pivots)


def main():
    if not __debug__:
        raise RuntimeError("This certificate requires Python assertions.")
    start = time.monotonic()
    radius = R(3)/1024
    core = radius/2
    mu = ONE/1024
    print("Python", sys.version.split()[0], "python-flint", flint.__version__,
          "precision", ctx.prec, "Hessian phase panels per slab", N)
    print("slice: (t1,t2,t3,t4,theta,lambda3,lambda4); lambda1=theta, lambda2=-theta")
    print("anchor radius",radius,"root radius",core,"Hessian floor",mu)
    print("kappa lo/1e6 hi/1e6 root_image_upper contraction_upper shifted_pivot_lower")
    last = 650000
    count = 0
    max_image = R(0)
    max_rate = R(0)
    min_pivot = R(1)
    with Path(__file__).with_name("anchors.csv").open(newline="") as records:
        for row in csv.DictReader(records):
            lo,hi,t,h = [int(row[key]) for key in
                         ("lower_millionths","upper_millionths","t_times_2pow32","theta_times_2pow32")]
            assert lo == last and hi == lo+250 and hi<=779000
            image,rate,pivot = certify(lo,hi,R(t)/2**32,R(h)/2**32,core,radius,mu,N)
            print(2,lo,hi,image.upper(),rate.upper(),pivot.lower())
            max_image = max(max_image,image.upper())
            max_rate = max(max_rate,rate.upper())
            min_pivot = min(min_pivot,pivot.lower())
            last = hi
            count += 1
    assert last == 779000 and count == 516
    print("slabs",count,"maximum image radius",max_image,
          "maximum contraction",max_rate,"minimum shifted pivot",min_pivot)
    print("wall seconds",round(time.monotonic()-start,2))
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        import traceback
        traceback.print_exc()
        print("FAIL")
        raise SystemExit(1)
