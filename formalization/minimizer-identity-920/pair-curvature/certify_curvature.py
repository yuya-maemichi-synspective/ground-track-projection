"""Interior support (3) at s = 23/25. Standalone real ball calculation."""
from fractions import Fraction
from functools import cache
from itertools import product
import sys
import flint
from flint import arb as R, ctx

ctx.prec = 96
N, J, M = 128, 1024, 24
s, pi = R(23)/25, R.pi()
beta, alpha = s.atanh(), 2*pi/3
d, e = R(37)/200, R(361)/1000
base = R("-0.352178477751431", "1e-15")
unit = R(0, 1)
gamma, target, angular = R(3)/40, R(1)/50, R(13)/5
track = [-(s*(pi*((2*i+1+unit)/(2*J))).cos()).atanh() for i in range(J)]
eh = sum(-v.cosh().log()-v/4 for v in track)/J
expT = [(v-beta).exp() for v in track]


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def single(t):
    y = t.tanh()
    D = s*s-(1-s*s)*t.sinh()**2
    p = 1/(pi*t.cosh()*D.sqrt())
    r = 2*(y/s).asin()/pi
    m = c = R(0)
    data = []
    for T, f in zip(track, expT):
        z = t-T
        sign = 1 if z > 0 else -1 if z < 0 else unit
        m += abs(z)
        v = (-abs(z)).exp()
        c += v*f
        data.append((v, sign))
    m, c = m/J, c/J
    l = (1-r)*(t-beta).exp()-c
    k = c-2*p*(t-beta).exp()
    A = ((1-r*r-2*m*p)/8 + p*(-t.cosh().log()-t/4-eh)
         + (2*p*(4*D/s).log()-1+y*r)/4 - 9*(l*l+c*k)/4)
    return t, p, m, r, c, l, k, A, data


def check_track():
    require(len(track) == J, "track length")
    for i, cell in enumerate(track):
        for end in (i, i+1):
            point = -(s*(pi*end/J).cos()).atanh()
            require(cell.contains(point), ("track coverage", i, end))


# Use the stated endpoints independently of the radius in the constructor.
bracket = (R(-352178477751432)/10**15, R(-352178477751430)/10**15)
require(all(base.contains(b) for b in bracket), "stationary bracket")


def check_ordinate(ball, x, label):
    for b in bracket:
        require(ball.contains(b+d*x), label)


@cache
def angular_column(i):
    col = single(base+d*(2*i+1-M+unit)/M)
    for end in (i, i+1):
        check_ordinate(col[0], R(2*end)/M-1, ("ordinate coverage", i, end))
    return col


@cache
def cosine_cell(k):
    C = (alpha+e*(2*k+1-M+unit)/M).cos()
    for end in (k, k+1):
        point = (alpha+e*(R(2*end)/M-1)).cos()
        require(C.contains(point), ("cosine coverage", k, end))
    require(C.upper() < 0, "cosine")
    return C


def angular_pair(i, j):
    F, G = angular_column(i), angular_column(j)
    products = [v*w for (v, _), (w, _) in zip(F[-1], G[-1])]
    lo = [f.lower() for f in products]
    hi = [min(f.upper(), R(1)) for f in products]
    require(len(lo) == J and all(0 < a <= b for a, b in zip(lo, hi)),
            "exponential")
    return lo, hi, F[4]*G[4]


def angular_bounds(pair, k):
    """Two outward endpoints of G_ZZ on the actual proof box."""
    lo, hi, cc = pair
    C = cosine_cell(k)
    cap = 9*cc*C/4

    def evaluate(values, z):
        # 1-K increases in f and decreases in z = cos(theta) for 0 < f <= 1.
        val = sum(2*f*(f-z)/(1+f*f-2*f*z) for f in values)/(8*J)
        return (val+cap)*e*e*1000

    lower = evaluate(lo, C.upper()).lower()
    upper = evaluate(hi, C.lower()).upper()
    require(lower.is_finite() and upper.is_finite() and lower <= upper,
            "angular endpoints")
    return lower, upper


def angle():
    count, bound = 0, R(100)
    for i in range(M):
        for j in range(i, M):
            pair = angular_pair(i, j)
            for k in range(M):
                lower, _ = angular_bounds(pair, k)
                require(lower > angular, ("angular curvature", i, j, k))
                bound = min(bound, lower)
                count += 1
    require(count == M*M*(M+1)//2, "angular count")
    print("angular boxes", count, "minimum lower endpoint", bound.str(12))


@cache
def column(i):
    return single(base+d*(i+unit*R(3)/2)/N)


@cache
def hessian(i, j):
    """Five entries at alpha. Lowercase and uppercase for the two points."""
    t, p, m, r, c, l, k, A, left = column(i)
    u, P, M0, R0, C, L, K, B, right = column(j)
    sine = alpha.sin()
    H = I = Y = Z = R(0)
    for (v, a), (w, b) in zip(left, right):
        f = v*w
        z = 1/(1+f+f*f)
        h = (1-f*f)*z
        val = 2*sine*f*z
        H += h
        I += a*b*h
        Y += a*val
        Z += b*val
    H, I, Y, Z = (a/J for a in (H, I, Y, Z))
    D = (2*(t-u).cosh()+1).log()
    xx = A/2+(2*p*(D-M0)+H-1)/8+9*k*C/8-gamma/2
    yy = B/2+(2*P*(D-m)+H-1)/8+9*K*c/8-gamma/2
    xy = (I-r*R0)/8+9*l*L/8-gamma
    xz = Y/8+9*l*C*sine/4
    yz = Z/8+9*L*c*sine/4
    return xx*d*d*1000, yy*d*d*1000, xy*d*d*1000, xz*d*e*1000, yz*d*e*1000


def radial_cells():
    ids = {i: [((2*i+1)*(2*k+1)+2*N)//(4*N) for k in range(N)]
           for i in range(-N, N)}
    # The four corner images bound rho*X by bilinearity. Check the actual
    # cached t balls used by hessian(), including both bracket endpoints.
    worst = 0
    for i in range(-N, N):
        require(len(ids[i]) == N, "radial length")
        for k, m in enumerate(ids[i]):
            t = column(m)[0]
            for x, r in product((i, i+1), (k, k+1)):
                check_ordinate(t, R(x*r)/(N*N), ("column coverage", i, k, x, r))
                worst = max(worst, abs(x*r-m*N))
    require(2*worst <= 3*N, "radial rounding")
    print("radial corners", 8*N*N, "maximum error in grid units", Fraction(worst, N))
    return ids


def certify():
    ids = radial_cells()
    count, diag, det = 0, R(100), R(100)
    h = angular-target
    for i in ids:
        for j in range(i, N):
            a = b = c = u = v = R(0)
            for k, (m, n) in enumerate(zip(ids[i], ids[j])):
                A, B, C, U, V = hessian(m, n)
                w = 2*N-2*k-1
                a += w*A
                b += w*B
                c += w*C
                u += U
                v += V
            a, b, c = (z/(N*N) for z in (a, b, c))
            u, v = u/N, v/N
            for p, q in product((-1, 1), repeat=2):
                U, V = (p*u).lower(), (q*v).lower()
                x = a.lower()-target-U*U/h
                y = b.lower()-target-V*V/h
                z = (p*q*c).lower()-U*V/h
                delta = x*y-z*z
                require(x > 0 and y > 0 and delta > 0, (i, j, p, q))
                diag = min(diag, x.lower(), y.lower())
                det = min(det, delta.lower())
                count += 1
    print("Hessian cells", hessian.cache_info().misses, "signed matrices", count)
    print("Schur minima of lower endpoints", diag.str(12), det.str(12))


if __name__ == "__main__":
    print("Python", sys.version.split()[0], "python-flint", flint.__version__)
    print("precision", ctx.prec, "J", J, "M", M, "N", N)
    check_track()
    angle()
    certify()
    print("PASS")
