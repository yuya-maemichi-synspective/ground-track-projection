"""Ball-arithmetic isolation and local invariants. Coordinates (s,b,t,theta,chi,y,d,l)."""

from math import factorial
from functools import lru_cache
from flint import arb_mat as Mat, fmpq_mat
from gradient import R, PI, DOM, gradient, check_domain


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(p, u, h=1):
    return [a + h * b for a, b in zip(p, u)]


def neg(u):
    return [-a for a in u]


def basis(j, n=8):
    return [R(int(i == j)) for i in range(n)]


def balls(v, rad):
    return [x.mid() + R(0, rad) for x in v]


def mat(cols):
    return Mat(cols).transpose()


def vec(m):
    return list(m.entries())


def coords(p, offset=True):
    s, b, t, f, c, y, d, l = p
    pi = PI if offset else 0
    return [s, y + b, y - b, d + t, d - t, l + f, l - f, pi - l + c, pi - l - c]


def grad(p, n=53):
    P = coords(p)
    g = gradient(P[0], P[1:5], P[5:], n)
    return [
        g[0] - g[1],
        g[2] - g[3],
        g[4] - g[5],
        g[6] - g[7],
        g[0] + g[1],
        g[2] + g[3],
        g[4] + g[5] - g[6] - g[7],
    ]


@lru_cache(None)
def weights(k, m):
    nodes = list(range(-m, m + 1))
    moments = fmpq_mat([[j**i for j in nodes] for i in range(2 * m + 1)])
    rhs = fmpq_mat([[factorial(k) if i == k else 0] for i in range(2 * m + 1)])
    weights = moments.solve(rhs)
    assert moments * weights == rhs
    return [R(x) for x in weights.entries()]


def diff(fun, p, u, k, m=3, h=None, r=None, M=13000):
    """Directional derivative on a radius-r complex disk, exact to degree 2m."""
    if h is None:
        h = R(2) ** -26
    if r is None:
        r = R(2) ** -12
    physical = coords(p)
    vel = coords(u, False)
    assert all(
        v - r * abs(w) > R(lo) and v + r * abs(w) < R(hi) and r * abs(w) < R(im)
        for v, w, (lo, hi, im) in zip(physical, vel, DOM)
    )
    assert k <= 2 * m and 0 < m * h < r
    coeff = weights(k, m)
    out = None
    for j, weight in zip(range(-m, m + 1), coeff):
        if weight == 0:
            continue
        value = fun(add(p, u, j * h))
        if out is None:
            out = [R(0)] * len(value)
        out = add(out, value, weight)
    err = (
        M
        * sum(abs(c) for c in coeff)
        * (m * h / r) ** (2 * m + 1)
        / (1 - m * h / r)
        / h**k
    )
    return [v / h**k + R(0, err) for v in out]


def unpack(z):
    return z[:5] + [R(0)] * 3, [R(0)] * 5 + [R(1), z[5], z[6]]


def F(z):
    p, w = unpack(z)
    return grad(p)[:4] + diff(grad, p, w, 1, m=5, h=R(2) ** -34)[4:]


def jac_event(z):
    p, w = unpack(z)
    cols = []
    for j in range(7):
        if j < 5:
            v = basis(j)
            a = diff(grad, p, v, 1)[:4]
            pp = diff(grad, p, add(v, w), 2, m=4)
            pm = diff(grad, p, add(v, w, -1), 2, m=4)
            c = [(x - y) / 4 for x, y in zip(pp[4:], pm[4:])]
        else:
            a = [R(0)] * 4
            c = diff(grad, p, basis(j + 1), 1)[4:]
        cols.append(a + c)
    return mat(cols)


def maxabs(v):
    return max(x.abs_upper() for x in v)


def norm(m):
    return max(
        sum(abs(m[i, j]) for j in range(m.ncols())).abs_upper()
        for i in range(m.nrows())
    )


def identity(n):
    return Mat([[int(i == j) for j in range(n)] for i in range(n)])


def fmt(v):
    return [x.str(13) for x in v]


def locate():
    z = list(
        map(
            R,
            [
                ".12526040625",
                ".0228803622",
                ".7204369972",
                ".94904477876",
                "-.00436796673",
                "-.36116",
                ".04278",
            ],
        )
    )
    A = jac_event(z).mid().inv().mid()
    for j in range(12):
        delta = vec(A * Mat([[x] for x in F(z)]))
        print("Newton correction", j, maxabs(delta).str(5), flush=True)
        z = [(v - d).mid() for v, d in zip(z, delta)]
        if maxabs(delta) < R("1e-36"):
            break
    rad = R("1e-32")
    Z = balls(z, rad)
    off = maxabs(vec(A * Mat([[x] for x in F(z)])))
    lip = norm(identity(7) - A * jac_event(Z))
    print(
        "event contraction: delta, Lip, radius",
        off.str(8),
        lip.str(8),
        rad.str(8),
        flush=True,
    )
    assert off + lip * rad < rad and lip < 1
    print("event box", fmt(Z), flush=True)
    print("event contraction centre", [x.str(50, radius=False) for x in z], flush=True)
    return Z


def spectrum_symmetric(H, d):
    import numpy as np

    D = Mat(
        [
            [1 / R(d[j]).sqrt() if i == j else 0 for j in range(len(d))]
            for i in range(len(d))
        ]
    )
    A = D * H * D

    # Inertia at rational test shifts by LDL pivots. No eigenvector rounding.
    def negative(mu):
        K = A - identity(len(d)) * mu
        count = 0
        for j in range(len(d)):
            t = K[j, j]
            assert t > 0 or t < 0
            count += int(t < 0)
            for k in range(j + 1, len(d)):
                for l in range(j + 1, len(d)):
                    K[k, l] -= K[k, j] * K[j, l] / t
        return count

    vals = np.linalg.eigvalsh(
        np.array([[float(x.mid()) for x in row] for row in A.tolist()])
    )
    out = []
    for i, v in enumerate(vals):
        if abs(v) < 1e-5:
            continue
        l = int(np.floor(v * 100000)) - 1
        r = l + 3
        assert negative(R(l) / 100000) == i and negative(R(r) / 100000) == i + 1
        out.append((l / 100000, r / 100000))
    return out


def invariants(Z):
    p, w = unpack(Z)
    H = mat([diff(grad, p, basis(j), 1) for j in range(1, 8)])
    A = Mat([row[:4] for row in H.tolist()[:4]])
    C = Mat([row[4:] for row in H.tolist()[4:]])
    print(
        "nonzero spectra even/odd",
        spectrum_symmetric(A, [2] * 4),
        spectrum_symmetric(C, [2, 2, 4]),
        flush=True,
    )
    g = [v / 2 for v in diff(grad, p, w, 2, m=4)[:4]]
    corr = dot(g, vec(A.solve(Mat([[x] for x in g])))) / 2
    c4 = dot(w[5:], diff(grad, p, w, 3, m=5, h=R(2) ** -25)[4:]) / 24
    sgrad = diff(grad, p, basis(0), 1)[:4]
    tangent = [R(1)] + neg(vec(A.solve(Mat([[x] for x in sgrad])))) + [R(0)] * 3
    qp = R(0)
    for j in range(5):
        u = basis(j)
        pp = diff(grad, p, add(u, w), 2, m=5)
        pm = diff(grad, p, add(u, w, -1), 2, m=5)
        qp += tangent[j] * dot(w[5:], [(x - y) / 8 for x, y in zip(pp[4:], pm[4:])])
    norm2 = 2 + 2 * w[6] ** 2 + 4 * w[7] ** 2
    red = c4 - corr
    amp = (-qp / (2 * red)).sqrt()
    print(
        "physical y: direct correction reduced Qprime amplitude",
        fmt([c4, corr, red, qp, amp]),
        flush=True,
    )
    print(
        "unit norm: direct correction reduced eigenvalue slope amplitude",
        fmt(
            [
                c4 / norm2**2,
                corr / norm2**2,
                red / norm2**2,
                2 * qp / norm2,
                amp * norm2.sqrt(),
            ]
        ),
        flush=True,
    )

    def inside(x, lo, hi):
        return x > R(lo) and x < R(hi)

    assert inside(red / norm2**2, "19.09260", "19.09263")
    assert inside(2 * qp / norm2, "-10.122", "-10.120")
    assert inside(amp * norm2.sqrt(), ".3639", ".3642")
    assert inside(amp, ".2415", ".2419")
    assert red > 0 and qp < 0
    return p


if __name__ == "__main__":
    check_domain()
    Z = locate()
    invariants(Z)
