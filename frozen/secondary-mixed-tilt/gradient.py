"""Validated gradient on the ordered sheet t2 <= t1; its analytic continuation
is used at and across b=0. Python 3 + python-flint 0.9.0."""

from functools import lru_cache
from flint import arb as R, acb as C, ctx

ctx.prec = 288
PI = R.pi()
I = C(0, 1)
SIGNS = ((1, 1, 1, -1), (1, -1, 1, -1), (-1, -1, 1, -1))
PAIRS = tuple((j, k) for j in range(4) for k in range(j))


def box(lo, hi):
    return R(lo).union(R(hi))


def rectangle(lo, hi, im):
    return C(box(lo, hi), R(0, R(im)))


def signed_log(z):
    assert z.real > 0, ("log branch", z)
    return z.log()


def sinc_bound(z):
    # Integral representation sinc(z)=int_0^1 cos(t z)dt.
    return (box(0, 1) * z).cos()


def prepare(s, t, angles, complex_box=False):
    log = signed_log if complex_box else lambda x: x.log()
    xj = [y.tanh() for y in t[:2]]
    r = [y / s for y in xj]
    if complex_box:
        assert all(abs(y) < 1 for y in r)
    uj = [y.asin() for y in r]
    cuts = [-PI / 2, uj[1], uj[0], PI / 2]
    if complex_box:
        cuts = [C(x) for x in cuts]
    means = [2 * u / PI for u in uj] + [1, -1]
    scorr = []
    for u in uj:
        l = PI / 2 + u
        r = PI / 2 - u
        scorr.append((l * (log(l) - 1) - r * (log(r) - 1)) / (4 * PI))
    if complex_box:
        az = [
            (I * (angles[j] - angles[k]), -I * (angles[j] - angles[k]))
            for j, k in PAIRS
        ]
    else:
        az = [(C(0, angles[j] - angles[k]).exp(), None) for j, k in PAIRS]
    return cuts, means, scorr, uj, xj, az


def integral_piece(s, t, pre, k, v, complex_box=False):
    cuts, means, _, uj, xj, az = pre
    log = signed_log if complex_box else lambda x: x.log()
    span = cuts[k + 1] - cuts[k]
    u = cuts[k] * (1 - v) + cuts[k + 1] * v if complex_box else cuts[k] + span * v
    X = s * u.sin()
    if complex_box:
        assert abs(X) < 1
    T = X.atanh()
    eps = SIGNS[k]
    dist = [e * (y - T) for e, y in zip(eps, t)]
    rad = [(-d).exp() for d in dist]
    f = sum(dist) / 4 + log(1 - X * X) / 2
    acc = [(e - m) * f / 2 for e, m in zip(eps, means)] + [s * 0 for _ in range(4)]
    for j in range(4):
        e = eps[j]
        if j < 2:
            d = (u - uj[j]) / 2
            sinc = sinc_bound(d) if complex_box else d.sinc()
            L = (
                log(2 * s)
                + log(((u + uj[j]) / 2).cos())
                + log(sinc)
                - log(1 + e * xj[j])
                - log(1 - e * X)
            )
        else:
            L = log(1 - rad[j] * rad[j])
        acc[j] += e * L / 4
    for (j, l), (ep, em) in zip(PAIRS, az):
        if complex_box:
            expo = (eps[j] + eps[l]) * T - eps[j] * t[j] - eps[l] * t[l]
            lp = signed_log(1 - (expo + ep).exp())
            lm = signed_log(1 - (expo + em).exp())
            re, im = (lp + lm) / 2, (lp - lm) / (2 * I)
        else:
            L = (1 - rad[j] * rad[l] * ep).log()
            re, im = L.real, L.imag
        acc[j] += eps[j] * re / 4
        acc[l] += eps[l] * re / 4
        acc[4 + j] += im / 4
        acc[4 + l] -= im / 4
    return [a * span / PI for a in acc]


# Holomorphic domain (parameters are physical cone coordinates).
DOM = [
    (".116", ".134", ".005"),
    ("-.034", ".034", ".012"),
    ("-.034", ".034", ".012"),
    (".697", ".744", ".013"),
    ("-.744", "-.697", ".013"),
    (".920", ".978", ".015"),
    ("-.978", "-.920", ".015"),
    ("3.120", "3.163", ".016"),
    ("3.120", "3.163", ".016"),
]
PANELS = 8
FACTOR = 4
MAJORANT = 1000


def check_domain():
    # Slice the widest real coordinate of each moving cut indirectly by
    # subdividing the two in-band ordinates. Disk in v covered by a square.
    D = [rectangle(*p) for p in DOM]
    worst = R(0)
    for a in range(3):
        for b in range(3):
            P = D[:]
            for j, part in [(1, a), (2, b)]:
                lo, hi, im = map(R, DOM[j])
                P[j] = C(
                    box(lo + (hi - lo) * part / 3, lo + (hi - lo) * (part + 1) / 3),
                    R(0, im),
                )
            s = P[0]
            t = P[1:5]
            pre = prepare(s, t, P[5:], True)
            for c in pre[2]:
                assert abs(c) < 20
            for k in range(3):
                for panel in range(PANELS):
                    mid = R(2 * panel + 1) / (2 * PANELS)
                    radius = R(FACTOR) / (2 * PANELS)
                    v = C(mid + R(0, radius), R(0, radius))
                    vals = integral_piece(s, t, pre, k, v, True)
                    assert all(abs(x) < MAJORANT for x in vals), (k, panel, vals)
                    for x in vals:
                        worst = worst.max(abs(x).abs_upper())
    print(
        "holomorphic panel bound",
        worst,
        "full gradient bound",
        3 * MAJORANT + 20,
        flush=True,
    )


@lru_cache(None)
def rule(n):
    rule = []
    for j in range(n):
        z, w = R.legendre_p_root(n, j, weight=True)
        for panel in range(PANELS):
            rule.append(((panel + (1 + z) / 2) / PANELS, w / (2 * PANELS)))
    return rule


def gradient(s, t, angles, n=53):
    vals = [s, *t, *angles]
    assert all(z > R(lo) and z < R(hi) for z, (lo, hi, _) in zip(vals, DOM))
    pre = prepare(s, t, angles)
    total = [*pre[2], *[R(0) for _ in range(6)]]
    for k in range(3):
        for v, w in rule(n):
            row = integral_piece(s, t, pre, k, v)
            for j in range(8):
                total[j] += w * row[j]
    error = 6 * MAJORANT * R(FACTOR) ** (-2 * n) / (1 - 1 / R(FACTOR))
    return [x + R(0, error) for x in total]


if __name__ == "__main__":
    check_domain()
    s, b, t, theta, chi = map(R, [".12526", ".02288", ".72044", ".94904", "-.00437"])
    print(gradient(s, [b, -b, t, -t], [theta, -theta, PI + chi, PI - chi]))
