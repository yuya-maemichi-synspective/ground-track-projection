"""Certify a continuous graph over b from the primary bifurcation to the event.
All predictor coefficients and preconditioning matrices may be arbitrary proposals."""

import json, sys
from pathlib import Path
from multiprocessing import Pool
from event import R, Mat, grad, PI, DOM, maxabs, mat, vec, identity, norm, add
from gradient import check_domain

L = R(".024")
rho = R("1.5")
tube = R("1e-21")
NSEED = 48
NRES = 204
NJAC = 88
polyfile = Path(__file__).with_name("predictor.json")


def node(i, n):
    return (PI * R(2 * i + 1) / (2 * n)).cos()


def F(b, y, n=36):
    s, t, th, k = y
    g = grad([s, b, t, th, b * k, R(0), R(0), R(0)], n)
    return [g[0] / b, g[1], g[2], g[3] / b]


def jac_point(b, y):
    h = R(2) ** -40
    columns = []
    for j in range(4):
        unit = [R(int(i == j)) for i in range(4)]
        a = F(b, add(y, unit, h))
        c = F(b, add(y, unit, -h))
        columns.append([(p - q) / (2 * h) for p, q in zip(a, c)])
    return mat(columns)


def seed(i):
    b = L * node(i, NSEED)
    y = [
        R(".123072") + R("4.2") * b * b,
        R(".7183") + 4 * b * b,
        R(".949") + b * b / 10,
        R("-.18535") - 10 * b * b,
    ]
    J = jac_point(b, y).mid().inv().mid()
    for _ in range(30):
        delta = vec(J * Mat([[x] for x in F(b, y)]))
        y = [(a - d).mid() for a, d in zip(y, delta)]
        if maxabs(delta) < R("1e-32"):
            break
    assert maxabs(delta) < R("1e-30")
    return [v.str(55, radius=False) for v in y]


def coefficients(values, n):
    # Even interpolant at n Gauss-Chebyshev nodes from its positive half.
    assert n % 2 == 0 and len(values) == n // 2
    return [
        [
            sum(
                R(2 if k == 0 else 4)
                / n
                * (PI * R((2 * i + 1) * k) / n).cos()
                * values[i][j]
                for i in range(n // 2)
            )
            for j in range(len(values[0]))
        ]
        for k in range(n // 2)
    ]


def create():
    with Pool(4) as pool:
        ys = pool.map(seed, range(NSEED // 2))
    coeff = coefficients([[R(x) for x in y] for y in ys], NSEED)
    polyfile.write_text(
        json.dumps(
            [[x.mid().str(50, radius=False) for x in row] for row in coeff], indent=2
        )
    )


def load():
    return [[R(x) for x in row] for row in json.loads(polyfile.read_text())]


def at(c, x):
    v = 2 * x * x - 1
    prev, cur = R(1), v
    y = c[0][:]
    for k in range(1, len(c)):
        y = add(y, c[k], cur)
        prev, cur = cur, 2 * v * cur - prev
    return y


def check_domains(c):
    # Bernstein ellipse in x, with independent complex shifts of each y_i.
    global shift, M
    shift = R(".001")
    for j in range(4):
        bound = sum(
            abs(c[k][j]) * (rho ** (2 * k) + rho ** (-2 * k)) / 2
            for k in range(1, len(c))
        )
        if j in (0, 1, 2):
            coord = (0, 3, 5)[j]
            lo, hi, im = map(R, DOM[coord])
            assert (
                c[0][j] - bound - shift > lo
                and c[0][j] + bound + shift < hi
                and bound + shift < im
            )
            if j == 1:
                assert -c[0][j] - bound - shift > R(DOM[4][0]) and -c[0][
                    j
                ] + bound + shift < R(DOM[4][1])
            if j == 2:
                assert -c[0][j] - bound - shift > R(DOM[6][0]) and -c[0][
                    j
                ] + bound + shift < R(DOM[6][1])
        else:
            cap = L * (rho + 1 / rho) / 2 * (abs(c[0][j]) + bound + shift)
            assert (
                PI - cap > R(DOM[7][0])
                and PI + cap < R(DOM[7][1])
                and cap < R(DOM[7][2])
            )
    assert L * (rho + 1 / rho) / 2 < R(".034") and L * (rho - 1 / rho) / 2 < R(".012")
    M = R(13000) / (L * (rho - 1 / rho) / 2)


def sample(args):
    kind, i, n = args
    c = load()
    x = node(i, n)
    b = L * x
    y = at(c, x)
    v = F(b, y) if kind == "F" else list(jac_point(b, y).entries())
    return [a.str(60) for a in v]


def cheb_bounds(pool, kind, n):
    rows = pool.map(sample, [(kind, i, n) for i in range(n // 2)])
    cc = coefficients([[R(x) for x in row] for row in rows], n)
    # Analytic interpolation error; finite differences at nodes additionally
    # have truncation error. Inject that at every node via the coefficient norm.
    bound = M if kind == "F" else M / shift
    interp = 4 * bound * rho ** (1 - n) / (rho - 1)
    h = R(2) ** -40
    fd = M * h * h / shift**3 / (1 - h / shift) if kind != "F" else R(0)
    error = interp + 2 * n * fd
    return [
        row0 + R(0, sum(abs(row[j]) for row in cc[1:]) + error)
        for j, row0 in enumerate(cc[0])
    ]


def verify(Z=None):
    check_domain()
    c = load()
    check_domains(c)
    A = jac_point(L / 2, at(c, R(".5"))).mid().inv().mid()
    with Pool(4) as pool:
        f = cheb_bounds(pool, "F", NRES)
        print("parent uniform residual", maxabs(f).str(8), flush=True)
        Jlist = cheb_bounds(pool, "J", NJAC)
    # At a shifted real point, each second derivative is bounded by
    # 2 M / (shift-tube)^2. Maximum modulus is applied in x first.
    inflate = 8 * M * tube / (shift - tube) ** 2
    J = Mat(4, 4, [z + R(0, inflate) for z in Jlist])
    off = maxabs(vec(A * Mat([[v] for v in f])))
    lip = norm(identity(4) - A * J)
    print(
        "parent uniform contraction",
        off.str(9),
        lip.str(9),
        "tube",
        tube.str(6),
        flush=True,
    )
    assert off + lip * tube < tube
    y0 = at(c, R(0))
    print("s at b=0", (y0[0] + R(0, tube)).str(15), flush=True)
    assert y0[0] - tube > R(".12304") and y0[0] + tube < R(".12310")
    if Z is not None:
        s, b, t, th, chi = Z[:5]
        err = maxabs([u - v for u, v in zip([s, t, th, chi / b], at(c, b / L))])
        print("event distance from predictor", err.str(8), flush=True)
        assert err < tube
    return c


if __name__ == "__main__":
    if "--generate" in sys.argv:
        create()
    verify()
