"""Floating-point cross-check, separate from the interval evaluator.
The graded phase quadrature and first variations come from the continuation
archive's occupancy_symmetry_branch_stable.py. Evaluate on fully split phases.
"""

from functools import lru_cache
import numpy as np
from scipy.optimize import root, brentq
from scipy.special import roots_legendre, spence


@lru_cache(None)
def rule(n):
    x, w = roots_legendre(n)
    return (x + 1) / 2, w / 2


# Split at all moving cusps, then grade both ends cubically. The analytic
# first derivative of each self term has an integrable endpoint logarithm.
def quadrature(s, t, n):
    x, w = rule(n)
    ts = np.tanh(t)
    cuts = np.unique(np.r_[-np.pi / 2, np.arcsin(ts[np.abs(ts) < s] / s), np.pi / 2])
    l = cuts[:-1]
    h = cuts[1:]
    d = (h - l) / 2
    u = np.r_[
        (l[:, None] + d[:, None] * x**3).ravel(),
        (h[:, None] - d[:, None] * x**3).ravel(),
    ]
    w = np.tile((d[:, None] * 3 * x * x * w / np.pi).ravel(), 2)
    T = np.arctanh(s * np.sin(u))
    centers = np.r_[np.repeat(l, n), np.repeat(h, n)]
    offsets = np.r_[(d[:, None] * x**3).ravel(), (-d[:, None] * x**3).ravel()]
    D = t[None, :] - T[:, None]
    for j in range(len(t)):
        if abs(ts[j]) < s:
            v = np.arcsin(ts[j] / s)
            du = (centers - v) + offsets
            dx = -2 * s * np.cos(v + du / 2) * np.sin(du / 2)
            D[:, j] = np.arctanh(dx / (1 - ts[j] * s * np.sin(u)))
    return T, w, D


def evaluate(s, z, n=48, with_value=False):
    t, l = z[:4], z[4:]
    T, w, D = quadrature(s, t, n)
    e = np.sign(D)
    d = np.abs(D)
    f = d.mean(axis=1) - np.log(np.cosh(T))
    fc = f - w @ f
    g = np.zeros(8)
    g[:4] = 0.5 * (w * fc) @ e
    # For smooth graded quadrature no nodes are on a break point.
    logs = np.log(-np.expm1(-2 * d))
    g[:4] += 0.25 * w @ (e * logs)
    if with_value:
        v = w @ (fc * fc) + w @ spence(-np.expm1(-2 * d)).sum(axis=1) / 8
    for j in range(4):
        for k in range(j):
            a = np.exp(-d[:, j] - d[:, k] + 1j * (l[j] - l[k]))
            L = np.log1p(-a)
            g[j] += 0.25 * w @ (L.real * e[:, j])
            g[k] += 0.25 * w @ (L.real * e[:, k])
            u = 0.25 * w @ L.imag
            g[4 + j] += u
            g[4 + k] -= u
            if with_value:
                v += w @ spence(1 - a).real / 4
    return (v, g) if with_value else g


# coordinates (b,tc,theta,chi) in Fix(sigma tau)
B = np.zeros((8, 4))
B[:2, 0] = [1, -1]
B[2:4, 1] = [1, -1]
B[4:6, 2] = [1, -1]
B[6:8, 3] = [1, -1]
base = np.array([0, 0, 0, 0, 0, 0, np.pi, np.pi])


def G(s, x, n=48, A=B):
    return A.T @ evaluate(s, base + A @ x, n)


def value(s, x, n=48, A=B):
    return evaluate(s, base + A @ x, n, True)[0]


def jac(fun, x, h=1e-5):
    return np.column_stack(
        [(fun(x + v) - fun(x - v)) / (2 * h) for v in np.eye(len(x)) * h]
    )


E = B / np.sqrt(2)
O = np.zeros((8, 3))
O[:2, 0] = O[2:4, 1] = 1 / np.sqrt(2)
O[4:, 2] = [0.5, 0.5, -0.5, -0.5]
basis = np.column_stack([E, O])
xguess = np.array([0.02288, 0.72044, 0.94904, -0.00437])


def investigate(n, h):
    def parent(s):
        out = root(lambda x: G(s, x, n), xguess, tol=1e-11)
        assert np.linalg.norm(out.fun, np.inf) < 2e-13
        return base + B @ out.x

    def H(s, z, A):
        mat = jac(lambda d: A.T @ evaluate(s, z + A @ d, n), np.zeros(A.shape[1]), h)
        return (mat + mat.T) / 2

    def eig(s):
        return np.linalg.eigvalsh(H(s, parent(s), O))

    s = brentq(lambda s: eig(s)[np.argmin(abs(eig(s)))], 0.1251, 0.1254, xtol=6e-15)
    z = parent(s)
    A = H(s, z, E)
    C = H(s, z, O)
    e, u = np.linalg.eigh(C)
    v = u[:, np.argmin(abs(e))]
    v *= np.sign(v[0])
    w = O @ v
    grad = lambda z: evaluate(s, z, n)
    g = (E.T @ (grad(z + h * w) + grad(z - h * w) - 2 * grad(z))) / (2 * h * h)

    def third(t):
        return (
            w
            @ (
                grad(z + 2 * t * w)
                - 2 * grad(z + t * w)
                + 2 * grad(z - t * w)
                - grad(z - 2 * t * w)
            )
            / (2 * t**3)
        )

    direct = third(h * 10) / 24
    corr = g @ np.linalg.solve(A, g) / 2
    qprime = (v @ (H(s + h, parent(s + h), O) - H(s - h, parent(s - h), O)) @ v) / (
        4 * h
    )
    print(
        "n,h",
        n,
        h,
        "s",
        s,
        "physical",
        B.T @ (z - base) / 2,
        "even eig",
        np.linalg.eigvalsh(A),
        "odd eig",
        e,
        "unit null (odd basis)",
        v,
        "g",
        g,
        "direct, corr, reduced",
        direct,
        corr,
        direct - corr,
        "eigenvalue slope",
        2 * qprime,
        "amplitude constant",
        np.sqrt(abs(qprime / (2 * (direct - corr)))),
        flush=True,
    )


def sample_children():
    """Fix signed mean equatorial ordinate, solve all seven gradient equations."""
    initial = np.array(
        [
            0.1252604063216,
            0.0228803625448,
            0.7204369972962,
            0.9490447787638,
            -0.00436796680987,
            -0.36115957173,
            0.04278407326,
        ]
    )
    physical_odd = O @ np.diag([np.sqrt(2), np.sqrt(2), 2.0])
    for y in [0.002, 0.001, 0.0005, -0.0005]:

        def point(z):
            return base + B @ z[1:5] + physical_odd @ np.array([y, y * z[5], y * z[6]])

        def residual(z):
            v = evaluate(z[0], point(z), 96)
            return np.r_[B.T @ v, (physical_odd.T @ v) / y]

        sol = root(residual, initial, tol=1e-11)
        assert np.max(abs(sol.fun)) < 2e-10
        s = sol.x[0]
        point8 = point(sol.x)
        H = jac(
            lambda q: basis.T @ evaluate(s, point8 + basis @ q, 96), np.zeros(7), 2e-6
        )
        ev = np.linalg.eigvalsh((H + H.T) / 2)
        print(
            "child y",
            y,
            "s-s*",
            s - initial[0],
            "abs(y)/sqrt(ds)",
            abs(y) / np.sqrt(s - initial[0]),
            "index",
            sum(ev < 0),
            "full gradient max",
            max(abs(evaluate(s, point8, 96))),
        )
        assert sum(ev < 0) == 2


if __name__ == "__main__":
    np.set_printoptions(precision=12)
    for n, h in [(64, 2e-5), (96, 1e-5), (128, 7.5e-6)]:
        investigate(n, h)
    sample_children()
