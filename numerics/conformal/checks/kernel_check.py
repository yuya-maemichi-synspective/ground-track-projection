"""Area-weighted covariance kernel of the spherical Green's function: numerical checks of the closed form.

G(p, a) = ln(2 - 2 p.a) / (4 pi) on the unit sphere, mu = normalized area, h(a.b) = Cov_mu[G(., a), G(., b)].

Closed form     h(t) = F(t) / (16 pi^2),  F(t) = Li2((1 + t) / 2) + 1 - pi^2 / 6
Legendre series F(t) = sum_{l >= 1} (2l + 1) / (l^2 (l + 1)^2) P_l(t)
Integral        F(t) = 1 + int_t^1 ln((1 - s) / 2) / (1 + s) ds
Li2(x) = sum_{n >= 1} x^n / n^2 = -int_0^x ln(1 - u) / u du;  scipy.special.spence(z) = Li2(1 - z).

No floor is applied to the argument of a logarithm anywhere in this file; quadrature nodes are generic and the
smallest argument met is printed.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import spence, eval_legendre

PI = np.pi
Li2 = lambda x: spence(1.0 - np.asarray(x, float))
F = lambda t: Li2((1.0 + np.asarray(t, float)) / 2.0) + 1.0 - PI**2 / 6.0
h = lambda t: F(t) / (16.0 * PI**2)

def F_series(t, L=200000):
    """Partial sum by the three-term recurrence; the neglected tail is at most 1 / (L + 1)^2 in absolute value."""
    p0, p1, s = 1.0, t, 0.0
    for l in range(1, L + 1):
        s += (2 * l + 1) / (l * l * (l + 1.0) ** 2) * p1
        p0, p1 = p1, ((2 * l + 1) * t * p1 - l * p0) / (l + 1)
    return s

def F_integral(t):
    if t >= 1: return 1.0
    f = lambda s: np.log((1 - s) / 2) / (1 + s) if s > -1 else -0.5      # limit at s = -1 is -1/2 (never evaluated by quad)
    return 1.0 + quad(f, t, 1, limit=400, epsabs=1e-13, epsrel=1e-13)[0]

# ---------------------------------------------------------------- sphere quadrature
def sphere_grid(nz=2000, nphi=4000, seed=1):
    """Equal-area midpoint nodes in (z, phi), then a fixed generic rotation so that no node sits on a point of interest."""
    z = (np.arange(nz) + 0.5) * 2.0 / nz - 1.0; phi = (np.arange(nphi) + 0.5) * 2 * PI / nphi
    Z, PH = np.meshgrid(z, phi, indexing="ij"); r = np.sqrt(1 - Z**2)
    P = np.stack([r * np.cos(PH), r * np.sin(PH), Z], -1).reshape(-1, 3)
    Q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    return P @ Q.T
def unit(lat, lon):
    la, lo = np.deg2rad(lat), np.deg2rad(lon); return np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
GRID = sphere_grid()
MINARG = [np.inf]
def logchord2(a):
    x = 2.0 - 2.0 * GRID @ a; MINARG[0] = min(MINARG[0], x.min()); return np.log(x)
def h_quadrature(t):
    a = unit(90, 0); b = unit(np.rad2deg(np.arcsin(t)) if abs(t) < 1 else 90 * np.sign(t), 0)
    ga, gb = logchord2(a) / (4 * PI), logchord2(b) / (4 * PI)
    return np.mean(ga * gb) - ga.mean() * gb.mean()

def sigma_kernel(A, w):
    """Dispersion of ln k under the area measure from the kernel: sigma^2 = sum_{j,l} w_j w_l h(A_j . A_l)."""
    T = np.clip(A @ A.T, -1, 1); return float(np.sqrt(w @ h(T) @ w))
def lnk_grid(A, w):
    return -sum(wj / (4 * PI) * logchord2(a) for a, wj in zip(A, w))
def sigma_quadrature(A, w): return float(lnk_grid(A, w).std())

if __name__ == "__main__":
    print("1. Legendre coefficients of ln(1 - t): int_{-1}^{1} ln(1 - t) P_l(t) dt against -2 / (l (l + 1))")
    for l in range(1, 7):
        v = quad(lambda t: np.log(1 - t) * eval_legendre(l, t), -1, 1, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
        print(f"   l={l}: {v:+.12f}   {-2 / (l * (l + 1)):+.12f}")
    m1 = quad(lambda t: np.log(2 - 2 * t) / 2, -1, 1, epsabs=1e-13, epsrel=1e-13)[0]
    m2 = quad(lambda t: np.log(2 - 2 * t) ** 2 / 2, -1, 1, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
    print(f"\n2. E_mu[ln(2 - 2 p.a)] = {m1:.12f}   ln 4 - 1 = {np.log(4) - 1:.12f}")
    print(f"   Var_mu[ln(2 - 2 p.a)] = {m2 - m1 * m1:.12f}   (expected 1, so h(1) = 1 / (16 pi^2) = {1 / (16 * PI**2):.12f})")

    print("\n3. F(t) = 16 pi^2 h(t): closed form / Legendre series (200000 terms, tail <= 2.5e-11) / integral / sphere quadrature (2000 x 4000 nodes)")
    for t in (-1.0, -1.0 / 3.0, 0.0, 1.0):
        print(f"   t={t:+.4f}: {float(F(t)):+.10f} / {F_series(t):+.10f} / {F_integral(t):+.10f} / {16 * PI**2 * h_quadrature(t):+.7f}")
    print(f"   exact values: F(1) = 1, F(-1) = 1 - pi^2/6 = {1 - PI**2 / 6:+.10f}, F(0) = 1 - pi^2/12 - ln^2(2)/2 = {1 - PI**2 / 12 - np.log(2)**2 / 2:+.10f}")

    print("\n4. properties")
    print(f"   mean: (1/2) int F dt = {quad(lambda t: float(F(t)) / 2, -1, 1, epsabs=1e-13, epsrel=1e-13)[0]:+.2e}")
    print("   Legendre coefficients of the closed form, (2l+1)/2 int F P_l dt, against (2l+1) / (l^2 (l+1)^2):")
    for l in range(0, 7):
        c = (2 * l + 1) / 2 * quad(lambda t: float(F(t)) * eval_legendre(l, t), -1, 1, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
        print(f"     l={l}: {c:+.10f}   {0.0 if l == 0 else (2 * l + 1) / (l * l * (l + 1) ** 2):+.10f}")
    rng = np.random.default_rng(0); ev = []
    for _ in range(200):
        X = rng.normal(size=(12, 3)); X /= np.linalg.norm(X, axis=1, keepdims=True); ev.append(np.linalg.eigvalsh(F(np.clip(X @ X.T, -1, 1))).min())
    print(f"   smallest eigenvalue of the Gram matrix F(x_i . x_j) over 200 random 12-point sets: {min(ev):+.3e}")
    from scipy.optimize import brentq
    t0 = brentq(lambda t: float(F(t)), -0.9, 0.9); print(f"   sign change of h at t0 = {t0:.6f} (angular separation {np.rad2deg(np.arccos(t0)):.3f} deg)")
    for t in (-1 + 1e-9, -0.5, 0.0, 0.5):
        d = (float(F(t + 1e-6)) - float(F(t - 1e-6))) / 2e-6 if t > -0.999 else (float(F(t + 1e-6)) - float(F(t))) / 1e-6
        print(f"   F'({t:+.2f}) = {d:.6f}   -ln((1 - t)/2) / (1 + t) = {(-np.log((1 - t) / 2) / (1 + t)) if t > -0.999 else 0.5:.6f}")

    print("\n5. p2 reference configurations (w_j = pi): closed form / kernel sum / sphere quadrature of std(ln k_A)")
    v = np.rad2deg(np.arcsin(1 / np.sqrt(3)))
    tet = np.array([unit(v, 0), unit(v, 180), unit(-v, 90), unit(-v, 270)]); pei = np.array([unit(0, 0), unit(0, 90), unit(0, 180), unit(0, 270)])
    w4 = np.full(4, PI)
    ex_t = np.sqrt(1 - PI**2 / 8 + 0.75 * float(Li2(1 / 3))); ex_p = np.sqrt(1 - PI**2 / 12 - np.log(2)**2 / 4)
    print(f"   regular tetrahedron: sqrt(1 - pi^2/8 + (3/4) Li2(1/3)) = {ex_t:.8f} / {sigma_kernel(tet, w4):.8f} / {sigma_quadrature(tet, w4):.6f}   report: 0.202")
    print(f"   Peirce:              sqrt(1 - pi^2/12 - ln^2(2)/4)      = {ex_p:.8f} / {sigma_kernel(pei, w4):.8f} / {sigma_quadrature(pei, w4):.6f}   report: 0.239")

    print("\n6. one placement per signature, weights w_j = 2 pi (1 - 1/e_j): kernel sum / sphere quadrature")
    N, S, E0 = unit(90, 0), unit(-90, 0), unit(0, 0)
    cases = {"p3 (3,3,3): equator, 120 deg apart": (np.array([unit(0, 0), unit(0, 120), unit(0, 240)]), [3, 3, 3]),
             "p4 (4,4,2): order 4 at the poles, order 2 on the equator": (np.array([N, S, E0]), [4, 4, 2]),
             "p6 (6,3,2): order 6 and 3 at the poles, order 2 on the equator": (np.array([N, S, E0]), [6, 3, 2])}
    for name, (A, e) in cases.items():
        w = 2 * PI * (1 - 1 / np.array(e, float)); print(f"   {name}: {sigma_kernel(A, w):.6f} / {sigma_quadrature(A, w):.6f}")
    print(f"   p3 closed form sqrt(1 - pi^2/9 + (2/3) Li2(1/4)) = {np.sqrt(1 - PI**2 / 9 + 2 / 3 * float(Li2(0.25))):.8f}")
    print(f"   p4 closed form sqrt(1 - (5/64) pi^2 - (3/16) ln^2 2)  = {np.sqrt(1 - 5 / 64 * PI**2 - 3 / 16 * np.log(2)**2):.8f}")
    print(f"   p6 closed form sqrt(1 - (67/864) pi^2 - (3/16) ln^2 2) = {np.sqrt(1 - 67 / 864 * PI**2 - 3 / 16 * np.log(2)**2):.8f}")
    al = lambda e: 1 - 1 / np.array(e, float)
    gen = lambda A, e: np.sqrt(1 - PI**2 / 6 + PI**2 / 24 * (al(e)**2).sum() + 0.5 * sum(al(e)[j] * al(e)[l] * float(Li2((1 + A[j] @ A[l]) / 2)) for j in range(len(e)) for l in range(j + 1, len(e))))
    print("   general formula 1 - pi^2/6 + (pi^2/24) sum alpha_j^2 + (1/2) sum_{j<l} alpha_j alpha_l Li2((1 + A_j.A_l)/2): " + ", ".join(f"{gen(A, e):.8f}" for A, e in cases.values()))

    print("\n7. four-point configurations: sum over pairs of F against the tetrahedron value 6 F(-1/3)")
    best = np.inf
    for _ in range(200000 // 1000):
        X = rng.normal(size=(1000, 4, 3)); X /= np.linalg.norm(X, axis=2, keepdims=True)
        T = np.einsum("nik,njk->nij", X, X); iu = np.triu_indices(4, 1); best = min(best, F(np.clip(T[:, iu[0], iu[1]], -1, 1)).sum(1).min())
    print(f"   smallest pair sum over 200000 random configurations: {best:.6f}   6 F(-1/3) = {6 * float(F(-1 / 3)):.6f}")

    print(f"\nsmallest argument of a logarithm met in the sphere quadratures: {MINARG[0]:.3e}")
