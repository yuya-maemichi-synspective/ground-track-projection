"""Area statistics of cone-point configurations, and the dispersion of Mercator under occupancy measures.

1. sigma_mu_area(k) and CV_area(k) for one placement per tiling signature.
   ln k_A(p) = -sum_j (alpha_j / 2) ln(2 - 2 p.A_j),  alpha_j = 1 - 1/e_j.
   Moments of k are integrated exactly at the singularities: around each cone point a cap of chordal radius RHO is
   integrated in polar coordinates (c, phi), dA = c dc dphi, with c = s^(e/2), which makes the integrand of k^2
   bounded; the rest of the sphere uses an equal-area midpoint grid.
   A plain midpoint grid is printed next to it: its error in E[k^2] decays only as (cell size)^(2/e).
2. The earlier stereographic expressions for the p3, p4 and p6 placements equal the closed form up to a constant.
3. Mercator, k = sec(lat): dispersion of ln k under the occupancy measure of inclination i; at i = 90 degrees
   ln k = -ln|cos u| with u uniform, standard deviation pi / (2 sqrt 3).
"""
import numpy as np
from scipy.integrate import quad
from numerics.conformal.checks.kernel_check import unit, sigma_kernel, PI

RHO = 0.5

def lnk(P, A, alpha): return -sum(a / 2 * np.log(2 - 2 * P @ Aj) for Aj, a in zip(A, alpha))

def midgrid(nz, nphi):
    z = (np.arange(nz) + 0.5) * 2.0 / nz - 1.0; phi = (np.arange(nphi) + 0.37) * 2 * PI / nphi
    Z, PH = np.meshgrid(z, phi, indexing="ij"); r = np.sqrt(1 - Z**2)
    return np.stack([r * np.cos(PH), r * np.sin(PH), Z], -1).reshape(-1, 3)

def moments(A, e, nz=1500, nphi=3000, ns=200, nf=512):
    """E[k], E[k^2] under normalized area, singularities integrated in adapted polar coordinates."""
    alpha = 1 - 1 / np.array(e, float); m = np.zeros(2)
    P = midgrid(nz, nphi); out = np.all(2 - 2 * P @ A.T > RHO**2, axis=1); L = lnk(P[out], A, alpha)
    m += np.array([np.exp(L).sum(), np.exp(2 * L).sum()]) / len(P)
    x, wx = np.polynomial.legendre.leggauss(ns); phi = (np.arange(nf) + 0.5) * 2 * PI / nf
    for j, (Aj, ej) in enumerate(zip(A, e)):
        q = ej / 2.0; smax = RHO ** (1 / q); s = (x + 1) / 2 * smax; ws = wx / 2 * smax; c = s**q
        e1 = np.cross(Aj, [0.31, 0.52, 0.79]); e1 /= np.linalg.norm(e1); e2 = np.cross(Aj, e1)
        C, PH = np.meshgrid(c, phi, indexing="ij")
        Pc = ((1 - C**2 / 2)[..., None] * Aj + (C * np.sqrt(1 - C**2 / 4))[..., None] * (np.cos(PH)[..., None] * e1 + np.sin(PH)[..., None] * e2)).reshape(-1, 3)
        # own singular factor from the exact chord c (2 - 2 p.A_j = c^2); the other factors are smooth on the cap
        others = [(A[l], alpha[l]) for l in range(len(A)) if l != j]
        Lc = (-(1 - 1 / ej) * np.log(C) - sum(al / 2 * np.log(2 - 2 * Pc @ Al) for Al, al in others).reshape(ns, nf))
        jac = np.log(q) + (2 * q - 1) * np.log(s)                                                   # c dc = q s^(2q-1) ds
        for i, p in enumerate((1, 2)):
            m[i] += (ws[:, None] * np.exp(p * Lc + jac[:, None])).sum() * (2 * PI / nf) / (4 * PI)
    return m

def cv_plain(A, e, nz, nphi):
    k = np.exp(lnk(midgrid(nz, nphi), A, 1 - 1 / np.array(e, float))); return k.std() / k.mean()

if __name__ == "__main__":
    v = np.rad2deg(np.arcsin(1 / np.sqrt(3))); N, S, E0 = unit(90, 0), unit(-90, 0), unit(0, 0)
    cases = {"p2 Peirce": (np.array([unit(0, 0), unit(0, 90), unit(0, 180), unit(0, 270)]), [2, 2, 2, 2]),
             "p2 Lee (regular tetrahedron)": (np.array([unit(v, 0), unit(v, 180), unit(-v, 90), unit(-v, 270)]), [2, 2, 2, 2]),
             "p3 equator, 120 deg apart": (np.array([unit(0, 0), unit(0, 120), unit(0, 240)]), [3, 3, 3]),
             "p4 order 4 at poles, order 2 on equator": (np.array([N, S, E0]), [4, 4, 2]),
             "p6 order 6 at N, 3 at S, 2 on equator": (np.array([N, S, E0]), [6, 3, 2])}
    print("1. sigma_mu_area (kernel) | CV_area, singularity-adapted | CV_area, same with half the nodes | CV_area on plain midpoint grids 360x720, 720x1440, 1440x2880")
    for name, (A, e) in cases.items():
        w = 2 * PI * (1 - 1 / np.array(e, float)); m = moments(A, e); m2 = moments(A, e, 750, 1500, 100, 256)
        cv = np.sqrt(m[1] / m[0]**2 - 1); cv2 = np.sqrt(m2[1] / m2[0]**2 - 1)
        print(f"   {name:40s} {sigma_kernel(A, w):.4f} | {cv:.4f} | {cv2:.4f} | " + "  ".join(f"{cv_plain(A, e, n, 2 * n):.4f}" for n in (360, 720, 1440)), flush=True)

    print("\n2. stereographic expressions against the closed form: spread of the difference of ln k over 20000 random points")
    rng = np.random.default_rng(3); P = rng.normal(size=(20000, 3)); P /= np.linalg.norm(P, axis=1, keepdims=True)
    theta = np.arccos(P[:, 2]); zeta = np.tan(theta / 2) * np.exp(1j * np.arctan2(P[:, 1], P[:, 0]))
    old = {"p3 equator, 120 deg apart": np.abs(1 - zeta**3) ** (-2 / 3) / (1 + np.cos(theta)),
           "p4 order 4 at poles, order 2 on equator": np.abs(zeta) ** (-3 / 4) * np.abs(1 - zeta) ** (-1 / 2) / (1 + np.cos(theta)),
           "p6 order 6 at N, 3 at S, 2 on equator": np.abs(zeta) ** (-5 / 6) * np.abs(1 - zeta) ** (-1 / 2) / (1 + np.cos(theta))}
    for name, k_old in old.items():
        A, e = cases[name]; d = np.log(k_old) - lnk(P, A, 1 - 1 / np.array(e, float)); print(f"   {name:40s} max - min = {d.max() - d.min():.2e}")

    print("\n3. Mercator under the occupancy measure: std of ln sec(lat), sin(lat) = sin(i) sin(u), u uniform")
    for inc in (30, 45, 65, 75, 82.6, 87, 89, 89.9, 90):
        si2 = np.sin(np.deg2rad(inc)) ** 2
        f = lambda u: -0.5 * np.log(1 - si2 * np.sin(u) ** 2) if inc < 90 else -np.log(np.cos(u))
        m1 = quad(f, 0, PI / 2, limit=400, epsabs=1e-12, epsrel=1e-12)[0] / (PI / 2); m2 = quad(lambda u: f(u) ** 2, 0, PI / 2, limit=400, epsabs=1e-12, epsrel=1e-12)[0] / (PI / 2)
        print(f"   i = {inc:5}: {np.sqrt(m2 - m1 * m1):.4f}")
    print(f"   pi / (2 sqrt 3) = {PI / (2 * np.sqrt(3)):.4f}")
