"""Covariance kernel of the spherical Green's function under an axisymmetric probability measure, by Fourier
reduction in longitude.

Unit sphere, axis z.  A point p has x = p.z and longitude lam; a cone point a has y = a.z and longitude lam_a.
L_a(p) = ln(2 - 2 p.a) = 4 pi G(p, a).  With M = max(x, y), m = min(x, y),

    C_a(x) = (1 + M)(1 - m),        r_a(x) = sqrt((1 - M)(1 + m) / ((1 + M)(1 - m)))   (r_a = 0 at a polar cone point),
    L_a = ln C_a - 2 sum_{n >= 1} r_a^n cos(n (lam - lam_a)) / n.

For d mu = d rho(x) d lam / (2 pi):

    K(a, b) = 16 pi^2 Cov_mu[G(., a), G(., b)]
            = Cov_rho[ln C_a, ln C_b] + 2 E_rho[ Re Li2(r_a r_b exp(i (lam_a - lam_b))) ].

Occupancy measure of a circular orbit of inclination i: x = sin(i) sin(u), u uniform; integrals are taken over
u in [-pi/2, pi/2] with weight du / pi and split where x crosses a cone-point latitude.  Area measure: d rho = dx / 2,
integrated with x = sin(u).
Li2(z) = sum z^n / n^2 on the closed unit disk; scipy.special.spence(1 - z) = Li2(z), also for complex z.
"""
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import spence

PI = np.pi
def li2(z): return spence(1.0 - np.asarray(z, dtype=complex))

def unit(lat, lon):
    la, lo = np.deg2rad(lat), np.deg2rad(lon); return np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])

def zonal(omx, opx, y):
    """ln C_a and r_a at a point with 1 - x = omx and 1 + x = opx, for a cone point with a.z = y.
    The branch is chosen by comparing 1 - x with 1 - y, so a rounded x never coincides with a polar cone point."""
    omy, opy = 1.0 - y, 1.0 + y
    if omx <= omy: C, num = opx * omy, omx * opy          # x >= y
    else:          C, num = opy * omx, omy * opx          # x <  y
    return np.log(C), np.sqrt(num / C)

def _integrate(f, kind, inc_deg, ys, tol):
    """Integral of f(1 - x, 1 + x) against rho, with x = s sin(u), u in [-pi/2, pi/2]: occupancy has s = sin(i) and
    density 1/pi in u; area has s = 1 and density cos(u)/2.
    Each half of the u-interval is integrated in v, the distance in u from its end at |x| = s, so that points
    arbitrarily close to a pole stay distinct from it:
        upper half  x =  s cos(v):  1 - x = (1 - s) + 2 s sin^2(v/2),  1 + x = (1 - s) + 2 s cos^2(v/2),
        lower half  x = -s cos(v):  1 - x and 1 + x exchanged,         v in (0, pi/2]."""
    s = 1.0 if kind == "area" else abs(np.sin(np.deg2rad(inc_deg)))
    if s < 1e-15: return np.asarray(f(1.0, 1.0), float)                                         # rho = delta_0
    dens = (lambda v: np.sin(v) / 2) if kind == "area" else (lambda v: 1 / PI)
    near = lambda v: (1 - s) + 2 * s * np.sin(v / 2) ** 2
    far = lambda v: (1 - s) + 2 * s * np.cos(v / 2) ** 2
    total = 0.0
    for sign in (+1, -1):
        g = (lambda v: dens(v) * np.asarray(f(near(v), far(v)), float)) if sign > 0 else (lambda v: dens(v) * np.asarray(f(far(v), near(v)), float))
        pts = sorted({float(np.arccos(sign * y / s)) for y in ys if 0 < sign * y < s})
        val, err = quad_vec(g, 0.0, PI / 2, points=pts or None, epsabs=tol, epsrel=tol, limit=4000)
        total = total + val
    return total

def kernel(a, b, kind="occupancy", inc_deg=None, tol=1e-12):
    """K(a, b) = 16 pi^2 H(a, b); returns (K, zonal part, azimuthal part)."""
    ya, yb = float(a[2]), float(b[2]); dlam = np.arctan2(a[1], a[0]) - np.arctan2(b[1], b[0])
    def f(omx, opx):
        ca, ra = zonal(omx, opx, ya); cb, rb = zonal(omx, opx, yb)
        return [ca, cb, ca * cb, 2 * li2(ra * rb * np.exp(1j * dlam)).real]
    ea, eb, eab, az = _integrate(f, kind, inc_deg, [ya, yb], tol)
    return eab - ea * eb + az, eab - ea * eb, az

def sigma(A, alpha, kind="occupancy", inc_deg=None, tol=1e-12):
    """Dispersion of ln k_A = -sum_j (alpha_j / 2) L_{A_j}: sqrt(Var_rho[zonal mean] + E_rho[azimuthal variance])."""
    A = np.asarray(A, float); alpha = np.asarray(alpha, float); ys = A[:, 2]; lam = np.arctan2(A[:, 1], A[:, 0])
    ph = np.exp(1j * (lam[:, None] - lam[None, :])); W = np.outer(alpha, alpha) / 4
    def f(omx, opx):
        z = [zonal(omx, opx, y) for y in ys]; lc = np.array([q[0] for q in z]); r = np.array([q[1] for q in z])
        mean = -(alpha / 2) @ lc
        return [mean, mean * mean, (W * 2 * li2(np.outer(r, r) * ph).real).sum()]
    e1, e2, az = _integrate(f, kind, inc_deg, list(ys), tol)
    return float(np.sqrt(max(e2 - e1 * e1 + az, 0.0)))        # a variance; rounding can leave it at -1e-17
