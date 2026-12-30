"""Second variation of the p2 configuration variance at the square on the equator.

Four cone points of weight 1/2; configuration variance V_s(A) = (1/16) sum_{j,l} K_s(A_j, A_l) = sigma^2.  Coordinates:
Mercator ordinate t_j and longitude lam_j of each point.  At the square t_j = 0, lam_j = j pi / 2, with Z = |sin U|,
s = sin(iota), h0 = 1 / (pi s):

    M = E ln(1 + s Z),   A = E[2 s Z / (1 + s^2 Z^2)],   B = 2 s / pi,
    Lambda = -2 + (2 ln(16 s) - 4 M) / (pi s) + B        second derivative of the variance along (t, -t, t, -t)

Hessian blocks (the mixed latitude-longitude block vanishes), both circulant:
    latitude:  eigenvalues (Lambda + 2A)/4 [1,1,1,1], (Lambda + A - B)/4 [1,0,-1,0] and [0,1,0,-1], Lambda/4 [1,-1,1,-1]
    longitude: eigenvalues 0 [1,1,1,1], (2 - A - B)/4 [1,0,-1,0] and [0,1,0,-1], (1 - A)/2 [1,-1,1,-1]
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from numerics.conformal.checks.occupancy_kernel import sigma, _integrate, zonal

PI = np.pi


def _avg(f): return 2 / PI * quad(lambda u: f(np.sin(u)), 0.0, PI / 2, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
def M(s): return _avg(lambda z: np.log1p(s * z))
def A(s): return _avg(lambda z: 2 * s * z / (1 + s * s * z * z))
def B(s): return 2 * s / PI
def Lam(s): return -2 + (2 * np.log(16 * s) - 4 * M(s)) / (PI * s) + B(s)
def J(s): return 2 * np.log(16 * s) - 4 * M(s) - 2 * PI * s + 2 * s * s                    # pi s Lambda


def modes(s):
    """Eigenvalues of the Hessian at the square: latitude (common, tilt x2, alternating), longitude (rotation, mode 1 x2, mode 2)"""
    L, a, b = Lam(s), A(s), B(s)
    return {"lat common": (L + 2 * a) / 4, "lat tilt": (L + a - b) / 4, "lat alternating": L / 4, "lon rotation": 0.0, "lon mode 1": (2 - a - b) / 4, "lon mode 2": (1 - a) / 2}


def roots(f, lo=1e-3, hi=1.0, n=1000):
    x = np.linspace(lo, hi, n + 1); v = [f(t) for t in x]
    return [brentq(f, x[k], x[k + 1], xtol=1e-15) for k in range(n) if v[k] * v[k + 1] < 0]


def points(t, lam):
    """Unit vectors of cone points with Mercator ordinates t and longitudes lam (radians)"""
    y = np.tanh(np.asarray(t, float)); c = np.sqrt(1 - y * y); lam = np.asarray(lam, float)
    return np.stack([c * np.cos(lam), c * np.sin(lam), y], axis=1)


def variance(t, lam, inc_deg, tol=1e-13):
    """Configuration variance sigma^2 of the p2 configuration with the given coordinates"""
    return sigma(points(t, lam), [0.5] * 4, inc_deg=inc_deg, tol=tol) ** 2


def family(t, inc_deg):
    """The two-ring family (t, 0), (-t, pi/2), (t, pi), (-t, 3 pi/2)"""
    return variance([t, -t, t, -t], [0.0, PI / 2, PI, 3 * PI / 2], inc_deg)


def k12(lat_a, lat_b, theta, inc_deg, tol=1e-12):
    """Mixed derivative of K in the two Mercator ordinates: E[eps_a eps_b P_R(theta)] - m_a m_b, latitudes in degrees"""
    ya, yb = np.sin(np.deg2rad(lat_a)), np.sin(np.deg2rad(lat_b))
    def f(omx, opx):
        ea, eb = np.sign(omx - (1 - ya)), np.sign(omx - (1 - yb)); R = zonal(omx, opx, ya)[1] * zonal(omx, opx, yb)[1]
        return [ea, eb, ea * eb * (1 - R * R) / ((1 - R) ** 2 + 4 * R * np.sin(theta / 2) ** 2)]
    ma, mb, p = _integrate(f, "occupancy", inc_deg, [ya, yb], tol)
    return p - ma * mb


# Fourth variation along the two-ring family, F_s(t) = F_s(0) + Lambda t^2 / 2 + Gamma t^4 / 24 + O(t^6):
#   Gamma = -24 h0^2 + 22 h0 + h2 (2 ln(16 s) - 4 - 4 M) - 4 s / pi + 8 s^3 / (3 pi),  h0 = 1 / (pi s),  h2 = h0 (1 / s^2 - 2).
# Parts: zonal -24 h0^2 - 4 h0 - 4 M h2; diagonal azimuthal 2 h2 (ln(4 s) - 2); opposite pair on a ring
# 2 h2 ln 2 + 2 h0 - 2 E[|X| (1 - X^2)]; pairs across the rings 24 h0 + 2 h2 ln 2.

def gamma_parts(s):
    h0 = 1 / (PI * s); h2 = h0 * (1 / s**2 - 2); m = M(s)
    return {"zonal": -24 * h0**2 - 4 * h0 - 4 * m * h2, "diagonal azimuthal": 2 * h2 * (np.log(4 * s) - 2),
            "opposite pair": 2 * h2 * np.log(2) + 2 * h0 - 2 * (2 * s / PI - 4 * s**3 / (3 * PI)), "across rings": 24 * h0 + 2 * h2 * np.log(2)}


def Gam(s):
    h0 = 1 / (PI * s); h2 = h0 * (1 / s**2 - 2)
    return -24 * h0**2 + 22 * h0 + h2 * (2 * np.log(16 * s) - 4 - 4 * M(s)) - 4 * s / PI + 8 * s**3 / (3 * PI)


def gamma_critical(s):
    """Gamma at a zero of Lambda, where 2 ln(16 s) - 4 M = 2 pi s - 2 s^2"""
    h0 = 1 / (PI * s); h2 = h0 * (1 / s**2 - 2)
    return -24 * h0**2 + 22 * h0 + h2 * (2 * PI * s - 2 * s * s - 4) - 4 * s / PI + 8 * s**3 / (3 * PI)


def lam_prime_iota(s, h=1e-6):
    """d Lambda / d iota, per radian, by central difference"""
    i = np.arcsin(s); return (Lam(np.sin(i + h)) - Lam(np.sin(i - h))) / (2 * h)
