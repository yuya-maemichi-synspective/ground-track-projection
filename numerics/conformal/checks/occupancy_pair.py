"""Dependence of the occupancy kernel on the longitude difference of two cone points.

K(a, b) = zonal term + E[Phi_R(theta)],  Phi_R(theta) = 2 Re Li2(R exp(i theta)),  R = r_a r_b = exp(-|T - t_a| - |T - t_b|),
theta the longitude difference, T the Mercator ordinate of the orbit.  With Q = (1 - R)^2 + 4 R sin^2(theta / 2):

    Phi'   = -2 atan2(R sin(theta), 1 - R cos(theta))
    Phi''  = 2 R (R - cos(theta)) / Q
    Phi''' = 2 R (1 - R^2) sin(theta) / Q^2

and in c = cos(theta), F_R(c) = Phi_R(arccos c):  d^n F_R / dc^n = 2^n (n - 1)! int_0^R r^(n - 1) / (1 - 2 r c + r^2)^n dr.
Expectations use the quadrature of occupancy_kernel.py (phase variable, split at the cone-point latitudes).
"""
import numpy as np
from scipy.integrate import quad
from numerics.conformal.checks.occupancy_kernel import _integrate, zonal, li2

PI = np.pi


def phi(R, th, order=0):
    """Phi_R and its first three derivatives in theta"""
    R = np.asarray(R, float); c, s = np.cos(th), np.sin(th); Q = (1 - R) ** 2 + 4 * R * np.sin(th / 2) ** 2
    if order == 0: return 2 * li2(R * np.exp(1j * th)).real
    if order == 1: return -2 * np.arctan2(R * s, 1 - R * c)
    if order == 2: return 2 * R * (R - c) / Q
    if order == 3: return 2 * R * (1 - R * R) * s / Q**2
    raise ValueError(order)


def expect(fn, lat_a, lat_b, inc_deg, tol=1e-12, extra=()):
    """E[fn(R)] under the occupancy measure, for cone points at latitudes lat_a, lat_b in degrees; fn may return a list.
    extra: further values of x = sin(latitude) at which to split the integral."""
    ya, yb = np.sin(np.deg2rad(lat_a)), np.sin(np.deg2rad(lat_b))
    def f(omx, opx):
        return fn(zonal(omx, opx, ya)[1] * zonal(omx, opx, yb)[1])
    return _integrate(f, "occupancy", inc_deg, [ya, yb, *extra], tol)


def k_theta(lat_a, lat_b, inc_deg, th, orders=(0, 1, 2, 3), **kw):
    """Azimuthal term of K and its derivatives in the longitude difference th (radians)"""
    return expect(lambda R: [float(phi(R, th, n)) for n in orders], lat_a, lat_b, inc_deg, **kw)


def f_c_derivative(R, c, n):
    """n-th derivative of F_R in c = cos(theta), n >= 1, from the radial integral"""
    fact = float(np.prod(range(1, n))) if n > 1 else 1.0
    return 2.0**n * fact * quad(lambda r: r ** (n - 1) / (1 - 2 * r * c + r * r) ** n, 0.0, R, epsabs=1e-13, epsrel=1e-13)[0]


def density(lat, inc_deg):
    """h_i(t): density of T = artanh(s sin U) at the Mercator ordinate of latitude lat"""
    s, y = np.sin(np.deg2rad(inc_deg)), np.sin(np.deg2rad(lat)); return (1 - y * y) / (PI * np.sqrt(s * s - y * y))
