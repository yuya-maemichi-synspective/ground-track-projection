"""Floating point: statistics of the conformal scale factor k under the area measure of the sphere, for report.md,
sections 4.2 and 4.3: sigma_mu_area(k), the standard deviation of ln k; CV_area(k); and the 5 %, 50 % and 95 %
quantiles of k under the area measure, divided by the 5 % quantile.

Closed forms, sampled at the midpoints of an equal-area grid (uniform in sin(latitude) and in longitude):
  Mercator                      k = sec(phi), by quadrature; the second moment of k diverges on the whole sphere
  four cone points A_j of weight 1/2 (Peirce: on the equator, 90 deg apart; Lee: a regular tetrahedron)
                                k proportional to prod_j (1 - A_j . x)^(-1/4)
  pole-centred regular n-gon    k proportional to |1 - zeta^n|^(-1/2) / (1 + cos(theta)), zeta the stereographic
                                coordinate from the central pole, theta the angular distance from it
Maps of PROJ (August, Lagrange, Adams world in a square I and II): k from a difference of the forward map along the
meridian on a grid of latitude and longitude, weighted by cos(latitude), at two resolutions.
k is square-integrable at a cone point of weight 1/2 but its square has a singularity of order 1/r there, so the
second moment converges slowly on a grid; both resolutions are printed. Quantiles and ln k do not have the problem.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/scale_factor_statistics_check.py.

    uv run --locked python conformal/checks/scale_factor_statistics_check.py > conformal/checks/scale_factor_statistics_check.log
"""
import numpy as np
from scipy.integrate import quad

from numerics.conformal.conformal import Conformal


def statistics(k, w):
    k = k.ravel(); w = np.broadcast_to(w, k.shape).ravel() if w.size == 1 else w.ravel()
    w = w / w.sum(); ln = np.log(k); m = (w * ln).sum(); sig = np.sqrt((w * (ln - m) ** 2).sum())
    mean = (w * k).sum(); cv = np.sqrt((w * (k - mean) ** 2).sum()) / mean
    order = np.argsort(k); c = np.cumsum(w[order]); q = np.interp([0.05, 0.5, 0.95], c, k[order])
    return sig, cv, q / q[0]


def equal_area(n):
    z = (np.arange(n) + 0.5) * (2.0 / n) - 1.0; lam = (np.arange(2 * n) + 0.5) * (np.pi / n)
    return np.meshgrid(z, lam, indexing="ij")


def cone_points(points, n):
    z, lam = equal_area(n); r = np.sqrt(1 - z * z); k = np.ones_like(z)
    for a in points:
        k *= (1 - (a[0] * r * np.cos(lam) + a[1] * r * np.sin(lam) + a[2] * z)) ** -0.25
    return k


def polygon(sides, n):
    z, lam = equal_area(n); zeta = np.sqrt((1 - z) / (1 + z)) * np.exp(1j * lam)  # cos(theta) = z
    return np.abs(1 - zeta**sides) ** -0.5 / (1 + z)


def proj_map(name, step):
    lat = np.arange(-90 + step / 2, 90, step); lon = np.arange(-180 + step / 2, 180, step)
    la, lo = np.meshgrid(lat, lon, indexing="ij"); p = Conformal(name); h = 1e-4
    x0, y0 = p.forward(la - h, lo); x1, y1 = p.forward(la + h, lo)
    k = np.hypot(x1 - x0, y1 - y0) / np.deg2rad(2 * h); w = np.cos(np.deg2rad(la)); ok = np.isfinite(k) & (k > 0) & (k < 1e8)
    return k[ok], w[ok]


def line(name, sig, cv, q):
    print(f"   {name:34s} sigma_mu_area {sig:.3f}  CV_area {cv:.3f}  quantiles {q[0]:.2f} / {q[1]:.2f} / {q[2]:.2f}", flush=True)


if __name__ == "__main__":
    one = np.ones(1)
    eq = [(np.cos(a), np.sin(a), 0.0) for a in np.radians([0, 90, 180, 270])]
    s = np.sqrt(1 / 3); tet = [(s, s, s), (s, -s, -s), (-s, s, -s), (-s, -s, s)]
    print("report.md, section 6.1")
    for n in (2000, 4000):
        print(f"  closed forms, equal-area grid {n} x {2 * n}")
        line("Lee conformal tetrahedral", *statistics(cone_points(tet, n), one))
        line("Peirce quincuncial", *statistics(cone_points(eq, n), one))
    print("  Mercator, by quadrature in z = sin(phi)")
    for label, top in (("whole sphere", 1.0), ("latitudes below 85 deg", np.sin(np.radians(85.0)))):
        mom = lambda f, top=top: quad(f, 0, top, limit=200)[0] / top
        m = mom(lambda z: -0.5 * np.log1p(-z * z)); sig = np.sqrt(mom(lambda z: (0.5 * np.log1p(-z * z)) ** 2) - m * m)
        cv = np.sqrt(mom(lambda z: 1 / (1 - z * z)) / mom(lambda z: 1 / np.sqrt(1 - z * z)) ** 2 - 1) if top < 1 else float("inf")
        q = 1 / np.sqrt(1 - (np.array([0.05, 0.5, 0.95]) * top) ** 2)
        line("Mercator, " + label, sig, cv, q / q[0])
    for step in (0.5, 0.25):
        print(f"  PROJ, grid of {step} deg")
        for name, label in (("august", "August epicycloidal"), ("lagrange", "Lagrange"), ("adams_ws1", "Adams world-in-a-square I"),
                            ("adams_ws2", "Adams world-in-a-square II"), ("peirce_q_square", "Peirce quincuncial, PROJ")):
            k, w = proj_map(name, step); sig, cv, q = statistics(k, w)
            line(label, sig, cv, q)
    print("report.md, section 6.2, pole-centred regular n-gon")
    for n in (2000, 4000):
        print(f"  equal-area grid {n} x {2 * n}")
        for sides in (3, 4, 5, 6, 8):
            sig, cv, q = statistics(polygon(sides, n), one)
            print(f"   n = {sides}: sigma_mu_area {sig:.3f}  CV_area {cv:.3f}  k_p95 / k_p5 {q[2]:.2f}", flush=True)
