"""Floating point: the finite sum F_4 of mercator-limit.md for four cone points in the band, coded from the note.
Second differences of F_4 in each band phase and in s against the constants of the lemma, 13 and 820 for s <= 0.77
and 14 and 830 for s <= 0.779, the two bounds on the derivatives of the track ordinate that enter them, and the
smallest value of F_4 at four values of s, the inclination 50.2842 deg among them. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_four_band_077_check.py.

    uv run --locked python conformal/occupancy_gap_four_band_077_check.py > conformal/occupancy_gap_four_band_077_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks.occupancy_gap_three_band_check import phase

def F4(s, U, lam, N=4):
    """Var f_4 + sum_{n<=N} ||B_n||^2 / (8 n^2) - V_s(A_M), band points at the phases U and the longitudes lam."""
    ts = np.arctanh(s * np.sin(np.asarray(U)) * (1 - 1e-13)); T, w = phase(s, ts)
    f = sum(np.abs(T - t) for t in ts) / 4 - np.log(np.cosh(T)); total = w @ f**2 - (w @ f) ** 2
    for n in range(1, N + 1):
        B = sum(np.exp(1j * n * a) * np.exp(-n * np.abs(T - t)) for a, t in zip(lam, ts)); total += (w @ np.abs(B) ** 2) / (8 * n * n)
    return total - pt.mercator(s)

if __name__ == "__main__":
    rng = np.random.default_rng(20261209); sf = np.sin(np.radians(50.2842))
    print("1. derivatives of T = artanh(s sin U) in U on 20001 phases")
    for s in (0.72, 0.77, 0.779):
        U = np.linspace(-np.pi / 2, np.pi / 2, 20001); x = s * np.sin(U)
        d1 = s * np.cos(U) / (1 - x * x); d2 = s * np.sin(U) * (2 * s * s - 1 - x * x) / (1 - x * x) ** 2
        print(f"   s = {s}: largest |T'| {np.abs(d1).max():.4f} (bound {1 / (2 * np.sqrt(1 - s * s)):.4f}), largest |T''| {np.abs(d2).max():.4f} (bound {s**3 / (1 - s * s) ** 2:.4f})")
    print("2. second differences of F_4, step 1e-3, 300 random points for each range of s")
    h = 1e-3
    for lo, hi, consts in ((0.721, 0.769, "13 and 820"), (0.771, 0.778, "14 and 830")):
        top = [-9.0, -9.0]
        for k in range(300):
            s = rng.uniform(lo, hi); U = rng.uniform(-np.pi / 2 + h, np.pi / 2 - h, 4); lam = np.r_[0.0, rng.uniform(0, 2 * np.pi, 3)]
            if k % 3 == 0 and abs(U[0]) < 1.5: U[1] = U[0] + rng.uniform(-2 * h, 2 * h)
            if k % 5 == 0: U[2] = np.sign(U[2]) * (np.pi / 2 - h - rng.uniform(0, 0.02))
            g0 = F4(s, U, lam)
            for j in range(4):
                e = np.zeros(4); e[j] = h; top[0] = max(top[0], (F4(s, U + e, lam) + F4(s, U - e, lam) - 2 * g0) / h**2)
            top[1] = max(top[1], (F4(s + h, U, lam) + F4(s - h, U, lam) - 2 * g0) / h**2)
        print(f"   s in [{lo}, {hi}]: largest in a band phase {top[0]:.2f}, in s {top[1]:.2f} (constants {consts})")
    print("3. smallest value of F_4, 40 descents each")
    for name, s in (("s = 0.72", 0.72), ("s = 0.77", 0.77), (f"s = {sf:.8f}", sf), ("s = 0.779", 0.779)):
        best = (9.0, None)
        for _ in range(40):
            r = minimize(lambda z: F4(s, np.clip(z[:4], -1.5707, 1.5707), np.r_[0.0, z[4:]]), np.r_[rng.uniform(-1.5, 1.5, 4), rng.uniform(0, 2 * np.pi, 3)], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=8000))
            if r.fun < best[0]: best = (r.fun, r.x)
        z = best[1]; print(f"   {name}: {best[0]:+.6f} at xi {np.round(np.sin(np.clip(z[:4], -1.5707, 1.5707)), 3)}, longitudes {np.round(np.degrees(np.r_[0.0, z[4:]]) % 360, 1)}", flush=True)
