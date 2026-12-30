"""Checks of the two-ring variance outside the band and of its first variation next to the turning latitude for
near-polar orbits (occupancy_tworing_polar.py, occupancy_tworing.py).

1. Outside the band: F_s(t) - V_s(A_M) against the series (1/4) sum_n exp(-4 n t) [E cosh(4 n T) + (-1)^n] / n^2,
   V_s(A_M) = Li2(tan^4(iota/2)) / 2 the variance of Mercator; F_s(beta) - V_s(A_M); V_s(A_M) for small s against s^4 / 32.
2. The scaled first variation G / c of occupancy_tworing_polar.py against occupancy_tworing.py.
3. Its three parts at t = beta - a / beta^2 against the limits 8 sqrt(a), -2 pi (sqrt 2 - 1) and 0.
4. The stationary point next to the turning latitude: a = beta^2 (beta - t) against pi^2 (sqrt 2 - 1)^2 / 16.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_tworing_polar_check.py.
"""
import numpy as np
import mpmath as mp
from numerics.conformal.checks import occupancy_tworing as tw
from numerics.conformal.checks.occupancy_tworing_polar import slope_scaled, layer_root, A_STAR

f = lambda x, n=9: mp.nstr(x, n)

if __name__ == "__main__":
    print("1. outside the band: gap F_s(t) - V_s(A_M) against its series, 40 terms")
    for inc in (20.0, 45.0, 60.0, 82.6):
        s = np.sin(np.deg2rad(inc)); beta = np.arctanh(s); em = tw.mercator_variance(s)[1]
        ch = [tw._expect([lambda T, X, n=n: np.cosh(4 * n * T)], s, 50.0)[0] for n in range(1, 41)]
        row = []
        for dt in (0.0, 0.2, 1.0):
            t = beta + dt; ser = 0.25 * sum(np.exp(-4 * n * t) * (ch[n - 1] + (-1) ** n) / n**2 for n in range(1, 41)); gap = tw.two_ring_variance(s, t)[0] - em
            row.append(f"t = beta + {dt}: gap {gap:.3e}, series {ser:.3e}, relative difference {abs(gap - ser) / gap:.1e}")
        t = beta + 3.0; lead = 0.25 * (ch[0] - 1) * np.exp(-4 * t)
        print(f"   iota = {inc}: " + "; ".join(row) + f"; smallest coefficient E cosh(4 n T) + (-1)^n, n <= 40: {min(ch[n - 1] + (-1) ** n for n in range(1, 41)):.4f}; gap at beta + 3 over its leading term {(tw.two_ring_variance(s, t)[0] - em) / lead:.6f}")
    for sv in (0.05, 0.02, 0.01): print(f"   s = {sv}: V_s(A_M) / (s^4 / 32) = {tw.mercator_variance(sv)[1] / (sv**4 / 32):.6f}")
    print(f"   V_1(A_M): {tw.mercator_variance(1.0)[1]:.12f}, pi^2/12 = {np.pi**2 / 12:.12f}; V_s(A_M) increasing on s = 0.01 ... 1: {all(np.diff([tw.mercator_variance(x)[1] for x in np.linspace(0.01, 1.0, 100)]) > 0)}")

    print("\n2. scaled first variation G / c: 30-digit evaluation in the distance from the turning latitude against the phase quadrature")
    for inc in (60.0, 85.0, 89.0):
        s = np.sin(np.deg2rad(inc)); beta = np.arctanh(s); c = np.sqrt(1 - s * s) / (np.pi * np.sqrt(2 * s))
        print(f"   iota = {inc}, beta = {beta:.6f}: " + "; ".join(f"delta = {d}: {f(slope_scaled(beta, d)[0], 12)} against {tw.slope(s, beta - d) / c:.11f}" for d in (0.0, 0.01, 0.1)))

    print(f"\n3. parts of G / c at t = beta - a / beta^2; limits: zonal 8 sqrt(a), same-ring {f(-2 * mp.pi * (mp.sqrt(2) - 1), 12)}, cross-ring 0")
    lim = -2 * mp.pi * (mp.sqrt(2) - 1); BETAS = (3, 5, 10, 20, 50, 100, 1000, 10000)
    for be in BETAS:
        be = mp.mpf(be); row = []
        for a in ("0", "0.02", str(mp.nstr(A_STAR, 15)), "0.5", "2"):
            tot, zo, sa, cr = slope_scaled(be, mp.mpf(a) / be**2)
            row.append(f"a = {mp.nstr(mp.mpf(a), 5)}: zonal / (8 sqrt a) = {f(zo / (8 * mp.sqrt(mp.mpf(a))), 6) if a != '0' else '-'}, same-ring - limit = {f(sa - lim, 5)}, cross-ring = {f(cr, 3)}, total = {f(tot, 6)}")
        print(f"   beta = {mp.nstr(be, 6)}:"); [print("      " + r) for r in row]

    print(f"\n4. stationary point next to the turning latitude: a = beta^2 (beta - t); a_* = pi^2 (sqrt 2 - 1)^2 / 16 = {f(A_STAR, 12)}; diagonal constant pi^2 / 8 = {f(mp.pi**2 / 8, 9)}, ratio {f(A_STAR / (mp.pi**2 / 8), 9)}")
    for be in BETAS:
        be = mp.mpf(be); a, res = layer_root(be); dl = a / be**2; hh = dl * mp.mpf("1e-4")
        dg = (slope_scaled(be, dl - hh)[0] - slope_scaled(be, dl + hh)[0]) / (2 * hh)                 # derivative in t
        gap = mp.atan(mp.sinh(be)) - mp.atan(mp.sinh(be - dl)) if be < 30 else 2 * mp.exp(-be) * mp.expm1(dl)
        print(f"   beta = {mp.nstr(be, 6)}: a = {f(a, 12)}, residual {f(res, 2)}, a_* - a = {f(A_STAR - a, 6)}, times beta / ln(beta) = {f((A_STAR - a) * be / mp.log(be), 6)}; "
              f"derivative of G / c in t there {f(dg, 4)}; rings {f(mp.degrees(gap), 6)} deg below the turning latitude, {f(gap / (A_STAR * mp.sech(be) / be**2), 6)} of a_* cos(iota) / beta^2")
    for inc in (60.0, 82.6, 85.0, 89.0, 89.9):
        s = np.sin(np.deg2rad(inc)); beta = np.arctanh(s); t = tw.stationary_points(s, n=200)[-1]; a, _ = layer_root(beta)
        print(f"   iota = {inc}: beta = {beta:.6f}; phase quadrature: beta^2 (beta - t) = {beta**2 * (beta - t):.8f}; 30-digit evaluation: {f(a, 9)}")
