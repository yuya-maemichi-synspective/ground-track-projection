"""Checks of the dependence of the occupancy kernel on the longitude difference (occupancy_pair.py).

1. Phi_R and its derivatives in theta against the series and against differences; the radial integrals for the
   derivatives in c = cos(theta).
2. Derivatives of the kernel in theta at distinct latitudes: against differences of the kernel quadrature; signs;
   the curvature at 0 and pi; the inflection angle and its bounds.
3. Two cone points on one parallel inside the band: the logarithmic divergence of the curvature at coincidence.
4. Equal latitudes and equal weights: the sum of pair terms over three and four longitudes, against the regular
   triangle and the square; the Hermite minorant; the value of the Gram relaxation for four points.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_pair_check.py.
"""
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.interpolate import CubicSpline
from numerics.conformal.checks.occupancy_kernel import kernel, unit
from numerics.conformal.checks.occupancy_pair import phi, expect, k_theta, f_c_derivative, density, PI

rng = np.random.default_rng(7)

if __name__ == "__main__":
    print("1. Phi_R(theta) = 2 Re Li2(R exp(i theta)) and its derivatives")
    n = np.arange(1, 4001); worst = [0.0] * 4
    for _ in range(200):
        R, th = rng.uniform(0.02, 0.97), rng.uniform(0.05, PI - 0.05)
        ser = [2 * np.sum(R**n * np.cos(n * th) / n**2), -2 * np.sum(R**n * np.sin(n * th) / n), -2 * np.sum(R**n * np.cos(n * th)), 2 * np.sum(n * R**n * np.sin(n * th))]
        for k in range(4): worst[k] = max(worst[k], abs(float(phi(R, th, k)) - ser[k]))
    print(f"   200 random (R, theta), R in [0.02, 0.97]: largest difference from 4000 terms of the series, orders 0 to 3: {worst[0]:.1e}, {worst[1]:.1e}, {worst[2]:.1e}, {worst[3]:.1e}")
    th = np.linspace(0, PI, 7)
    print(f"   R = 1: largest difference of Phi_1 from pi^2/3 - pi theta + theta^2/2 on 7 angles: {np.abs(phi(1.0, th) - (PI**2 / 3 - PI * th + th**2 / 2)).max():.1e}")
    worst = 0.0
    for _ in range(100):
        R, c = rng.uniform(0.05, 0.95), rng.uniform(-0.95, 0.9); F = lambda cc: float(phi(R, np.arccos(cc))); h = 1e-3
        fd = [(F(c + h) - F(c - h)) / (2 * h), (F(c + h) - 2 * F(c) + F(c - h)) / h**2, (F(c + 2 * h) - 2 * F(c + h) + 2 * F(c - h) - F(c - 2 * h)) / (2 * h**3)]
        worst = max(worst, max(abs(fd[k] / f_c_derivative(R, c, k + 1) - 1) for k in range(3)))
    print(f"   100 random (R, c): largest relative difference between the radial integral for the n-th derivative in c, n = 1, 2, 3, and central differences: {worst:.1e}")

    print("\n2. derivatives of the kernel in the longitude difference, distinct latitudes")
    CASES = ((45.0, 20.0, -30.0), (45.0, 10.0, 40.0), (45.0, 30.0, 60.0), (82.6, 0.0, 35.0), (82.6, 60.0, 80.0), (82.6, 85.0, -20.0), (30.0, 50.0, 70.0))
    worst = [0.0, 0.0, 0.0]
    for inc, la, lb in CASES:
        for thd in (25.0, 80.0, 140.0):
            t0 = np.deg2rad(thd); an = k_theta(la, lb, inc, t0); h = 2e-3
            K = lambda t: kernel(unit(la, np.rad2deg(t)), unit(lb, 0.0), inc_deg=inc)[0]
            d1 = (K(t0 + h) - K(t0 - h)) / (2 * h); d2 = (K(t0 + h) - 2 * K(t0) + K(t0 - h)) / h**2
            d3 = (k_theta(la, lb, inc, t0 + h, (2,))[0] - k_theta(la, lb, inc, t0 - h, (2,))[0]) / (2 * h)
            worst = [max(worst[0], abs(d1 - an[1])), max(worst[1], abs(d2 - an[2])), max(worst[2], abs(d3 - an[3]))]
    print(f"   {len(CASES)} cases x 3 angles: largest |first difference of K - K_theta| = {worst[0]:.1e}, |second difference of K - K_theta theta| = {worst[1]:.1e}, |difference of K_theta theta - third derivative| = {worst[2]:.1e}  (h = 2e-3)")
    grid = np.deg2rad(np.arange(2.0, 180.0, 2.0))
    for inc, la, lb in CASES:
        vals = np.array([k_theta(la, lb, inc, t, (1, 2, 3)) for t in grid])
        ta, tb = np.arctanh(np.sin(np.deg2rad(la))), np.arctanh(np.sin(np.deg2rad(lb)))
        c0 = expect(lambda R: [R / (1 - R), R / (1 + R), R * R / (1 + R * R)], la, lb, inc)
        k0, kpi = k_theta(la, lb, inc, 0.0, (2,))[0], k_theta(la, lb, inc, PI, (2,))[0]
        ts = brentq(lambda t: k_theta(la, lb, inc, t, (2,))[0], 1e-6, PI / 2, xtol=1e-13)
        Rmax = np.exp(-abs(ta - tb)); changes = int(np.sum(np.diff(np.sign(vals[:, 1])) != 0))
        print(f"   i = {inc}, latitudes {la}, {lb}: largest K_theta {vals[:, 0].max():+.2e}, smallest third derivative {vals[:, 2].min():+.2e}; curvature at 0: {k0:+.6f} (-2 E[R/(1-R)] = {-2 * c0[0]:+.6f}), "
              f"at pi: {kpi:+.6f} (2 E[R/(1+R)] = {2 * c0[1]:+.6f}), at pi/2: {2 * c0[2]:+.6f}; sign changes of the curvature on the grid: {changes}; inflection at {np.rad2deg(ts):.4f} deg >= arccos(exp(-|t_a - t_b|)) = {np.rad2deg(np.arccos(Rmax)):.4f} deg")

    print("\n3. two cone points on one parallel inside the band: K_theta theta = -2 h ln(1/theta) + O(1)")
    for inc, la in ((45.0, 20.0), (45.0, 0.0), (82.6, 60.0), (82.6, -75.0), (30.0, 25.0)):
        hd = density(la, inc); row = []
        for th in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
            v = k_theta(la, la, inc, th, (1, 2)); row.append((th, v[1] + 2 * hd * np.log(1 / th), v[0] / (th * np.log(1 / th))))
        K0 = kernel(unit(la, 0.0), unit(la, 0.0), inc_deg=inc)[0]
        dk = [(kernel(unit(la, np.rad2deg(th)), unit(la, 0.0), inc_deg=inc)[0] - K0) / (th**2 * np.log(1 / th)) for th in (1e-1, 1e-2, 1e-3)]
        print(f"   i = {inc}, latitude {la}: h = {hd:.6f}; K_theta theta + 2 h ln(1/theta) at theta = 1e-1 ... 1e-5: " + ", ".join(f"{r[1]:+.6f}" for r in row))
        print(f"      K_theta / (theta ln(1/theta)) at the same angles: " + ", ".join(f"{r[2]:+.5f}" for r in row) + f"  (-2 h = {-2 * hd:+.5f});  (K(theta) - K(0)) / (theta^2 ln(1/theta)) at 1e-1, 1e-2, 1e-3: " + ", ".join(f"{x:+.5f}" for x in dk) + f"  (-h = {-hd:+.5f})")
    print(f"   curvature at pi/2 for the first case: {k_theta(20.0, 20.0, 45.0, PI / 2, (2,))[0]:+.6f}; inflection at {np.rad2deg(brentq(lambda t: k_theta(20.0, 20.0, 45.0, t, (2,))[0], 1e-4, PI / 2)):.4f} deg")

    print("\n4. equal latitudes, equal weights: sum over pairs of F(cos(longitude difference)), F = azimuthal term of the kernel")
    for inc, la in ((45.0, 0.0), (45.0, 30.0), (82.6, 0.0), (82.6, 35.0), (82.6, 70.0), (30.0, 50.0)):
        tg = np.linspace(0.0, PI, 1441); Fg = np.array([k_theta(la, la, inc, t, (0,))[0] for t in tg]); spl = CubicSpline(tg, Fg)
        def F(d):
            d = np.abs((np.asarray(d) + PI) % (2 * PI) - PI); return spl(d)
        Fx = lambda deg: k_theta(la, la, inc, np.deg2rad(deg), (0,))[0]
        F0, Fm1, Fh, Ft = Fx(90.0), Fx(180.0), Fx(120.0), float(k_theta(la, la, inc, np.arccos(-1 / 3), (0,))[0])
        F1 = expect(lambda R: [f_c_derivative(float(R), 0.0, 1)], la, la, inc, tol=1e-9)[0]; A = Fm1 - F0 + F1
        cg = np.cos(tg[1:]); gap = Fg[1:] - (F0 + F1 * cg + A * cg * cg)
        def e3(l): return F(l[0]) + F(l[1]) + F(l[0] - l[1])
        def e4(l): return F(l[0]) + F(l[1]) + F(l[2]) + F(l[0] - l[1]) + F(l[0] - l[2]) + F(l[1] - l[2])
        g = np.deg2rad(np.arange(0.0, 360.0, 1.0)); G1, G2 = np.meshgrid(g, g, indexing="ij"); b3 = e3([G1, G2]).min()
        g = np.deg2rad(np.arange(0.0, 360.0, 3.0)); H1, H2, H3 = np.meshgrid(g, g, g, indexing="ij"); b4 = e4([H1, H2, H3]).min()
        m3 = min(minimize(e3, rng.uniform(0, 2 * PI, 2), method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-14}).fun for _ in range(30))
        m4 = min(minimize(e4, rng.uniform(0, 2 * PI, 3), method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-14, "maxiter": 4000}).fun for _ in range(60))
        print(f"   i = {inc}, latitude {la}: F'(0) = {F1:.6f}, A = {A:.6f}; smallest F - Hermite minorant on 1440 values of c: {gap.min():+.2e}")
        print(f"      three points: regular triangle 3 F(-1/2) = {3 * Fh:.8f}; smallest on a 1 deg grid {b3:.8f}; best of 30 local searches {m3:.8f}")
        print(f"      four points: square 4 F(0) + 2 F(-1) = {4 * F0 + 2 * Fm1:.8f}; smallest on a 3 deg grid {b4:.8f}; best of 60 local searches {m4:.8f}; Gram relaxation 6 F(-1/3) = {6 * Ft:.8f}, below the square by {4 * F0 + 2 * Fm1 - 6 * Ft:.6f}")
