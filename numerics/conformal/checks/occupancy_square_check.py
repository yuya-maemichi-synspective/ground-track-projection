"""Checks of the second variation of the p2 configuration variance at the square on the equator (occupancy_square.py).

1. Mixed derivative of the kernel in the two Mercator ordinates against differences of the kernel quadrature;
   the antipodal case and its lower bound.
2. Two rings of two opposite points each: the variance against the twist between the rings.
3. Lambda against second differences of the variance along the two-ring family; the function J = pi s Lambda:
   its third derivative, the bounds used at s = 1/4 and s = 1, and its roots.
4. The full 8 x 8 Hessian of the variance at the square by differences of the kernel quadrature, against the
   two circulant blocks and their eigenvalues.
5. Roots of the three latitude eigenvalues in s, and the number of negative eigenvalues by inclination.
6. Fleet of fleet_2026-12-07.json: second variation of the mean of the per-satellite dispersions at the square,
   and the mean dispersion along the two-ring family.
7. Gamma, the fourth derivative of the variance along the two-ring family at the square: its four parts, and the
   closed form against fourth differences of the kernel quadrature.
8. The two critical inclinations: Gamma, the slope of Lambda, the leading coefficient of the branch.
9. The stationary points of the family next to each critical inclination: position, variance and curvature against
   the leading-order formulas; gradient and Hessian in all eight coordinates at one point of each branch.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_square_check.py.  occupancy_square_brackets.py encloses the zeros of Lambda and the sign of Gamma.
"""
import json, pathlib
import numpy as np
from scipy.integrate import quad
from numerics.conformal.checks.occupancy_kernel import kernel, unit
from scipy.optimize import minimize_scalar
from numerics.conformal.checks.occupancy_square import M, A, B, Lam, J, modes, roots, variance, family, k12, PI, _avg, Gam, gamma_parts, gamma_critical, lam_prime_iota

SQ = [0.0, PI / 2, PI, 3 * PI / 2]

if __name__ == "__main__":
    print("1. mixed derivative K_12 = E[eps_a eps_b P_R(theta)] - m_a m_b against differences of the kernel quadrature (h = 2e-3 in the Mercator ordinates)")
    worst = 0.0
    for inc, la, lb, thd in ((45.0, 20.0, -30.0, 70.0), (45.0, 10.0, 40.0, 150.0), (45.0, 15.0, 15.0, 90.0), (82.6, 0.0, 0.0, 180.0), (82.6, 60.0, 80.0, 30.0), (82.6, -20.0, 85.0, 100.0), (30.0, 50.0, 70.0, 45.0), (30.0, 10.0, -10.0, 180.0)):
        ta, tb = np.arctanh(np.sin(np.deg2rad([la, lb]))); h = 2e-3
        K = lambda da, db: kernel(unit(np.rad2deg(np.arcsin(np.tanh(ta + da))), thd), unit(np.rad2deg(np.arcsin(np.tanh(tb + db))), 0.0), inc_deg=inc, tol=1e-13)[0]
        fd = (K(h, h) - K(h, -h) - K(-h, h) + K(-h, -h)) / (4 * h * h); an = k12(la, lb, np.deg2rad(thd), inc); worst = max(worst, abs(fd - an))
        print(f"   i = {inc}, latitudes {la}, {lb}, longitude difference {thd}: K_12 = {an:+.7f}, difference quotient {fd:+.7f}")
    print(f"   largest difference {worst:.1e}")
    low = []
    for inc in (10.0, 45.0, 82.6):
        s = np.sin(np.deg2rad(inc))
        for latd in (1.0, 5.0, 20.0, 40.0, 70.0, 88.0):
            d = np.arctanh(np.sin(np.deg2rad(latd))); p = 2 / PI * np.arcsin(min(1.0, np.sin(np.deg2rad(latd)) / s)); v = k12(-latd, latd, PI, inc)
            low.append((v, v - ((p - np.tanh(d)) ** 2 + np.tanh(d) * (1 - np.tanh(d)))))
    print(f"   antipodal pairs (-lat, lat) on opposite meridians, 3 inclinations x 6 latitudes: smallest K_12 = {min(x[0] for x in low):+.6f}; smallest K_12 minus the lower bound (p - tanh d)^2 + tanh d (1 - tanh d) = {min(x[1] for x in low):+.2e}")

    print("\n2. two rings, points at longitudes 0 and 180 on one and psi, psi + 180 on the other: variance against the twist psi")
    for inc, la, lb in ((45.0, 20.0, -20.0), (82.6, 10.0, 55.0), (30.0, 0.0, 40.0)):
        ta, tb = np.arctanh(np.sin(np.deg2rad([la, lb]))); psis = np.arange(0.0, 181.0, 5.0)
        v = np.array([variance([ta, tb, ta, tb], [0.0, np.deg2rad(q), PI, np.deg2rad(q) + PI], inc) if q not in (0.0, 180.0) or la != lb else np.nan for q in psis])
        k = int(np.nanargmin(v)); print(f"   i = {inc}, ring latitudes {la}, {lb}: smallest at psi = {psis[k]:.0f} deg ({v[k]:.8f}); at 45 deg {v[9]:.8f}, at 135 deg {v[27]:.8f}; largest difference between psi and 180 - psi: {np.nanmax(np.abs(v - v[::-1])):.1e}")

    print("\n3. Lambda = -2 + (2 ln(16 s) - 4 M) / (pi s) + B against second differences of the variance along the two-ring family")
    for inc in (5.7392, 10.0, 23.578, 43.0, 53.13, 70.0, 82.6):
        s = np.sin(np.deg2rad(inc)); f0 = family(0.0, inc); d = [(family(h, inc) - 2 * f0 + family(-h, inc)) / h**2 for h in (8e-3, 4e-3)]
        print(f"   iota = {inc:7.4f}: Lambda = {Lam(s):+.8f}; second difference minus Lambda at h = 8e-3, 4e-3: {d[0] - Lam(s):+.1e}, {d[1] - Lam(s):+.1e}; extrapolated {(4 * d[1] - d[0]) / 3 - Lam(s):+.1e}")
    j3 = lambda s: 4 / s**3 - 8 * _avg(lambda z: z**3 / (1 + s * z) ** 3); m1 = lambda s: _avg(lambda z: z / (1 + s * z)); grid = np.linspace(0.005, 1.0, 200)
    print(f"   J = pi s Lambda: smallest third derivative on s = 0.005 ... 1: {min(j3(x) for x in grid):+.4f}, smallest of its lower bound 4/s^3 - 8/(1+s)^3: {min(4 / x**3 - 8 / (1 + x) ** 3 for x in grid):+.4f}")
    print(f"   J'(1) = 6 - 2 pi - 4 M'(1) = {6 - 2 * PI - 4 * m1(1.0):+.6f};  J(1) = {J(1.0):+.6f} <= 8 ln 2 (1 - 1/pi) - 2 pi + 2 = {8 * np.log(2) * (1 - 1 / PI) - 2 * PI + 2:+.6f};  J(1/4) = {J(0.25):+.6f} >= 2 ln 4 - 2/pi - pi/2 + 1/8 = {2 * np.log(4) - 2 / PI - PI / 2 + 0.125:+.6f}")
    rl = roots(Lam); print(f"   roots of Lambda: s = {rl[0]:.13f}, {rl[1]:.13f}; iota = {np.degrees(np.arcsin(rl[0])):.10f}, {np.degrees(np.arcsin(rl[1])):.10f} deg; A - B at the roots: {A(rl[0]) - B(rl[0]):.6f}, {A(rl[1]) - B(rl[1]):.6f}")

    print("\n4. Hessian of the variance at the square in (t_1 ... t_4, lam_1 ... lam_4), by central differences extrapolated from h = 8e-3 and 4e-3")
    def hessian(inc, h):
        x0 = np.array([0.0] * 4 + SQ); f = lambda x: variance(x[:4], x[4:], inc); f0 = f(x0); H = np.zeros((8, 8)); E = np.eye(8) * h
        fp = [f(x0 + E[k]) for k in range(8)]; fm = [f(x0 - E[k]) for k in range(8)]
        for j in range(8):
            H[j, j] = (fp[j] - 2 * f0 + fm[j]) / h**2
            for l in range(j):
                H[j, l] = H[l, j] = (f(x0 + E[j] + E[l]) - f(x0 + E[j] - E[l]) - f(x0 - E[j] + E[l]) + f(x0 - E[j] - E[l])) / (4 * h * h)
        return H, max(abs(a - b) for a, b in zip(fp, fm)) / (2 * h)
    circ = lambda row: np.array([[row[(l - j) % 4] for l in range(4)] for j in range(4)])
    for inc in (10.0, 30.0, 60.0, 82.6):
        s = np.sin(np.deg2rad(inc)); H1, g1 = hessian(inc, 8e-3); H2, g2 = hessian(inc, 4e-3); H = (4 * H2 - H1) / 3
        L, a, b = Lam(s), A(s), B(s); C = 4 * L + 4 * a - 2 * b
        T = np.zeros((8, 8)); T[:4, :4] = circ([C / 16, a / 8, b / 8, a / 8]); T[4:, 4:] = circ([(2 * (1 - a) + (1 - b)) / 8, -(1 - a) / 8, -(1 - b) / 8, -(1 - a) / 8])
        ev = np.sort(np.linalg.eigvalsh(H)); m = modes(s); th = np.sort([m["lat common"], m["lat tilt"], m["lat tilt"], m["lat alternating"], 0.0, m["lon mode 1"], m["lon mode 1"], m["lon mode 2"]])
        print(f"   iota = {inc}: largest |gradient component| {g2:.1e}; largest |H - formula| {np.abs(H - T).max():.1e} (latitude block {np.abs(H - T)[:4, :4].max():.1e}, longitude block {np.abs(H - T)[4:, 4:].max():.1e}, mixed block {np.abs(H[:4, 4:]).max():.1e}); |H (0,0,0,0,1,1,1,1)| = {np.abs(H @ np.array([0, 0, 0, 0, 1, 1, 1, 1.0])).max():.1e}")
        print(f"      eigenvalues by differences: " + " ".join(f"{x:+.6f}" for x in ev)); print(f"      eigenvalues by formula:     " + " ".join(f"{x:+.6f}" for x in th))

    print("\n5. roots in s of the latitude eigenvalues, and the number of negative eigenvalues of the Hessian")
    for name, f in (("common shift, Lambda + 2A", lambda s: Lam(s) + 2 * A(s)), ("tilt, Lambda + A - B", lambda s: Lam(s) + A(s) - B(s)), ("alternating, Lambda", Lam)):
        r = roots(f); print(f"   {name}: " + ", ".join(f"s = {x:.10f} (iota = {np.degrees(np.arcsin(x)):.10f} deg)" for x in r) + f"; value at s = 1: {f(1.0):+.6f}")
    for inc in (3.0, 5.2, 5.3, 20.0, 43.0, 45.0, 60.0, 75.0, 82.6, 89.0):
        m = modes(np.sin(np.deg2rad(inc))); neg = (m["lat common"] < 0) + 2 * (m["lat tilt"] < 0) + (m["lat alternating"] < 0)
        print(f"   iota = {inc:5.1f}: latitude eigenvalues common {m['lat common']:+.5f}, tilt {m['lat tilt']:+.5f}, alternating {m['lat alternating']:+.5f}; longitude {m['lon mode 1']:+.5f}, {m['lon mode 2']:+.5f}; negative eigenvalues: {neg}")

    print("\n6. fleet of fleet_2026-12-07.json at the square on the equator")
    tle = json.loads((pathlib.Path(__file__).parents[1] / "fleet_2026-12-07.json").read_text()); incs = sorted(float(x["INCLINATION"]) for x in tle)
    eff = [min(i, 180 - i) for i in incs]; sig = [np.sqrt(family(0.0, i)) for i in incs]; lam = [Lam(np.sin(np.deg2rad(e))) for e in eff]
    for i, e, sg, l in zip(incs, eff, sig, lam): print(f"   inclination {i:7.3f} (effective {e:6.3f}): sigma = {sg:.6f}, Lambda = {l:+.6f}, Lambda / (2 sigma) = {l / (2 * sg):+.6f}")
    lf = np.mean([l / (2 * sg) for l, sg in zip(lam, sig)])
    fm = lambda t: np.mean([np.sqrt(family(t, i)) for i in incs]); f0 = fm(0.0); d = [(fm(h) - 2 * f0 + fm(-h)) / h**2 for h in (8e-3, 4e-3)]
    print(f"   mean of sigma at the square: {f0:.6f}; second variation of the mean along the alternating direction: Lambda_fleet = {lf:+.6f}; second differences of the mean at h = 8e-3, 4e-3: {d[0]:+.6f}, {d[1]:+.6f}, extrapolated {(4 * d[1] - d[0]) / 3:+.6f}")
    mm = [np.mean([modes(np.sin(np.deg2rad(e)))[k] / (2 * sg) for e, sg in zip(eff, sig)]) for k in ("lat common", "lat tilt", "lat alternating", "lon mode 1", "lon mode 2")]
    print(f"   Hessian of the mean of sigma at the square: latitude common {mm[0]:+.6f}, tilt {mm[1]:+.6f}, alternating {mm[2]:+.6f}; longitude {mm[3]:+.6f}, {mm[4]:+.6f}")
    print("   mean and maximum of sigma along the two-ring family, by the latitude of the rings:")
    for latd in (0.0, 2.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.2644, 40.0, 50.0):
        t = np.arctanh(np.sin(np.deg2rad(latd))); v = [np.sqrt(family(t, i)) for i in incs]; print(f"      rings at +-{latd:7.4f} deg: mean {np.mean(v):.6f}, max {np.max(v):.6f}")

    print("\n7. Gamma = -24 h0^2 + 22 h0 + h2 (2 ln(16 s) - 4 - 4 M) - 4 s / pi + 8 s^3 / (3 pi) against (2 F_s(2h) - 8 F_s(h) + 6 F_s(0)) / h^4 along the family")
    sm, sp_ = rl
    for inc, h in ((float(np.degrees(np.arcsin(sm))), 4e-3), (10.0, 8e-3), (20.0, 2e-2), (30.0, 2e-2), (float(np.degrees(np.arcsin(sp_))), 2e-2), (60.0, 2e-2), (82.6, 2e-2)):
        s = np.sin(np.deg2rad(inc)); f0 = family(0.0, inc); d = [(2 * family(2 * x, inc) - 8 * family(x, inc) + 6 * f0) / x**4 for x in (2 * h, h)]; g = Gam(s); gp = gamma_parts(s)
        print(f"   iota = {inc:9.6f}: Gamma = {g:+.8f} = zonal {gp['zonal']:+.6f} + diagonal azimuthal {gp['diagonal azimuthal']:+.6f} + opposite pair {gp['opposite pair']:+.6f} + across rings {gp['across rings']:+.6f}")
        print(f"      fourth differences at h = {2 * h:g}, {h:g}: {d[0]:+.6f}, {d[1]:+.6f}; extrapolated {(4 * d[1] - d[0]) / 3:+.6f}; relative difference from Gamma {((4 * d[1] - d[0]) / 3 - g) / abs(g):+.1e}")
    for inc in (20.0, 60.0):
        h = 1e-2; odd = (family(h, inc) - family(-h, inc)); print(f"   iota = {inc}: F_s(h) - F_s(-h) at h = 1e-2: {odd:+.1e}")

    print("\n8. the two critical inclinations")
    crit = []
    for name, sc in (("lower", sm), ("upper", sp_)):
        g = Gam(sc); lp = lam_prime_iota(sc); c = np.sqrt(-6 * lp / g); crit.append((sc, g, lp, c))
        print(f"   {name}: s = {sc:.16f}, iota = {np.degrees(np.arcsin(sc)):.13f} deg, Lambda = {Lam(sc):+.1e}, Gamma = {g:+.10f}, critical form {gamma_critical(sc):+.10f}, dLambda/diota = {lp:+.8f} per rad, "
              f"coefficient sqrt(-6 Lambda' / Gamma) = {c:.9f} per sqrt(rad)")
    print(f"   J(0.09) = {J(0.09):+.9f}, J(0.10) = {J(0.10):+.9f}, J(0.69) = {J(0.69):+.9f}, J(0.70) = {J(0.70):+.9f}")

    print("\n9. stationary points of the family next to the critical inclinations (t > 0)")
    def branch(inc, t0, kind):
        f = (lambda t: family(t, inc)) if kind == "min" else (lambda t: -family(t, inc))
        r = minimize_scalar(f, bounds=(0.4 * t0, 1.8 * t0), method="bounded", options={"xatol": 1e-9}); return r.x
    for (sc, g, lp, c), kind, deltas in ((crit[1], "min", (0.25, 0.5, 1.0, 2.0, 4.0)), (crit[0], "max", (0.01, 0.02, 0.05, 0.1))):
        ic_ = np.degrees(np.arcsin(sc)); print(f"   {'upper' if kind == 'min' else 'lower'} critical inclination {ic_:.6f} deg; the family has a local {kind}imum at t:")
        for dl in deltas:
            inc = ic_ + dl; s = np.sin(np.deg2rad(inc)); t0 = c * np.sqrt(np.deg2rad(dl)); t = branch(inc, t0, kind); h = t * 0.02
            e0, et = family(0.0, inc), family(t, inc); curv = (family(t + h, inc) - 2 * et + family(t - h, inc)) / h**2; L = Lam(s)
            print(f"      iota = critical + {dl:5.2f} deg: t = {t:.7f}, leading order {t0:.7f}, ratio {t / t0:.5f}; latitude of the rings {np.degrees(np.arcsin(np.tanh(t))):.4f} deg; "
                  f"F_s(t) - F_s(0) = {et - e0:+.4e}, -3 Lambda^2 / (2 Gamma) = {-3 * L * L / (2 * g):+.4e}, ratio {(et - e0) / (-3 * L * L / (2 * g)):.5f}; curvature {curv:+.6f}, -2 Lambda = {-2 * L:+.6f}, ratio {curv / (-2 * L):.5f}")
    def hessian_at(x0, inc, h):
        f = lambda x: variance(x[:4], x[4:], inc); f0 = f(x0); H = np.zeros((8, 8)); E = np.eye(8) * h
        fp = [f(x0 + E[k]) for k in range(8)]; fm = [f(x0 - E[k]) for k in range(8)]
        for j in range(8):
            H[j, j] = (fp[j] - 2 * f0 + fm[j]) / h**2
            for l in range(j):
                H[j, l] = H[l, j] = (f(x0 + E[j] + E[l]) - f(x0 + E[j] - E[l]) - f(x0 - E[j] + E[l]) + f(x0 - E[j] - E[l])) / (4 * h * h)
        return H, np.array([(a - b) / (2 * h) for a, b in zip(fp, fm)])
    for (sc, g, lp, c), kind, dl, h in ((crit[1], "min", 0.5, 4e-3), (crit[1], "min", 2.0, 4e-3), (crit[0], "max", 0.01, 7e-4), (crit[0], "max", 0.03, 1.2e-3), (crit[0], "max", 0.05, 1.5e-3), (crit[0], "max", 0.1, 2e-3)):
        inc = np.degrees(np.arcsin(sc)) + dl; t = branch(inc, c * np.sqrt(np.deg2rad(dl)), kind); x0 = np.array([t, -t, t, -t] + SQ)
        H, grad = hessian_at(x0, inc, h); ev = np.sort(np.linalg.eigvalsh(H)); rot = np.abs(H @ np.array([0, 0, 0, 0, 1, 1, 1, 1.0])).max()
        print(f"   {'upper' if kind == 'min' else 'lower'} branch at critical + {dl} deg, t = {t:.6f}: largest |gradient component| in the eight coordinates {np.abs(grad).max():.1e}; |H (rotation)| = {rot:.1e}; eigenvalues " + " ".join(f"{x:+.6f}" for x in ev)
              + f"; negative eigenvalues: {int(np.sum(ev < -1e-6))}")
        Hs, _ = hessian_at(np.array([0.0] * 4 + SQ), inc, h); es = np.sort(np.linalg.eigvalsh(Hs)); print(f"      the square at the same inclination: eigenvalues " + " ".join(f"{x:+.6f}" for x in es) + f"; negative eigenvalues: {int(np.sum(es < -1e-6))}")
