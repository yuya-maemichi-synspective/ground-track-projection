"""Checks of the Fourier-reduced covariance kernel in occupancy_kernel.py.

K(a, b) = 16 pi^2 Cov_mu[G(., a), G(., b)].  Points are given as (latitude, longitude) in degrees.
No floor is applied to the argument of a logarithm; reference quadratures use nodes that avoid the cone points and
print the smallest argument met.
"""
from numerics import ROOT
import json, re
import numpy as np
from scipy.integrate import quad
from numerics.conformal.checks.occupancy_kernel import PI, li2, unit, zonal, kernel, sigma

rng = np.random.default_rng(7)
F_area = lambda t: float(li2((1 + t) / 2).real) + 1 - PI**2 / 6
MINARG = [np.inf]

def ref2d(a, b, inc, nu, nlam):
    """Independent reference: midpoint rule in (u, lam) for the centered covariance of ln(2 - 2 p.a), ln(2 - 2 p.b)."""
    s = np.sin(np.deg2rad(inc)); u = (np.arange(nu) + 0.5) * PI / nu - PI / 2; lam = (np.arange(nlam) + 0.37) * 2 * PI / nlam
    x = s * np.sin(u); rr = np.sqrt(1 - x**2)
    P = np.stack([np.outer(rr, np.cos(lam)), np.outer(rr, np.sin(lam)), np.outer(x, np.ones(nlam))], -1).reshape(-1, 3)
    out = []
    for c in (a, b):
        v = 2 - 2 * P @ c; MINARG[0] = min(MINARG[0], v.min()); out.append(np.log(v))
    return float(np.mean(out[0] * out[1]) - out[0].mean() * out[1].mean())

if __name__ == "__main__":
    print("1. dilogarithm on the closed unit disk: spence(1 - z) against the series and against the boundary formula")
    for z in (0.3 + 0.2j, 0.9 * np.exp(2.0j), -0.99 + 0j):
        print(f"   z = {z:.3f}: |spence - series(20000 terms)| = {abs(li2(z) - sum(z**n / n**2 for n in range(1, 20001))):.1e}")
    th = np.array([0.0, 0.5, PI / 2, PI, 4.0, 6.0]); d = np.abs(li2(np.exp(1j * th)).real - (PI**2 / 6 - PI * th / 2 + th**2 / 4)).max()
    print(f"   Re Li2(exp(i theta)) against pi^2/6 - pi theta/2 + theta^2/4 at six angles: largest difference {d:.1e}")

    print("\n2. algebra: 2 (A - B cos theta) = C |1 - r exp(i theta)|^2, and the Fourier series of L_a (r < 1)")
    e1 = e2 = 0.0
    for _ in range(2000):
        x, y = rng.uniform(-0.999, 0.999, 2); th = rng.uniform(0, 2 * PI); lc, r = zonal(1 - x, 1 + x, y); C = np.exp(lc)
        A_, B_ = 1 - x * y, np.sqrt((1 - x * x) * (1 - y * y)); lhs = 2 * (A_ - B_ * np.cos(th))
        e1 = max(e1, abs(lhs - C * abs(1 - r * np.exp(1j * th)) ** 2))
        if r < 0.97: n = np.arange(1, 1500); e2 = max(e2, abs(np.log(lhs) - (lc - 2 * np.sum(r**n * np.cos(n * th) / n))))
    print(f"   largest error over 2000 random (x, y, theta): identity {e1:.1e}, series {e2:.1e}")

    print("\n3. area measure, d rho = dx / 2: kernel against Li2((1 + t)/2) + 1 - pi^2/6")
    cases = [((30, 20), (-30, 200)), ((0, 0), (0, 90)), ((40, 10), (-15, 100)), ((90, 0), (20, 50)), ((62, -140), (35, -95)), ((-35, 70), (-35, 70)), ((10, 0), (10.01, 0))]
    for (a, b) in cases:
        A, B = unit(*a), unit(*b); t = float(np.clip(A @ B, -1, 1)); K, zo, az = kernel(A, B, "area")
        print(f"   a = {a}, b = {b}: t = {t:+.6f}  K = {K:+.12f}  closed form {F_area(t):+.12f}  difference {abs(K - F_area(t)):.1e}   (zonal {zo:+.4f}, azimuthal {az:+.4f})")

    print("\n4. equatorial orbit (x = 0): K = 2 Re Li2(r_a r_b exp(i dlam)), against quadrature in longitude")
    for (a, b) in [((0, 0), (0, 90)), ((0, 0), (0, 0)), ((35, 20), (35, 20)), ((35, 20), (-35, 200)), ((50, 10), (-20, 130)), ((90, 0), (10, 40))]:
        A, B = unit(*a), unit(*b); K = kernel(A, B, inc_deg=0.0)[0]
        # longitude integral over one period starting at the singular longitude of a, split at that of b;
        # for cone points on the equator the logarithmic singularities then sit at interval ends, which quad does not evaluate
        la = np.deg2rad(a[1]); lb = la + (np.deg2rad(b[1]) - la) % (2 * PI)
        # 2 - 2 p.a = 2 (1 - cos(lat_a)) + 4 cos(lat_a) sin^2((lam - lam_a) / 2), accurate next to an equatorial cone point
        ca, cb = np.cos(np.deg2rad(a[0])), np.cos(np.deg2rad(b[0]))
        fa = lambda l: np.log(2 * (1 - ca) + 4 * ca * np.sin((l - la) / 2) ** 2); fb = lambda l: np.log(2 * (1 - cb) + 4 * cb * np.sin((l - lb) / 2) ** 2)
        pts = [lb] if 1e-9 < lb - la < 2 * PI - 1e-9 else None
        q = lambda f: quad(f, la, la + 2 * PI, points=pts, limit=2000, epsabs=1e-12, epsrel=1e-12)[0] / (2 * PI)
        ref = q(lambda l: fa(l) * fb(l)) - q(fa) * q(fb)
        print(f"   a = {a}, b = {b}: K = {K:+.10f}  quadrature {ref:+.10f}  difference {abs(K - ref):.1e}")
    Pq = np.array([unit(0, 0), unit(0, 90), unit(0, 180), unit(0, 270)])
    print(f"   Peirce, sigma under mu_0: {sigma(Pq, [0.5] * 4, inc_deg=0.0):.12f}   pi / (4 sqrt 3) = {PI / (4 * np.sqrt(3)):.12f}")

    print("\n5. general inclination: kernel against the two-dimensional midpoint rule (720 x 1440 and 1440 x 2880 nodes)")
    tests = [(45.0, (20, 10), (-30, 80), "generic"), (82.6, (59, -32), (0, 91), "generic"), (45.0, (20, 10), (20.01, 10), "0.01 deg apart"),
             (45.0, (45, 0), (-10, 60), "a on the turning latitude"), (45.0, (45, 0), (45, 0), "diagonal, on the turning latitude"),
             (82.6, (35.264, 0), (35.264, 0), "diagonal"), (90.0, (90, 0), (30, 20), "polar orbit, polar cone point"), (30.0, (70, 0), (60, 100), "both outside the occupancy band")]
    for inc, a, b, note in tests:
        A, B = unit(*a), unit(*b); K, zo, az = kernel(A, B, inc_deg=inc); r1 = ref2d(A, B, inc, 720, 1440); r2 = ref2d(A, B, inc, 1440, 2880)
        print(f"   i = {inc:4.1f}, a = {a}, b = {b} ({note}): K = {K:+.8f} = zonal {zo:+.6f} + azimuthal {az:+.6f};  2-D rule {r1:+.6f}, {r2:+.6f};  differences {abs(K - r1):.1e}, {abs(K - r2):.1e}", flush=True)
    print(f"   smallest argument of a logarithm in the 2-D rules: {MINARG[0]:.2e}")

    print("\n6. symmetries and positivity")
    worst = dict(rot=0.0, refl=0.0, mirror=0.0, swap=0.0); dmin = np.inf
    for _ in range(40):
        inc = rng.uniform(0, 90); la, lb = np.rad2deg(np.arcsin(rng.uniform(-1, 1, 2))); lo_a, lo_b = rng.uniform(-180, 180, 2); sh = rng.uniform(0, 360)
        K0 = kernel(unit(la, lo_a), unit(lb, lo_b), inc_deg=inc)[0]
        worst["rot"] = max(worst["rot"], abs(K0 - kernel(unit(la, lo_a + sh), unit(lb, lo_b + sh), inc_deg=inc)[0]))
        worst["refl"] = max(worst["refl"], abs(K0 - kernel(unit(-la, lo_a), unit(-lb, lo_b), inc_deg=inc)[0]))
        worst["mirror"] = max(worst["mirror"], abs(K0 - kernel(unit(la, -lo_a), unit(lb, -lo_b), inc_deg=inc)[0]))
        worst["swap"] = max(worst["swap"], abs(K0 - kernel(unit(lb, lo_b), unit(la, lo_a), inc_deg=inc)[0]))
        dmin = min(dmin, kernel(unit(la, lo_a), unit(la, lo_a), inc_deg=inc)[0])
    print("   40 random cases, largest change of K under: rotation about the axis %.1e, reflection z -> -z %.1e, mirror lam -> -lam %.1e, swapping a and b %.1e" % (worst["rot"], worst["refl"], worst["mirror"], worst["swap"]))
    print(f"   smallest diagonal value K(a, a) among them: {dmin:+.6f}")
    for inc in (0.0, 45.0, 82.6, 90.0):
        X = rng.normal(size=(8, 3)); X /= np.linalg.norm(X, axis=1, keepdims=True)
        G = np.array([[kernel(X[j], X[l], inc_deg=inc)[0] if l >= j else 0.0 for l in range(8)] for j in range(8)]); G = G + G.T - np.diag(np.diag(G))
        print(f"   i = {inc:4.1f}: smallest eigenvalue of the kernel matrix of 8 random points {np.linalg.eigvalsh(G).min():+.2e}")
    print("   diagonal K(a, a) by latitude of a:")
    for inc in (45.0, 82.6):
        print(f"     i = {inc}: " + ", ".join(f"lat {la}: {kernel(unit(la, 0), unit(la, 0), inc_deg=inc)[0]:.4f}" for la in (0, 30, 45, 60, 90)))
    print(f"     area measure: {kernel(unit(30, 0), unit(30, 0), 'area')[0]:.4f} at every latitude")

    print("\n7. occupancy scores of the configurations of the cone-point search, against opt4_check.log")
    from numerics.conformal.opt4 import REF
    M = lambda al, be: np.array([unit(al, 0), unit(-al, 0), unit(0, 180 - be), unit(0, 180 + be)]); TET = float(np.rad2deg(np.arctan(np.sqrt(2))))
    CFG = {"Peirce": REF["Peirce"], "Lee edge-up": REF["Lee edge-up"], "Lee vertex-up": REF["Lee vertex-up"], "M* = M(58.6, 56.6)": M(58.6, 56.6), "M regular = M(54.74, 54.74)": M(TET, TET)}
    log = open(str(ROOT / "conformal/opt4_check.log")).read()
    sec2 = log[log.index("2. dispersion"):log.index("3. tilted")]; sec9 = log[log.index("9. fleet"):]
    print("   by inclination: kernel value (difference from the 720 x 2880 quadrature in the log)")
    worst = 0.0
    for line in sec2.splitlines()[2:]:
        c = line.split()
        if len(c) != 6: continue
        inc = float(c[0]); vals = [sigma(A, [0.5] * 4, inc_deg=inc) for A in CFG.values()]; worst = max(worst, max(abs(v - float(r)) for v, r in zip(vals, c[1:])))
        print(f"     i = {inc:5}: " + "  ".join(f"{v:.4f} ({v - float(r):+.4f})" for v, r in zip(vals, c[1:])), flush=True)
    print(f"   largest difference from the log table (printed there to 3 decimals): {worst:.4f}")
    incs = [f["INCLINATION"] for f in json.load(open(str(ROOT / "conformal/fleet_2026-12-07.json")))]
    print(f"   fleet of {len(incs)} inclinations: mean and max over satellites of the per-satellite dispersion; log values are the 720 x 1440 quadrature")
    for name, A in CFG.items():
        v = np.array([sigma(A, [0.5] * 4, inc_deg=i) for i in incs]); m = re.search(re.escape(name) + r"\s+[\d.]+ -> ([\d.]+) ; [\d.]+ -> ([\d.]+)", sec9)
        print(f"     {name:28s} mean {v.mean():.5f} (log {m.group(1)})   max {v.max():.5f} (log {m.group(2)})", flush=True)

if __name__ == "__main__":
    from scipy.optimize import brentq
    print("\n8. polar closed forms, q = tan(iota / 2), iota = min(i, 180 - i): K(z, z) = 2 Li2(q^2), K(z, -z) = 2 Li2(-q^2),")
    print("   Mercator (alpha = 1 at each pole) sigma = sqrt(Li2(q^4) / 2); kernel quadrature against the closed forms")
    N, S = np.array([0.0, 0.0, 1.0]), np.array([0.0, 0.0, -1.0]); worst = 0.0
    for inc in (0.0, 1e-3, 15.0, 30.0, 45.0, 60.0, 75.0, 82.6, 87.0, 89.9, 89.999, 90.0, 97.4, 135.0):
        io = min(inc, 180 - inc); q = np.tan(np.deg2rad(io) / 2)
        d, anti, merc = 2 * li2(q * q).real, 2 * li2(-q * q).real, np.sqrt(li2(q**4).real / 2)
        kd, ka, ks, km = kernel(N, N, inc_deg=inc)[0], kernel(N, S, inc_deg=inc)[0], kernel(S, S, inc_deg=inc)[0], sigma([N, S], [1.0, 1.0], inc_deg=inc)
        err = max(abs(kd - d), abs(ks - d), abs(ka - anti), abs(km - merc)); worst = max(worst, err)
        corr = f"{anti / d:+.6f}" if d > 1e-6 else "undefined" if d == 0 else f"{anti / d:+.6f}"
        print(f"   i = {inc:7.3f}: K(z,z) = {d:.6f}, K(z,-z) = {anti:+.6f}, correlation {corr}, Mercator sigma = {merc:.6f};  largest difference kernel - closed form {err:.1e}")
    print(f"   largest difference over the inclinations: {worst:.1e}")
    print(f"   dilogarithm duplication Li2(w) + Li2(-w) = Li2(w^2) / 2 at w = 0.1 ... 1: largest error {max(abs(li2(w).real + li2(-w).real - li2(w * w).real / 2) for w in np.linspace(0.1, 1, 10)):.1e}")
    for io in (1.0, 3.0, 10.0):
        t = np.deg2rad(io); d = 2 * li2(np.tan(t / 2) ** 2).real; m = np.sqrt(li2(np.tan(t / 2) ** 4).real / 2)
        print(f"   iota = {io:4.1f}: K(z,z) / (iota^2/2 + 11 iota^4/96) = {d / (t**2 / 2 + 11 * t**4 / 96):.8f};  Mercator sigma / (iota^2 / (4 sqrt 2)) = {m / (t**2 / (4 * np.sqrt(2))):.6f}")
    print(f"   K(z,z) at 90: {2 * li2(1.0).real:.9f}, pi^2/3 = {PI**2 / 3:.9f};  Mercator sigma at 90: {np.sqrt(li2(1.0).real / 2):.9f}, pi/(2 sqrt 3) = {PI / (2 * np.sqrt(3)):.9f}")
    f = lambda t: 2 * li2(np.tan(t / 2) ** 2).real - 1
    print(f"   K(z,z) = 1 at iota = {np.rad2deg(brentq(f, 0.1, PI / 2, xtol=1e-15)):.10f} deg")
    io = np.deg2rad(np.linspace(0, 90, 181)); dd = 2 * li2(np.tan(io / 2) ** 2).real
    print(f"   on a 0.5 deg grid of iota: smallest first difference of K(z,z) {np.diff(dd).min():.2e}, smallest second difference {np.diff(dd, 2).min():.2e}")

    print("\n9. exterior monotonicity: D_i(y) = K(a, a) for a cone point at latitude above the turning latitude")
    for inc in (0.0, 30.0, 45.0, 82.6):
        lats = np.linspace(min(inc, 180 - inc) + 0.5, 89.5, 12); D = np.array([kernel(unit(l, 0), unit(l, 0), inc_deg=inc) for l in lats])
        line = f"   i = {inc:4.1f}: latitudes {lats[0]:.1f} ... {lats[-1]:.1f}: D from {D[0, 0]:.6f} to {D[-1, 0]:.6f}, largest step {np.diff(D[:, 0]).max():+.2e} (negative = decreasing); spread of the zonal part {np.ptp(D[:, 1]):.1e}"
        if inc == 0.0:
            y = np.sin(np.deg2rad(lats)); line += f"; largest difference from 2 Li2((1 - y)/(1 + y)) {np.abs(D[:, 0] - 2 * li2((1 - y) / (1 + y)).real).max():.1e}"
        print(line)
