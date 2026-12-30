"""Checks of the derivative of the kernel diagonal D(t) near the turning latitude t = b.

1. D'(t) of occupancy_diagonal.py against a central difference of the kernel quadrature of occupancy_kernel.py.
2. Slope at the turning latitude, D'(b) = 4 E[ln(1 - exp(-2 (b - T)))] < 0.
3. Outside the band: (D'(b + d) - D'(b)) / sqrt(d) against 8 pi c_i.
4. Inside the band: with R_int(d) = (D'(b - d) - D'(b)) / sqrt(d), the ratio R_int(d) / ln(1/d) against 16 c_i, and the slope
   (R_int(d / 10) - R_int(d)) / ln(10) of R_int in ln(1/d) against 16 c_i.
c_i = sqrt(1 - s^2) / (pi sqrt(2 s)) is the coefficient of the endpoint density of T = artanh(s sin u).
5. Equatorial curvature kappa, the second derivative of D at t = 0: closed form against the regularized integral for
   its azimuthal part, against D'(t) / t at small t, and against second differences of the kernel quadrature.
6. Fourth derivative gamma of D at t = 0: closed form against the cutoff form of its azimuthal part, against
   6 (D'(t) / t - kappa) / t^2, and against fourth differences of the kernel quadrature.
7. Critical inclination, where kappa = 0, and the quantities of the bifurcation there.
8. Stationary points next to the critical inclination: root of D'(t) = 0 against the leading-order branch.
9. Near-polar orbits, beta = artanh(s) large: the slope scaled by c_i at t = beta - a / beta^2, its zonal part against
   16 sqrt(a) and its azimuthal part against -4 sqrt(2) pi; the stationary point next to the turning latitude,
   beta^2 (beta - t) against pi^2 / 8, and its distance from the turning latitude in degrees.
10. Sign changes of D' on a grid of t in (0, beta] for a range of inclinations.
11. The slope in the phase coordinate, S_s(a) = D'(t) / 4 with tanh(t) = s sin(a): closed form against dprime, its
    second derivative in a against the formula (symbolically and by differences), and the Bernstein form of
    cos(a) (1 - s^2 sin^2 a)^2 S'' (symbolically, modulo sin^2 + cos^2 = 1).
12. Signs: the five Bernstein coefficients on a grid of a, the rational comparisons used in the proof of their signs,
    and S'' on a grid of (s, a).
13. The stationary point inside the band from the zero of S_s, and the equatorial and polar values of the diagonal.
14. The diagonal at the equator, D^e(s), and at the pole, D^p(s): D^e against the kernel quadrature, d/ds D^e against differences
    and against the bound -2 (1 - ln 2) / pi, and the crossing D^e = D^p.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_diagonal_check.py.  Needs mpmath and sympy.
"""
import numpy as np
import mpmath as mp
from numerics.conformal.checks.occupancy_kernel import kernel, unit
from numerics.conformal.checks.occupancy_diagonal import dprime, coefficient, kappa, kappa_prime, gamma, critical, w2_regularized, w4_cutoff, h0h2, M, psi, dprime_scaled, layer_root, slope_phase, slope_phase_dd, bernstein, diagonal_equator, diagonal_equator_prime, diagonal_pole, crossing

INCS = (5.0, 45.0, 82.6)
OFFS = [10.0 ** (-k) for k in range(1, 11)]

if __name__ == "__main__":
    f = lambda x, n=9: mp.nstr(x, n)
    print("1. D'(t) against the central difference (D(t + h) - D(t - h)) / (2 h), h = 1e-4, of the kernel quadrature")
    def D(inc, t):
        y = np.tanh(t); a = np.array([np.sqrt(1 - y * y), 0.0, y]); return kernel(a, a, inc_deg=inc)[0]
    worst = 0.0
    for inc in INCS:
        b = float(mp.atanh(mp.sin(mp.radians(inc))))
        for frac in (0.0, 0.3, 0.8, 1.2, 2.0):
            t = frac * b; fd = (D(inc, t + 1e-4) - D(inc, t - 1e-4)) / 2e-4; an = float(dprime(inc, t - b)[0]); worst = max(worst, abs(fd - an))
            print(f"   iota = {inc:4.1f}, t = {frac:.1f} b: D' = {an:+.9f}, central difference {fd:+.9f}, difference {fd - an:+.1e}")
    print(f"   largest difference {worst:.1e}")

    print("\n2. slope at the turning latitude and the coefficients of the two expansions")
    d0 = {}
    for inc in INCS:
        d0[inc] = dprime(inc, 0); c = coefficient(inc)
        print(f"   iota = {inc:4.1f}: b = {f(mp.atanh(mp.sin(mp.radians(inc))))}, D'(b) = {f(d0[inc][0], 12)} (zonal {f(d0[inc][1], 3)}), c_i = {f(c, 10)}, 8 pi c_i = {f(8 * mp.pi * c, 10)}, 16 c_i = {f(16 * c, 10)}")

    print("\n3. outside the band: R_ext(d) = (D'(b + d) - D'(b)) / sqrt(d), and (R_ext - 8 pi c_i) / sqrt(d)")
    for inc in INCS:
        lim = 8 * mp.pi * coefficient(inc); print(f"   iota = {inc:4.1f}, 8 pi c_i = {f(lim, 10)}")
        for d in OFFS:
            R = (dprime(inc, d)[0] - d0[inc][0]) / mp.sqrt(d)
            print(f"      d = {d:.0e}: R_ext = {f(R, 10)}, (R_ext - limit) / sqrt(d) = {f((R - lim) / mp.sqrt(d), 6)}")

    print("\n4. inside the band: R_int(d) = (D'(b - d) - D'(b)) / sqrt(d); ratio = R_int(d) / ln(1/d); slope = (R_int(d / 10) - R_int(d)) / ln 10")
    for inc in INCS:
        lim = 16 * coefficient(inc); print(f"   iota = {inc:4.1f}, 16 c_i = {f(lim, 10)}")
        g = [(dprime(inc, -d)[0] - d0[inc][0]) / mp.sqrt(d) for d in OFFS]
        for k, d in enumerate(OFFS):
            slope = f((g[k + 1] - g[k]) / mp.log(10), 9) if k + 1 < len(OFFS) else "-"
            print(f"      d = {d:.0e}: R_int = {f(g[k], 9)}, ratio = {f(g[k] / mp.log(1 / mp.mpf(d)), 8)}, slope = {slope}, R_int - 16 c_i ln(1/d) = {f(g[k] - lim * mp.log(1 / mp.mpf(d)), 8)}")

    def beta(inc): return mp.atanh(mp.sin(mp.radians(inc)))
    def dp(inc, t): return dprime(inc, mp.mpf(t) - beta(inc))[0]                 # D'(t), |t| < beta
    sc, ic = critical()
    INC2 = (5.0, 15.0, float(ic), 30.0, 45.0, 60.0, 82.6)

    print("\n5. equatorial curvature kappa = -2 + 4 h0 (2 ln(4 s) - M), the second derivative of D at t = 0")
    for inc in INC2:
        k, kv, kw = kappa(inc); wr = w2_regularized(inc)
        q = [dp(inc, t) / mp.mpf(t) for t in ("1e-2", "1e-3", "1e-4")]
        fd = [(D(inc, hh) - 2 * D(inc, 0.0) + D(inc, -hh)) / hh**2 for hh in (4e-3, 2e-3)]
        print(f"   iota = {inc:7.4f}: kappa = {f(k, 12)} = zonal {f(kv, 10)} + azimuthal {f(kw, 10)}; regularized azimuthal integral differs by {f(wr - kw, 2)};")
        print(f"      D'(t)/t - kappa at t = 1e-2, 1e-3, 1e-4: {f(q[0] - k, 3)}, {f(q[1] - k, 3)}, {f(q[2] - k, 3)}; second difference of the kernel, h = 4e-3, 2e-3, minus kappa: {fd[0] - float(k):+.1e}, {fd[1] - float(k):+.1e}")

    print("\n6. fourth derivative gamma = -24 h0^2 - 4 h0 + 4 h2 (2 ln(4 s) - M - 4) of D at t = 0")
    for inc in INC2:
        g, gv, gw = gamma(inc); k = kappa(inc)[0]
        cut = [w4_cutoff(inc, e) - gw for e in ("1e-2", "1e-3", "1e-4")]
        q = [6 * (dp(inc, t) / mp.mpf(t) - k) / mp.mpf(t) ** 2 - g for t in ("1e-2", "1e-3", "1e-4")]
        d4 = [(D(inc, 2 * hh) - 4 * D(inc, hh) + 6 * D(inc, 0.0) - 4 * D(inc, -hh) + D(inc, -2 * hh)) / hh**4 for hh in (2e-2, 1e-2)]
        print(f"   iota = {inc:7.4f}: gamma = {f(g, 12)} = zonal {f(gv, 10)} + azimuthal {f(gw, 10)};")
        print(f"      cutoff form of the azimuthal part minus closed form at eps = 1e-2, 1e-3, 1e-4: {f(cut[0], 3)}, {f(cut[1], 3)}, {f(cut[2], 3)};")
        print(f"      6 (D'(t)/t - kappa) / t^2 - gamma at t = 1e-2, 1e-3, 1e-4: {f(q[0], 3)}, {f(q[1], 3)}, {f(q[2], 3)}; fourth difference of the kernel, h = 2e-2, 1e-2, minus gamma: {d4[0] - float(g):+.1e}, {d4[1] - float(g):+.1e}")

    print("\n7. critical inclination: psi(s) = 2 ln(4 s) - M(s) - pi s / 2 = 0")
    h0, h2 = h0h2(sc); g, gv, gw = gamma(ic); kp = kappa_prime(ic); C = mp.sqrt(-6 * kp / g)
    for name, val in (("s_*", sc), ("iota_* [deg]", ic), ("beta_*", mp.atanh(sc)), ("h0", h0), ("h2", h2), ("kappa(iota_*)", kappa(ic)[0]), ("zonal part of gamma", gv), ("azimuthal part of gamma", gw),
                      ("gamma(iota_*)", g), ("-24 h0^2 - 4 h0 + (2 pi s - 16) h2", -24 * h0**2 - 4 * h0 + (2 * mp.pi * sc - 16) * h2), ("kappa'(iota_*) [per rad]", kp),
                      ("kappa' by central difference, 1e-6 deg", (kappa(ic + mp.mpf("1e-6"))[0] - kappa(ic - mp.mpf("1e-6"))[0]) / mp.radians(mp.mpf("2e-6"))),
                      ("C = sqrt(-6 kappa' / gamma)", C), ("C sqrt(180 / pi) [deg per sqrt(deg)]", C * mp.sqrt(180 / mp.pi))):
        print(f"   {name} = {f(val, 15)}")
    grid = [mp.mpf(k) / 200 for k in range(1, 201)]; Bv = [psi(x) for x in grid]
    d2 = [Bv[k - 1] - 2 * Bv[k] + Bv[k + 1] for k in range(1, 199)]; changes = sum(1 for k in range(199) if Bv[k] * Bv[k + 1] < 0)
    print(f"   psi on s = 0.005 ... 1: sign changes {changes}; largest second difference {f(max(d2), 3)} (negative = concave); psi(0.5) = {f(psi(mp.mpf(1) / 2), 8)}, psi(1) = {f(psi(mp.mpf(1)), 8)}")
    gs = [gamma(k)[0] for k in range(1, 90)]
    print(f"   gamma at iota = 1 ... 89 deg: negative at {sum(1 for x in gs if x < 0)} of 89 integer degrees; largest value {f(max(gs), 6)} at {1 + gs.index(max(gs))} deg")

    print("\n8. stationary points next to the critical inclination; latitude phi = asin(tanh t) in degrees")
    for dl in (-1.0, -0.1):
        inc = ic + dl; ts = [k * beta(inc) / 10 for k in range(1, 10)]
        print(f"   iota = iota_* {dl:+.1f} deg: kappa = {f(kappa(inc)[0], 6)}; D'(t) at t = 0.1 beta ... 0.9 beta all negative: {all(dp(inc, t) < 0 for t in ts)}")
    for dl in ("1", "0.3", "0.1", "0.03", "0.01", "0.001"):
        inc = ic + mp.mpf(dl); t0 = C * mp.sqrt(mp.radians(mp.mpf(dl)))
        tr = mp.findroot(lambda t: dp(inc, t), (t0 * mp.mpf("0.7"), t0 * mp.mpf("1.3")), solver="anderson", tol=1e-22)
        hh = tr * mp.mpf("1e-5"); curv = (dp(inc, tr + hh) - dp(inc, tr - hh)) / (2 * hh); k = kappa(inc)[0]
        phi = mp.degrees(mp.asin(mp.tanh(tr))); lead = C * mp.sqrt(180 / mp.pi) * mp.sqrt(mp.mpf(dl))
        print(f"   iota = iota_* + {dl} deg: t = {f(tr, 10)}, residual {f(dp(inc, tr), 2)}; phi = {f(phi, 9)}, leading order {f(lead, 9)}, ratio {f(phi / lead, 8)}; second derivative at t {f(curv, 8)}, -2 kappa = {f(-2 * k, 8)}, ratio {f(curv / (-2 * k), 8)}")

    print("\n9. near-polar orbits: slope / c_i at t = beta - a / beta^2; limits: zonal 16 sqrt(a), azimuthal -4 sqrt(2) pi =", f(-4 * mp.sqrt(2) * mp.pi, 12))
    b3 = mp.mpf(3); i3 = mp.degrees(mp.asin(mp.tanh(b3)))
    print(f"   beta = 3 (iota = {f(i3, 10)}): largest difference between dprime_scaled and dprime / c_i at delta = 0, 0.01, 0.2: "
          f"{f(max(abs(dprime_scaled(b3, d)[0] - dprime(i3, -mp.mpf(d))[0] / coefficient(i3)) for d in ('0', '0.01', '0.2')), 2)}")
    BETAS = (3, 5, 10, 20, 50, 100, 1000, 10000); AS = ("0", "0.5", "1.2337005501361697", "2", "4")
    for be in BETAS:
        be = mp.mpf(be); row = []
        for a in AS:
            tot, zo, az = dprime_scaled(be, mp.mpf(a) / be**2)
            row.append(f"a = {mp.nstr(mp.mpf(a), 5)}: zonal / (16 sqrt a) = {f(zo / (16 * mp.sqrt(mp.mpf(a))), 6) if a != '0' else '-'}, azimuthal - limit = {f(az + 4 * mp.sqrt(2) * mp.pi, 5)}, total = {f(tot, 6)}")
        print(f"   beta = {mp.nstr(be, 6)}:"); [print("      " + r) for r in row]
    print("   stationary point next to the turning latitude: a = beta^2 (beta - t); gap = iota - phi in degrees; pi^2 / 8 =", f(mp.pi**2 / 8, 12))
    for be in BETAS:
        be = mp.mpf(be); a, res = layer_root(be); dl = a / be**2
        gap = mp.atan(mp.sinh(be)) - mp.atan(mp.sinh(be - dl)) if be < 30 else 2 * mp.exp(-be) * mp.expm1(dl)        # phi = gd(t) = atan(sinh t)
        lead = mp.pi**2 * mp.sech(be) / (8 * be**2); colat = mp.pi / 2 - mp.atan(mp.sinh(be)) if be < 30 else 2 * mp.exp(-be)
        hh = dl * mp.mpf("1e-4"); sl = (dprime_scaled(be, dl - hh)[0] - dprime_scaled(be, dl + hh)[0]) / (2 * hh)
        print(f"   beta = {mp.nstr(be, 6)}: a = {f(a, 12)}, residual {f(res, 2)}, pi^2/8 - a = {f(mp.pi**2 / 8 - a, 6)}, times beta / ln(beta) = {f((mp.pi**2 / 8 - a) * be / mp.log(be), 6)}; "
              f"derivative of the scaled slope in t there {f(sl, 4)}; gap = {f(mp.degrees(gap), 6)} deg = {f(gap / lead, 6)} of pi^2 cos(iota) / (8 beta^2); 90 deg - iota = {f(mp.degrees(colat), 6)} deg")

    print("\n10. sign changes of D' on t = k beta / 60, k = 1 ... 60")
    for inc in (2.0, 5.0, 10.0, 15.0, 20.0, 21.0, 21.7, 21.9, 22.0, 23.0, 25.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 85.0, 88.0, 89.0, 89.9):
        be = beta(inc); vals = [dprime(inc, (mp.mpf(k) / 60 - 1) * be)[0] for k in range(1, 61)]
        sg = [1 if x > 0 else -1 for x in vals]; ch = [k + 1 for k in range(59) if sg[k] != sg[k + 1]]
        where = f"between t / beta = {ch[0] / 60:.4f} and {(ch[0] + 1) / 60:.4f}" if len(ch) == 1 else ("none" if not ch else str(ch))
        print(f"   iota = {inc:5.1f}: sign at k = 1: {'+' if sg[0] > 0 else '-'}, at k = 60: {'+' if sg[-1] > 0 else '-'}; sign changes: {len(ch)} ({where})")

    import sympy as sp
    from fractions import Fraction as Fr
    print("\n11. slope in the phase coordinate: S_s(a) = D'(t) / 4, tanh(t) = s sin(a)")
    worst = [mp.mpf(0)] * 3
    for inc in (5.0, 21.0, 30.0, 45.0, 60.0, 82.6, 89.0):
        s = mp.sin(mp.radians(inc)); be = beta(inc)
        for a in ("0.05", "0.4", "0.8", "1.2", "1.5", "1.5707"):
            a = mp.mpf(a); S = slope_phase(s, a); ref = dprime(inc, mp.atanh(s * mp.sin(a)) - be)[0] / 4
            hh = mp.mpf("1e-7") if a < 1.57 else mp.mpf("1e-9"); dd = (slope_phase(s, a + hh) - 2 * S + slope_phase(s, a - hh)) / hh**2; an = slope_phase_dd(s, a)
            B = bernstein(a); P = sum(B[k] * mp.binomial(4, k) * s**k * (1 - s) ** (4 - k) for k in range(5)) / (mp.cos(a) * (1 - (s * mp.sin(a)) ** 2) ** 2)
            worst = [max(worst[0], abs(S - ref)), max(worst[1], abs(dd / an - 1)), max(worst[2], abs(P / an - 1))]
    print(f"   7 inclinations x 6 phases: largest |S - D'/4| = {f(worst[0], 2)}; largest relative difference of the second difference of S from the formula for S'' = {f(worst[1], 2)}; of the Bernstein form from S'' = {f(worst[2], 2)}")
    print(f"   S_s(0) at s = 0.3, 0.9: {f(slope_phase('0.3', 0), 2)}, {f(slope_phase('0.9', 0), 2)};  S_s(pi/2) - D'(beta)/4 at 45 deg: {f(slope_phase(mp.sin(mp.radians(45)), mp.pi / 2) - d0[45.0][0] / 4, 2)}")
    for inc in (10.0, 45.0):
        s = mp.sin(mp.radians(inc)); print(f"   iota = {inc}: S(a)/a at a = 1e-6 minus s kappa / 4 = {f(slope_phase(s, mp.mpf('1e-6')) / mp.mpf('1e-6') - s * kappa(inc)[0] / 4, 2)}")
    sa, ss, pi_ = sp.symbols("a s", positive=True) + (sp.pi,)
    Lf, Rf = sp.Function("L")(sa), sp.Function("R")(sa); Cf = sp.Function("Cl")(sa)                 # L = F(pi/2 + a), R = F(pi/2 - a), Cl = Cl2(pi - 2a)
    y_, z_ = ss * sp.sin(sa), ss * sp.cos(sa); p_ = sp.Rational(1, 2) + sa / pi_; q_ = 1 - p_
    rules = {sp.Derivative(Lf, sa): sp.log(1 - y_) / pi_, sp.Derivative(Rf, sa): -sp.log(1 + y_) / pi_, sp.Derivative(Cf, sa): 2 * sp.log(2 * sp.cos(sa))}
    S_ = (p_ - q_) * sp.log(ss) + 2 / pi_ * Cf - p_**2 * sp.log(1 + y_) + q_**2 * sp.log(1 - y_) - p_ * Lf + q_ * Rf
    S2 = sp.diff(sp.diff(S_, sa).subs(rules), sa).subs(rules)
    box = -4 / pi_ * sp.tan(sa) + z_ / pi_ * ((1 + 3 * q_) / (1 - y_) - (1 + 3 * p_) / (1 + y_)) + p_**2 * (y_ + ss**2) / (1 + y_) ** 2 + q_**2 * (y_ - ss**2) / (1 - y_) ** 2
    resid = sp.simplify(S2 - box); num = [abs(sp.N((S2 - box).subs({ss: x, sa: w}), 30)) for x, w in ((sp.Rational(3, 10), sp.Rational(1, 5)), (sp.Rational(7, 10), 1), (sp.Rational(99, 100), sp.Rational(3, 2)))]
    print(f"   symbolic: second derivative of the closed form minus the formula for S'' simplifies to {resid}; at three rational points its absolute value is at most {max(num):.1e}")
    u_, v_, m_, r_ = sp.symbols("u v m r")
    pp, qq, yy, zz = (1 + m_) / 2, (1 - m_) / 2, ss * u_, ss * v_
    Ppoly = sp.expand(sp.cancel(v_ * (1 - yy**2) ** 2 * (-4 * r_ * u_ / v_ + zz * r_ * ((1 + 3 * qq) / (1 - yy) - (1 + 3 * pp) / (1 + yy)) + pp**2 * (yy + ss**2) / (1 + yy) ** 2 + qq**2 * (yy - ss**2) / (1 - yy) ** 2)))
    w_ = 1 + m_**2
    Bs = [-4 * r_ * u_, -4 * r_ * u_ - sp.Rational(3, 4) * r_ * m_ * v_**2 + w_ * u_ * v_ / 8,
          -r_ * u_ * (sp.Rational(19, 6) - u_**2 / 2) - sp.Rational(3, 2) * r_ * m_ * v_**2 + w_ * u_ * v_ / 4 + m_ * v_ * (sp.Rational(1, 6) - u_**2 / 3),
          v_ * (w_ * u_ * (1 + u_**2) / 8 + m_ * (sp.Rational(1, 2) - u_**2)) - r_ * v_**2 * (sp.Rational(3, 2) * u_ + sp.Rational(3, 4) * m_ * (3 - u_**2)),
          v_**3 * (m_ - w_ * u_ / 2 - r_ * v_ * (3 * m_ - u_))]
    diffp = sp.expand(Ppoly - sum(Bs[k] * sp.binomial(4, k) * ss**k * (1 - ss) ** (4 - k) for k in range(5)))
    red = sp.rem(diffp, u_**2 + v_**2 - 1, v_)                                                   # reduce modulo v^2 = 1 - u^2
    print(f"   symbolic: degree in s of v (1 - s^2 u^2)^2 S'' is {sp.degree(Ppoly, ss)}; that polynomial minus the Bernstein form, reduced modulo u^2 + v^2 = 1, is {sp.expand(red)}")

    print("\n12. signs of the Bernstein coefficients and of S''")
    grid = [mp.pi / 2 * k / 2000 for k in range(1, 2000)]; Bg = [bernstein(a) for a in grid]
    for k in range(5):
        col = [b[k] / (mp.sin(a) * (mp.cos(a) ** 3 if k == 4 else mp.cos(a) ** 2 if k == 3 else 1)) for a, b in zip(grid, Bg)]
        print(f"   B_{k} on a = k pi / 4000, k = 1 ... 1999: largest value {f(max(b[k] for b in Bg), 4)}; largest of B_{k} / (sin a{' cos^3 a' if k == 4 else ' cos^2 a' if k == 3 else ''}) = {f(max(col), 5)}")
    PI_LO, PI_HI, R2_HI = Fr(3), Fr(22, 7), Fr(99, 70)                                           # 3 < pi < 22/7, sqrt 2 < 99/70
    assert PI_LO < Fr(314159, 100000) < PI_HI and R2_HI**2 > 2
    r_lo, r_hi = 1 / PI_HI, 1 / PI_LO
    tests = (("B_1: 4 r > 1/4", 4 * r_lo - Fr(1, 4)), ("B_2: 8 r / 3 > 2/3", Fr(8, 3) * r_lo - Fr(2, 3)), ("B_3, a <= pi/4: 3 r / 2 + 3 r^2 > 5/8", Fr(3, 2) * r_lo + 3 * r_lo**2 - Fr(5, 8)),
             ("B_3, a >= pi/4: (3 / (2 sqrt 2) + 3/4) r > 9/16", (Fr(3, 2) / R2_HI + Fr(3, 4)) * r_lo - Fr(9, 16)), ("B_4, a <= pi/4: r (6 r - 1) > 1/4", r_lo * (6 * r_lo - 1) - Fr(1, 4)),
             ("B_4, a >= pi/4: 6 - 2 sqrt 2 > pi", 6 - 2 * R2_HI - PI_HI), ("m / u at pi/4 below 3/4: sqrt 2 > 4/3", Fr(2) - Fr(4, 3) ** 2))
    for name, margin in tests: print(f"   {name}: margin with 3 < pi < 22/7 and sqrt 2 < 99/70 is {margin} = {float(margin):+.4f}")
    worst = max(slope_phase_dd(mp.mpf(i) / 50, mp.pi / 2 * k / 100) for i in range(1, 50) for k in range(1, 100))
    print(f"   S'' on s = 0.02 ... 0.98, a = pi/200 ... 99 pi/200: largest value {f(worst, 5)}")

    print("\n13. stationary point inside the band, from the zero of S_s; values of the diagonal at the equator and at the pole")
    for inc in (22.0, 23.0, 25.0, 30.0, 40.0, 45.0, 50.0, 60.0, 70.0, 80.0, 82.6, 85.0, 88.0, 89.0, 89.9):
        s = mp.sin(mp.radians(inc)); a = mp.findroot(lambda x: slope_phase(s, x), (mp.mpf("0.01"), mp.pi / 2 - mp.mpf("1e-9")), solver="anderson", tol=1e-22)
        y = s * mp.sin(a); t = mp.atanh(y); lat = mp.degrees(mp.asin(y)); hh = mp.mpf("1e-6")
        Dq = lambda la: kernel(unit(float(la), 0.0), unit(float(la), 0.0), inc_deg=inc)[0]
        print(f"   iota = {inc:5.1f}: phase {f(a, 10)}, latitude {f(lat, 10)} deg, t / beta = {f(t / beta(inc), 8)}, S' there {f((slope_phase(s, a + hh) - slope_phase(s, a - hh)) / (2 * hh), 6)}, "
              f"D'(t) by dprime {f(dp(inc, t), 2)}; D at the maximum {Dq(lat):.6f}, at the equator {Dq(0.0):.6f}, at the pole {float(2 * mp.polylog(2, mp.tan(mp.radians(inc) / 2) ** 2)):.6f}")
    for inc in (2.0, 5.0, 10.0, 15.0, 20.0, 21.7):
        Dq0 = kernel(unit(0.0, 0.0), unit(0.0, 0.0), inc_deg=inc)[0]
        print(f"   iota = {inc:5.1f}: S(a)/a at a = 1e-6: {f(slope_phase(mp.sin(mp.radians(inc)), mp.mpf('1e-6')) / mp.mpf('1e-6'), 6)} (no zero of S inside the band); D at the equator {Dq0:.6f}, at the pole {float(2 * mp.polylog(2, mp.tan(mp.radians(inc) / 2) ** 2)):.6f}")

    print("\n14. the diagonal at the equator, D^e(s), and at the pole, D^p(s) = 2 Li2(tan^2(iota / 2)); s = sin(iota)")
    bound = -2 * (1 - mp.log(2)) / mp.pi; worst = 0.0
    for inc in (0.0, 15.0, 30.0, 45.0, 60.0, 65.0, 75.0, 82.6, 90.0):
        s = mp.sin(mp.radians(inc)); e, ev, ew = diagonal_equator(s); eq = kernel(unit(0.0, 0.0), unit(0.0, 0.0), inc_deg=inc)[0]; worst = max(worst, abs(float(e) - eq))
        print(f"   iota = {inc:4.1f}: D^e = {f(e, 10)} = zonal {f(ev, 9)} + azimuthal {f(ew, 9)}; kernel quadrature at the equator differs by {float(e) - eq:+.1e}; D^p = {f(diagonal_pole(s), 10)}")
    print(f"   largest |D^e - kernel quadrature| = {worst:.1e};  D^e(0) - pi^2/3 = {f(diagonal_equator(0)[0] - mp.pi**2 / 3, 2)},  D^p(1) - pi^2/3 = {f(diagonal_pole(1) - mp.pi**2 / 3, 2)},  D^e(1) = {f(diagonal_equator(1)[0], 15)}")
    print(f"   derivative in s; bound -2 (1 - ln 2) / pi = {f(bound, 10)}")
    for sv in ("0.01", "0.1", "0.3", "0.5", "0.7", "0.9", "0.99", "0.999"):
        sv = mp.mpf(sv); d, dv, dw = diagonal_equator_prime(sv); hh = mp.mpf("1e-8"); fd = (diagonal_equator(sv + hh)[0] - diagonal_equator(sv - hh)[0]) / (2 * hh)
        print(f"   s = {mp.nstr(sv, 3)}: d/ds D^e = {f(d, 10)} = zonal {f(dv, 8)} + azimuthal {f(dw, 8)}; central difference of D^e differs by {f(fd - d, 2)}; d/ds D^e - bound = {f(d - bound, 6)}")
    dgrid = [diagonal_equator_prime(mp.mpf(k) / 200)[0] for k in range(1, 200)]
    print(f"   d/ds D^e on s = 0.005 ... 0.995: largest value {f(max(dgrid), 8)} at s = {(1 + dgrid.index(max(dgrid))) / 200}; bound exceeded at {sum(1 for x in dgrid if x > bound)} of 199 points")
    sg, ig = crossing(); eg = diagonal_equator(sg)[0]
    for name, val in (("s_g", sg), ("iota_g [deg]", ig), ("D^e(s_g)", eg), ("D^p(s_g)", diagonal_pole(sg)), ("D^e - D^p at s_g", eg - diagonal_pole(sg)), ("d/ds D^e at s_g", diagonal_equator_prime(sg)[0]),
                      ("d/ds D^p at s_g by central difference", (diagonal_pole(sg + mp.mpf("1e-8")) - diagonal_pole(sg - mp.mpf("1e-8"))) / mp.mpf("2e-8")), ("iota_g - iota_* [deg]", ig - ic)):
        print(f"   {name} = {f(val, 16)}")
    for inc in (float(ic), 40.0, float(ig) - 0.01, float(ig) + 0.01, 80.0):
        s = mp.sin(mp.radians(inc)); print(f"   iota = {inc:9.5f}: D^e - D^p = {f(diagonal_equator(s)[0] - diagonal_pole(s), 8)}")
