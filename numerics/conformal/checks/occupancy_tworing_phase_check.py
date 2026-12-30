"""Checks of the phase form of the first variation of the two-ring family (occupancy_tworing_phase.py) and of the
count of stationary members for s <= 1/5.

1. The signed logarithmic potential against its closed form.
2. The normalized slope G(w) against F_s'(t(w)) / p from occupancy_tworing.py; the end values pi s Lambda / 2 and F_s'(beta).
3. The five parts of G'(w) against a central difference of G, and each part against its bound.
4. The coefficient bound(s): value at 1/5, the rational bounds, monotonicity; G'(w) / w on a grid for s <= 1/5.
5. Stationary members for s <= 1/5: number of sign changes of G, the root, F_s'' there, agreement with the scan of occupancy_tworing.py.
6. Observations outside the certified range: the largest G'(w) / w on a grid; sign changes of G near s_+.
7. F_s(0) against V_s(A_M) for s_- < s <= s_+, with the bounds used in the proof that F_s(0) > V_s(A_M) for s <= 2/5.
8. The range s <= 1/3: G'(w) / w against bound1(s) - 2/3.
9. The interval functions of formalization/crossing/check_certificate.py on thin rectangles against the floating-point G and G'.
10. The analytic bounds of the certificate on grids: G(w) - G(0) - C w^2 on 0 < w <= 1/4 and G'(w) on 3/2 <= w < pi/2.
11. Stationary members for 1/5 < s <= s_+: sign changes of G on a grid and the root.
12. The interval functions of formalization/crossing/check_supercritical.py on thin rectangles against the floating-point G, G' and G'/w.
13. s > s_+: G'(w) / w on 0 < w <= 3/4, G at 3/4, the two roots and G' there; G' on 3/2 <= w < pi/2 against its bound.
14. The interval bounds of formalization/crossing/check_transition.py against floating values of F_hat(s, w) - V_s(A_M).
15. The gap F_s(t_c) - V_s(A_M) of the finite candidate: its values, its zero, its derivative in s against the bound -1/100,
    and the parts of the derivative at fixed phase against their bounds.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_tworing_phase_check.py.
"""
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import brentq
from numerics.conformal.checks import occupancy_square as sq
from numerics.conformal.checks import occupancy_tworing as tw
from numerics.conformal.checks import occupancy_tworing_phase as ph

PI = np.pi
S_MINUS, S_PLUS = 0.0930586369479, 0.6943850481663
WS = [0.02, 0.2, 0.6, 1.0, 1.3, 1.5, 1.56]
GRID = np.linspace(0, PI / 2, 42)[1:-1]

if __name__ == "__main__":
    print("1. E[sgn(y - X) ln(4 |X - y|)]: quadrature minus p ln(2 s) + (2 / pi) Cl2(pi - 2 w)")
    print("   largest |difference| over s in (0.05, 0.2, 0.7, 0.99), w in", WS, f": {max(abs(np.subtract(*ph.signed_log_potential(s, w))) for s in (0.05, 0.2, 0.7, 0.99) for w in WS):.1e}")

    print("\n2. G(w) against F_s'(t(w)) / p")
    for s in (0.05, S_MINUS, 0.15, 0.2, 0.5, S_PLUS, 0.9, 0.99):
        d = [abs(ph.normalized_slope(s, w) - tw.slope(s, ph.t_of(s, w)) / (2 * w / PI)) for w in WS]
        beta = np.arctanh(s)
        print(f"   s = {s:.6f}: largest |difference| {max(d):.1e}; G(1e-4) = {ph.normalized_slope(s, 1e-4):+.8f}, pi s Lambda / 2 = {PI * s * sq.Lam(s) / 2:+.8f}; "
              f"G(pi/2 - 1e-7) = {ph.normalized_slope(s, PI / 2 - 1e-7):+.8f}, F_s'(beta) = {tw.slope(s, beta):+.8f}")

    print("\n3. G'(w): sum of the five parts against a central difference (step 1e-5); largest part minus its bound (negative: bound holds)")
    names = ("Clausen", "regular", "ordinate", "zonal", "hyperbolic")
    for s in (0.05, 0.2, 0.5, 0.9):
        dif, slack = 0.0, np.full(5, -np.inf)
        for w in WS[:-1]:
            parts = ph.normalized_slope_derivative(s, w); fd = (ph.normalized_slope(s, w + 1e-5) - ph.normalized_slope(s, w - 1e-5)) / 2e-5
            dif = max(dif, abs(parts.sum() - fd)); slack = np.maximum(slack, parts - ph.part_bounds(s, w))
        print(f"   s = {s}: largest |sum - difference quotient| {dif:.1e}; " + ", ".join(f"{n} {v:+.2e}" for n, v in zip(names, slack)))

    print("\n4. the coefficient in G'(w) <= w (-2/3 + bound(s))")
    print(f"   bound(1/5) = {ph.bound(0.2):.16f}; 2/3 - bound(1/5) = {2 / 3 - ph.bound(0.2):.6f}; increasing on s = 0.001 ... 0.999: {all(np.diff([ph.bound(x) for x in np.linspace(0.001, 0.999, 999)]) > 0)}")
    s = Fr(1, 5); t1 = 4 * s / (3 * (1 - s * s)); t2 = 6 * s * s / (1 - s * s) ** 2; t3 = Fr(4, 6) * (s**4 / (1 - s**4) + 2 * s**6 / (1 - s**4) ** 2)
    print(f"   with pi < 4, exact rationals at s = 1/5: {t1} = 5/18: {t1 == Fr(5, 18)}; {t2} = 25/96: {t2 == Fr(25, 96)}; {t3} < 1/500: {t3 < Fr(1, 500)}; 5/18 + 25/96 + 1/500 = {Fr(5, 18) + Fr(25, 96) + Fr(1, 500)} < 2/3: {Fr(5, 18) + Fr(25, 96) + Fr(1, 500) < Fr(2, 3)}")
    for s in (0.02, 0.05, S_MINUS, 0.15, 0.2):
        r = [ph.normalized_slope_derivative(s, w).sum() / w for w in GRID]
        print(f"   s = {s:.6f}: G'(w) / w on 40 phases between {min(r):+.4f} and {max(r):+.4f}; certificate -2/3 + bound = {-2 / 3 + ph.bound(s):+.4f}")

    print("\n5. stationary members, s <= 1/5")
    for s in (0.03, 0.06, 0.09, S_MINUS - 1e-4, S_MINUS + 1e-4, 0.094, 0.1, 0.12, 0.15, 0.18, 0.2):
        g = [ph.normalized_slope(s, w) for w in GRID]; ch = [k for k in range(len(g) - 1) if g[k] * g[k + 1] < 0]
        ws = [1e-3] + list(GRID); g0 = ph.normalized_slope(s, 1e-3)
        if g0 > 0 and g[0] < 0: ch = ["first"]
        line = f"   s = {s:.6f} ({np.degrees(np.arcsin(s)):.3f} deg): G(0) = {PI * s * sq.Lam(s) / 2:+.6f}, sign changes {len(ch)}"
        if ch:
            lo, hi = (1e-3, GRID[0]) if ch == ["first"] else (GRID[ch[0]], GRID[ch[0] + 1])
            w0 = brentq(lambda w: ph.normalized_slope(s, w), lo, hi, xtol=1e-14); t0 = ph.t_of(s, w0)
            e2 = (2 * w0 / PI) * ph.normalized_slope_derivative(s, w0).sum() / (s * np.cos(w0) / (1 - (s * np.sin(w0)) ** 2)); h = min(1e-4, t0 / 20)
            fd = (tw.slope(s, t0 + h) - tw.slope(s, t0 - h)) / (2 * h); scan = tw.stationary_points(s, n=100)
            line += f"; root w = {w0:.8f}, t = {t0:.8f}, rings at {tw.latitude(t0):.4f} deg; F_s'' = p G' / t' = {e2:+.6f}, difference quotient of F_s' {fd:+.6f}; scan of occupancy_tworing: {len(scan)} root(s), |t difference| {abs(scan[0] - t0) if scan else float('nan'):.1e}"
        else: line += f"; largest G on the grid {max(g):+.6f}"
        print(line)

    print("\n6. outside the certified range (observations)")
    for s in (0.25, 0.3, 0.4, 0.5, 0.6, 0.65, S_PLUS, 0.72, 0.8, 0.9):
        r = [ph.normalized_slope_derivative(s, w).sum() / w for w in GRID]; g = [ph.normalized_slope(s, w) for w in [1e-3] + list(GRID)]
        print(f"   s = {s:.6f}: largest G'(w) / w on 40 phases {max(r):+.4f}, sign changes of G'  {sum(1 for k in range(len(r) - 1) if r[k] * r[k + 1] < 0)}, sign changes of G {sum(1 for k in range(len(g) - 1) if g[k] * g[k + 1] < 0)}; -2/3 + bound = {-2 / 3 + ph.bound(s):+.4f}")
    xs = np.linspace(0.2, 0.69, 50); mx = [max(ph.normalized_slope_derivative(x, w).sum() / w for w in GRID) for x in xs]
    pos = [x for x, m in zip(xs, mx) if m > 0]
    print(f"   on s = 0.20 ... 0.69 (50 values), G' > 0 at some grid phase first at s = {pos[0]:.3f}" if pos else "   on s = 0.20 ... 0.69 (50 values), G' < 0 at every grid phase")

    print("\n7. F_s(0) against V_s(A_M), s_- < s <= s_+; bounds F_s(0) >= ((1 - s) / (1 + s))^4 / 8 and V_s(A_M) <= pi^2 tan^4(iota/2) / 12")
    for s in (0.0931, 0.1, 0.15, 0.2, 0.3, 0.4, 0.45, 0.5, 0.6, S_PLUS):
        e0, em = tw.two_ring_variance(s, 0.0)[0], tw.mercator_variance(s)[1]
        print(f"   s = {s}: F_s(0) = {e0:.6e}, V_s(A_M) = {em:.6e}, ratio {e0 / em:.2f}; lower bound of F_s(0) {((1 - s) / (1 + s)) ** 4 / 8:.6e}, upper bound of V_s(A_M) {PI**2 * (s / (1 + np.sqrt(1 - s * s))) ** 4 / 12:.6e}")

    print("\n8. s <= 1/3: G'(w) / w on 40 phases against bound1(s) - 2/3")
    print(f"   bound1(1/3) = {ph.bound1(1 / 3):.10f}, 2/3 - bound1(1/3) = {2 / 3 - ph.bound1(1 / 3):.6f}; nondecreasing on s = 0.001 ... 0.707: {all(np.diff([ph.bound1(x) for x in np.linspace(0.001, 0.707, 707)]) >= 0)}")
    for s in (0.2, 0.25, 0.3, 1 / 3):
        r = [ph.normalized_slope_derivative(s, w).sum() / w for w in GRID]; zh = max((ph.normalized_slope_derivative(s, w)[3:].sum() - s * w * max(6 * s - 4 / PI, 0)) for w in GRID)
        print(f"   s = {s:.6f}: G'(w) / w between {min(r):+.4f} and {max(r):+.4f}; bound1 - 2/3 = {ph.bound1(s) - 2 / 3:+.4f}; largest zonal + hyperbolic part minus its bound {zh:+.2e}")

    import sys, pathlib
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / "formalization" / "crossing"))
    import check_certificate as cc
    from fractions import Fraction as Fr
    print("\n9. interval functions of the certificate checker on rectangles of width 1e-9 against the floating-point formulas")
    inside, d0, wd, wg = True, 0.0, 0.0, 0.0
    for sq_ in (Fr(1, 3), Fr(1, 2), Fr(13, 20), Fr(69, 100)):
        s = float(sq_); g0 = cc.G0(sq_); d0 = max(d0, abs(float(g0.mid) - PI * s * sq.Lam(s) / 2))
        for wq in (Fr(1, 4), Fr(3, 5), Fr(9, 8), Fr(7, 5), Fr(3, 2)):
            w = float(wq); S, Wv = cc.hull(sq_, sq_ + Fr(1, 10**9)), cc.hull(wq, wq + Fr(1, 10**9))
            e1, e2 = cc.difference(S, Wv), cc.derivative(S, Wv); v1, v2 = ph.normalized_slope(s, w) - PI * s * sq.Lam(s) / 2, ph.normalized_slope_derivative(s, w).sum()
            inside = inside and float(e1.a) <= v1 <= float(e1.b) and float(e2.a) <= v2 <= float(e2.b); wd, wg = max(wd, float(e1.delta)), max(wg, float(e2.delta))
    print(f"   4 values of s, 5 phases: |G0 - pi s Lambda / 2| <= {d0:.1e}; floating values of G(w) - G(0) and of G'(w) inside their enclosures: {inside}; largest enclosure widths {wd:.1e} and {wg:.1e}")

    print("\n10. analytic bounds of the certificate on grids")
    rows, strip, _ = cc.analytic_arithmetic()
    for l, h, C, _f in rows:
        worst = min((ph.normalized_slope(s, w) - PI * s * sq.Lam(s) / 2 - C * w * w) / (w * w) for s in np.linspace(float(l), float(h), 5) for w in (0.01, 0.05, 0.1, 0.15, 0.2, 0.25))
        print(f"   s in [{l}, {h}]: smallest (G(w) - G(0) - C w^2) / w^2 on 5 x 6 points {worst:+.4f}, C = {C:+.6f}")
    worst = max(ph.normalized_slope_derivative(s, w).sum() for s in (1 / 3, 0.5, 0.6, 0.65, 0.7) for w in (1.5, 1.52, 1.54, 1.56, 1.57, 1.5707))
    print(f"   largest G'(w) on s in (1/3, 0.5, 0.6, 0.65, 0.7), w in 1.5 ... 1.5707: {worst:+.4f}; bound {float(strip):+.6f}")

    print("\n11. stationary members, 1/5 < s <= s_+")
    for s in (0.25, 0.3, 1 / 3, 0.4, 0.5, 0.6, 0.65, 0.69, S_PLUS):
        ws = [1e-3] + list(GRID); g = [ph.normalized_slope(s, w) for w in ws]; ch = [k for k in range(len(g) - 1) if g[k] * g[k + 1] < 0]
        w0 = brentq(lambda w: ph.normalized_slope(s, w), ws[ch[-1]], ws[ch[-1] + 1], xtol=1e-14)
        print(f"   s = {s:.6f} ({np.degrees(np.arcsin(s)):.3f} deg): sign changes {len(ch)}; root w = {w0:.6f}, rings at {tw.latitude(ph.t_of(s, w0)):.4f} deg; G' there {ph.normalized_slope_derivative(s, w0).sum():+.4f}; smallest G on the grid up to w = 9/8: {min(v for w, v in zip(ws, g) if w <= 9 / 8):+.6f}")

    import check_supercritical as cs
    print("\n12. interval functions of the two-root checker on rectangles of width 1e-9 against the floating-point formulas")
    ok = True
    for sq_ in (Fr(7, 10), Fr(17, 20), Fr(99, 100)):
        s = float(sq_); m = cs.iv.mpf([cs.M(sq_).a, cs.M(sq_ + Fr(1, 10**9)).b])
        for wq in (Fr(3, 10), Fr(3, 4), Fr(1), Fr(5, 4), Fr(3, 2)):
            w = float(wq); S, Wv = cs.hull(sq_, sq_ + Fr(1, 10**9)), cs.hull(wq, wq + Fr(1, 10**9)); g, gp = ph.normalized_slope(s, w), ph.normalized_slope_derivative(s, w).sum()
            e = cs.derivative(S, Wv); ok = ok and float(cs.value(S, Wv, m)) <= g and float(e.a) <= gp <= float(e.b)
            if w <= 0.75: e = cs.derivative_over_phase(S, Wv); ok = ok and float(e.a) <= gp / w <= float(e.b)
    print(f"   3 values of s, 5 phases: lower bound of G below the floating value, floating G' and G'/w inside their enclosures: {ok}")

    print("\n13. s > s_+")
    LEFT = np.linspace(0, 0.75, 31)[1:]
    for s in (0.7, 0.72, 0.8, 0.9, 0.95, 0.99, 0.999):
        r = [ph.normalized_slope_derivative(s, w).sum() / w for w in LEFT]; g34 = ph.normalized_slope(s, 0.75)
        w1 = brentq(lambda w: ph.normalized_slope(s, w), 1e-3, 0.75, xtol=1e-14); scan = tw.stationary_points(s, n=100); t1 = ph.t_of(s, w1)
        w2 = float(np.arcsin(np.tanh(scan[-1]) / s)); d2 = ph.normalized_slope_derivative(s, w2).sum() if w2 < 1.5707 else float("nan")
        print(f"   s = {s} ({np.degrees(np.arcsin(s)):.3f} deg): G(0) = {PI * s * sq.Lam(s) / 2:+.6f}; smallest G'(w) / w on 30 phases up to 3/4: {min(r):+.4f}; G(3/4) = {g34:+.5f}; first root w = {w1:.6f}, rings at {tw.latitude(t1):.5f} deg, G' = {ph.normalized_slope_derivative(s, w1).sum():+.4f}; "
              f"scan of occupancy_tworing: {len(scan)} roots, |t difference| at the first {abs(scan[0] - t1):.1e}; second root w = {w2:.7f}, pi/2 - w = {PI / 2 - w2:.2e}, G' = {d2:+.3f}")
    worst = max(ph.normalized_slope_derivative(s, w).sum() for s in (0.7, 0.8, 0.9, 0.99, 0.999) for w in (1.5, 1.52, 1.54, 1.56, 1.57))
    print(f"   largest G'(w) on s in (0.7, 0.8, 0.9, 0.99, 0.999), w in 1.5 ... 1.57: {worst:+.4f}; bound {float(cs.analytic_arithmetic()):+.6f}")

    import check_transition as ct
    hat = lambda s, w: tw.two_ring_variance(s, ph.t_of(s, w))[0]
    print("\n14. bounds of the transition checker on rectangles of width 1e-9 against floating values of F_hat(s, w) - V_s(A_M)")
    ok = True
    for sq_ in (Fr(2, 5), Fr(69, 100), Fr(163, 200), Fr(83, 100)):
        for wq in (Fr(0), Fr(3, 10), Fr(267, 500), Fr(3, 4)):
            v = (hat(float(sq_), float(wq)) if wq else tw.two_ring_variance(float(sq_), 0.0)[0]) - tw.mercator_variance(float(sq_))[1]
            lo_, hi_ = ct.gap(sq_, sq_ + Fr(1, 10**9), wq, wq + Fr(1, 10**9) if wq else wq, 256, True), ct.gap(sq_, sq_ + Fr(1, 10**9), wq, wq + Fr(1, 10**9) if wq else wq, 256, False)
            ok = ok and float(lo_) <= v <= float(hi_)
    print(f"   4 values of s, 4 phases, 256 panels: floating value between the lower and the upper bound: {ok}")

    print("\n15. the gap of the finite candidate")
    v_mercator = lambda s: tw.mercator_variance(s)[1]
    wmin = lambda s: brentq(lambda w: ph.normalized_slope(s, w), 1e-3, 0.75, xtol=1e-14)
    delta = lambda s: (hat(s, wmin(s)) if s > S_PLUS else tw.two_ring_variance(s, 0.0)[0]) - v_mercator(s)
    print("   " + "; ".join(f"s = {s}: {delta(s):+.6f}" for s in (0.4, 0.5, 0.6, 0.69, 0.7, 0.75, 0.8, 0.815, 0.82, 0.83, 0.9, 0.99)))
    grid = np.linspace(0.4, S_PLUS, 60); print(f"   smallest gap of the square on 60 values of s in [2/5, s_+]: {min(tw.two_ring_variance(x, 0.0)[0] - v_mercator(x) for x in grid):+.6f}")
    st = brentq(delta, 0.815, 0.83, xtol=1e-13); wt = wmin(st); e = hat(st, wt)
    print(f"   zero: s = {st:.10f}, iota = {np.degrees(np.arcsin(st)):.8f} deg, phase {wt:.8f}, rings at {tw.latitude(ph.t_of(st, wt)):.6f} deg, variance {e:.9f}, sigma {np.sqrt(e):.8f}")
    h = 1e-5
    for s in (0.815, 0.83, 0.9, 0.95, 0.99, 0.999):
        w0 = wmin(s); d_env = (hat(s + h, w0) - hat(s - h, w0)) / (2 * h); d_tot = (delta(s + h) - delta(s - h)) / (2 * h); dm = (v_mercator(s + h) - v_mercator(s - h)) / (2 * h)
        q = s / (1 + np.sqrt(1 - s * s)); dm_formula = -2 * np.log1p(-q**4) / (s * np.sqrt(1 - s * s))
        parts_p, parts_m = tw.two_ring_variance(s + h, ph.t_of(s + h, w0)), tw.two_ring_variance(s - h, ph.t_of(s - h, w0))
        print(f"   s = {s}: d/ds of the gap {d_tot:+.5f} (bound -0.01); at fixed phase d/ds F_hat = {d_env:+.5f} (bound {np.log(2) / 4 + 1 / (10 * s):.5f}), along the branch {d_tot + dm:+.5f}; "
              f"d/ds V_s(A_M) = {dm:.5f}, formula {dm_formula:.5f}, lower bound 0.31014")
    print("   parts at fixed phase, s = 0.83, w = w_min:")
    w0 = wmin(0.83); zon = lambda s: tw.two_ring_variance(s, ph.t_of(s, w0))
    dp = [(a - b) / (2 * h) for a, b in zip(zon(0.83 + h), zon(0.83 - h))]
    print("   d/ds of the total, the variance part, the same-ring part, the cross part:", ", ".join(f"{v:+.5f}" for v in dp), f"; bounds: variance part <= {np.log(2) / 4:.5f}, same-ring part <= 0, cross part <= {1 / (10 * 0.83):.5f}")
