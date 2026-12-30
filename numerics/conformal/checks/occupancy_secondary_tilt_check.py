"""High-precision floating-point checks behind section 3 of frozen/equatorial-pair-symmetry-breaking.md: the degeneracy on the branch
of stationary points that leaves the equatorial-pair family at s_2, and the two branches born there.

The first variations of the variance are evaluated with mpmath by a tanh-sinh rule on each piece of the phase between
the ordinates of the cone points inside the band; the distance of a node to the ends of its piece is carried exactly,
so the logarithm at a cone point is evaluated without cancellation. Derivatives are central differences of these first
variations. No enclosure is computed; nothing is shared with the ball-arithmetic programs of
frozen/secondary-mixed-tilt, from which only the recorded centre and the polynomial predictor are read.

1. Convergence of the rule, and the first variations against differences of the variance of
   occupancy_symmetry_breaking_check.
2. The seven equations of the event at the recorded centre.
3. The two blocks of the Hessian there: eigenvalues in the Euclidean metric of the eight coordinates.
4. The constants of the reduction: g, the direct fourth-order coefficient, the correction, the reduced coefficient,
   the derivative of the second-order coefficient, the slope of the eigenvalue, the amplitude coefficient.
5. The four equations of the branch from s_2 along the recorded polynomial, and its end on the family.
6. The branch from s_2 on both sides of the event, and the two branches born there: stationary points with the mean
   equatorial ordinate prescribed, gradient in the eight coordinates, eigenvalues modulo rotation.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_secondary_tilt_check.py; about 3 minutes.
"""
import json, os
import numpy as np
from mpmath import mp, mpf, mpc, matrix, lu_solve, eigsy, tanh, sinh, cosh, exp, log, sin, cos, asin, atanh, sqrt, pi, sign
from numerics.conformal.checks import occupancy_symmetry_breaking_check as sb

HERE = os.path.dirname(os.path.abspath(__file__))
RECORD = os.path.join(HERE, "..", "..", "..", "frozen", "secondary-mixed-tilt")
CENTRE = ["0.12526040632158981979667842748342000231436651341806", "0.022880362544799784520745977029265151674173842346879",
          "0.72043699729621780002077109022857907048057749755695", "0.94904477876380119357848665748142802572631126884730",
          "-0.0043679668098700716948654111140348204276940022425724", "-0.36115957173003751881353326788538092603888454424751",
          "0.042784073260112617081291857528907620989460053654346"]      # s, b, t_c, theta, chi, k, m of certificate.log
_rules = {}


def rule(level):
    """tanh-sinh nodes on (-1, 1): (1 + x, 1 - x, weight), with 1 -+ x free of cancellation"""
    key = (mp.dps, level)
    if key not in _rules:
        h = mpf(1) / 2**level; out = []; k = 0
        while True:
            a = pi / 2 * sinh(k * h); w = h * pi / 2 * cosh(k * h) / cosh(a) ** 2
            if w < mpf(10) ** (-mp.dps - 8): break
            out.append((2 / (exp(-2 * a) + 1), 2 / (exp(2 * a) + 1), w))
            if k: out.append((2 / (exp(2 * a) + 1), 2 / (exp(-2 * a) + 1), w))
            k += 1
        _rules[key] = out
    return _rules[key]


def first_variations(s, t, lam, level=5):
    """the derivatives of the variance in the four ordinates and the four longitudes"""
    x = [tanh(v) for v in t]; inband = [j for j in range(4) if abs(x[j]) < s]
    u = {j: asin(x[j] / s) for j in inband}
    cuts = sorted([(-pi / 2, None), (pi / 2, None)] + [(u[j], j) for j in inband], key=lambda c: c[0])
    Ef = mpf(0); Ee = [mpf(0)] * 4; Efe = [mpf(0)] * 4; g = [mpf(0)] * 8
    for (cl, jl), (cr, jr) in zip(cuts[:-1], cuts[1:]):
        half = (cr - cl) / 2
        if half == 0: continue
        for one_plus, one_minus, w0 in rule(level):
            w = w0 * half / pi; dl = half * one_plus; dr = half * one_minus; U = cl + dl; X = s * sin(U); T = atanh(X)
            D = []
            for j in range(4):
                if j in u:
                    delta = dl if j == jl else -dr if j == jr else U - u[j]              # U - u_j
                    D.append(-atanh(2 * s * cos((U + u[j]) / 2) * sin(delta / 2) / (1 - X * x[j])))   # t_j - T
                else: D.append(t[j] - T)
            e = [sign(v) for v in D]; d = [abs(v) for v in D]
            f = sum(d) / 4 + log(1 - X * X) / 2
            Ef += w * f
            for j in range(4):
                Ee[j] += w * e[j]; Efe[j] += w * f * e[j]
                g[j] += w * e[j] * log(-mp.expm1(-2 * d[j])) / 4
            for j in range(4):
                for l in range(j):
                    L = log(1 - exp(-d[j] - d[l]) * mp.expj(lam[j] - lam[l]))
                    g[j] += w * e[j] * L.real / 4; g[l] += w * e[l] * L.real / 4
                    g[4 + j] += w * L.imag / 4; g[4 + l] -= w * L.imag / 4
    for j in range(4): g[j] += (Efe[j] - Ef * Ee[j]) / 2
    return g


def physical(p):
    """p = (b, t_c, theta, chi, y, d, l): ordinates and longitudes of the four cone points"""
    b, tc, th, chi, y, d, l = p
    return [y + b, y - b, d + tc, d - tc], [l + th, l - th, pi - l + chi, pi - l - chi]


def grad7(s, p, level=5):
    g = first_variations(s, *physical(p), level=level)
    return [g[0] - g[1], g[2] - g[3], g[4] - g[5], g[6] - g[7], g[0] + g[1], g[2] + g[3], g[4] + g[5] - g[6] - g[7]]


add = lambda p, v, h: [a + h * b for a, b in zip(p, v)]
unit = lambda j: [mpf(int(i == j)) for i in range(7)]
METRIC = [2, 2, 2, 2, 2, 2, 4]            # squared Euclidean lengths of the seven coordinate directions


def fill(n, entry):
    A = matrix(n, n)
    for i in range(n):
        for j in range(n): A[i, j] = entry(i, j)
    return A


def hessian7(s, p, h, level=5):
    cols = [[(a - b) / (2 * h) for a, b in zip(grad7(s, add(p, unit(j), h), level), grad7(s, add(p, unit(j), -h), level))] for j in range(7)]
    return fill(7, lambda i, j: (cols[j][i] + cols[i][j]) / 2), max(abs(cols[j][i] - cols[i][j]) for i in range(7) for j in range(i))


def spectrum(H, idx):
    A = fill(len(idx), lambda a, c: H[idx[a], idx[c]] / sqrt(METRIC[idx[a]] * METRIC[idx[c]]))
    return sorted(eigsy(A, eigvals_only=True))


def newton(fun, z, h, tol, steps=12):
    """Newton iteration with a Jacobian by central differences"""
    for _ in range(steps):
        f = fun(z); n = len(z)
        if max(abs(v) for v in f) < tol: return z, f
        J = matrix(n, n)
        for j in range(n):
            fp = fun([z[i] + (h if i == j else 0) for i in range(n)]); fm = fun([z[i] - (h if i == j else 0) for i in range(n)])
            for i in range(n): J[i, j] = (fp[i] - fm[i]) / (2 * h)
        dz = lu_solve(J, matrix(f)); z = [z[i] - dz[i] for i in range(n)]
    return z, fun(z)


def predictor(x, rows):
    """the even Chebyshev polynomial of predictor.json at x = b / 0.024: (s, t_c, theta, chi / b)"""
    v = 2 * x * x - 1; prev, cur = mpf(1), v; y = list(rows[0])
    for k in range(1, len(rows)):
        y = [a + c * cur for a, c in zip(y, rows[k])]; prev, cur = cur, 2 * v * cur - prev
    return y


if __name__ == "__main__":
    f8 = lambda v: mp.nstr(v, 8); f12 = lambda v: mp.nstr(v, 12)
    mp.dps = 50; s, b, tc, th, chi, k, m = [mpf(v) for v in CENTRE]; p0 = [b, tc, th, chi, mpf(0), mpf(0), mpf(0)]
    w = [mpf(0)] * 4 + [mpf(1), k, m]; nu2 = 2 + 2 * k * k + 4 * m * m

    print("1. the rule and the first variations")
    q = [b, tc, th, chi, mpf("0.003"), mpf("-0.002"), mpf("0.004")]
    g5 = grad7(s, q, 5); g6 = grad7(s, q, 6)
    print(f"   {len(rule(5))} and {len(rule(6))} nodes on a piece at 50 digits: largest difference of a first variation {f8(max(abs(a - c) for a, c in zip(g5, g6)))}")
    t8, l8 = physical(q); y8 = np.array([float(v) for v in t8 + l8]); V8 = lambda y: sb.variance(float(s), y[:4], y[4:])
    num = sb.gradient(V8, y8, h=1e-4); mine = np.array([float(v) for v in first_variations(s, t8, l8)])
    print(f"   against central differences of the variance at a configuration off the symmetry: largest difference {np.abs(num - mine).max():.1e}"); assert np.abs(num - mine).max() < 1e-8

    print("2. the event at the recorded centre: V_x = 0 and H_o (1, k, m) = 0")
    g0 = grad7(s, p0); hh = mpf(10) ** -14
    Hw = [(a - c) / (2 * hh) for a, c in zip(grad7(s, add(p0, w, hh)), grad7(s, add(p0, w, -hh)))]
    print(f"   V_b, V_tc, V_theta, V_chi: {', '.join(f8(v) for v in g0[:4])}")
    print(f"   V_y, V_d, V_l on the fixed space: {', '.join(f8(v) for v in g0[4:])}")
    print(f"   the odd components of the derivative of the gradient along (1, k, m): {', '.join(f8(v) for v in Hw[4:])}; the even ones: {', '.join(f8(v) for v in Hw[:4])}")
    assert max(abs(v) for v in g0 + Hw[4:]) < mpf(10) ** -24

    print("3. the Hessian at the centre, normalized by the Euclidean metric")
    H, asym = hessian7(s, p0, mpf(10) ** -12)
    print(f"   largest asymmetry {f8(asym)}; largest entry between the even and the odd coordinates {f8(max(abs(H[i, j]) for i in range(4) for j in range(4, 7)))}")
    ev = spectrum(H, [0, 1, 2, 3]); od = spectrum(H, [4, 5, 6])
    print(f"   even block: {', '.join(f12(v) for v in ev)}"); print(f"   odd block: {', '.join(f12(v) for v in od)}")
    for v, (lo, hi) in zip(ev + od[1:], ((-0.03009, -0.03006), (-0.01897, -0.01894), (0.13140, 0.13143), (0.40448, 0.40451), (0.02923, 0.02926), (0.27004, 0.27007))): assert lo < v < hi
    assert abs(od[0]) < mpf(10) ** -20

    print("4. the constants of the reduction; enclosures of the note in brackets")
    h2 = mpf(10) ** -9; gp = grad7(s, add(p0, w, h2)); gm = grad7(s, add(p0, w, -h2))
    g = [(a + c - 2 * z) / (2 * h2 * h2) for a, c, z in zip(gp, gm, g0)][:4]
    He = fill(4, lambda i, j: H[i, j]); corr = sum(a * c for a, c in zip(g, lu_solve(He, matrix(g)))) / 2
    h3 = mpf(10) ** -7; third = [(a - 2 * c + 2 * d - e) / (2 * h3**3) for a, c, d, e in zip(grad7(s, add(p0, w, 2 * h3)), grad7(s, add(p0, w, h3)), grad7(s, add(p0, w, -h3)), grad7(s, add(p0, w, -2 * h3)))]
    cdir = sum(a * c for a, c in zip(w[4:], third[4:])) / 24
    hs = mpf(10) ** -12; Vxs = [(a - c) / (2 * hs) for a, c in zip(grad7(s + hs, p0), grad7(s - hs, p0))][:4]
    xp = lu_solve(He, matrix([-v for v in Vxs])); tangent = [xp[i] for i in range(4)] + [mpf(0)] * 3
    hq = mpf(10) ** -8
    def second(sgn):                      # second difference of the gradient along (ds, dx) = (1, x') +- w
        d = add(tangent, w, sgn)
        return [(a + c - 2 * z) / hq**2 for a, c, z in zip(grad7(s + hq, add(p0, d, hq)), grad7(s - hq, add(p0, d, -hq)), g0)]
    mixed = [(a - c) / 4 for a, c in zip(second(1), second(-1))]
    qp = sum(a * c for a, c in zip(w[4:], mixed[4:])) / 2; cy = cdir - corr; ay = sqrt(-qp / (2 * cy))
    print(f"   g = (1/2) D_w^2 V_x: {', '.join(f12(v) for v in g)}; tangent of the branch dx/ds: {', '.join(f12(v) for v in tangent[:4])}; nu^2 = {f12(nu2)}")
    rows = (("direct fourth-order coefficient", cdir / nu2**2, (-2.93259, -2.93257)), ("correction (1/2) g^T H_e^-1 g", corr / nu2**2, (-22.02521, -22.02518)),
            ("reduced coefficient", cy / nu2**2, (19.09260, 19.09263)), ("slope of the eigenvalue", 2 * qp / nu2, (-10.122, -10.120)), ("amplitude coefficient A", ay * sqrt(nu2), (0.3639, 0.3642)),
            ("the same in the mean equatorial ordinate", ay, (0.2415, 0.2419)))
    for label, v, (lo, hi) in rows:
        print(f"   {label}: {f12(v)} [{lo}, {hi}]"); assert lo < v < hi, label
    print(f"   in the mean equatorial ordinate: direct {f12(cdir)}, correction {f12(corr)}, reduced {f12(cy)}, derivative of the second-order coefficient {f12(qp)}")

    print("5. the branch from s_2 along the recorded polynomial: residual of (V_b / b, V_tc, V_theta, V_chi / b)")
    coeff = [[mpf(v) for v in row] for row in json.load(open(os.path.join(RECORD, "predictor.json")))]
    for xx in ("0.001", "0.05", "0.25", "0.5", "0.75", "1"):
        bb = mpf("0.024") * mpf(xx); ss, tt, hh_, K = predictor(mpf(xx), coeff); gg = grad7(ss, [bb, tt, hh_, bb * K, 0, 0, 0])
        res = max(abs(gg[0] / bb), abs(gg[1]), abs(gg[2]), abs(gg[3] / bb))
        print(f"   b = {f8(bb)}: s = {f12(ss)}, t_c = {f12(tt)}, theta = {f12(hh_)}, chi / b = {f12(K)}, residual {f8(res)}"); assert res < mpf(10) ** -24
    ss, tt, hh_, K = predictor(b / mpf("0.024"), coeff)
    print(f"   at the ordinate of the event the polynomial differs from the centre by {f8(max(abs(ss - s), abs(tt - tc), abs(hh_ - th), abs(K - chi / b)))}")
    s0, t0, th0, K0 = [float(v) for v in predictor(mpf(0), coeff)]; p_ = np.exp(-2 * t0); eta_ = np.cos(th0) / np.exp(-t0); blk = sb.blocks(s0, p_, eta_)
    pm, em = sb.minimizer(s0)
    print(f"   at b = 0: s = {s0:.12f}, K = {K0:.9f}; minimizer of the family there (p, eta) = ({pm:.10f}, {em:.10f}) against ({p_:.10f}, {eta_:.10f}); "
          f"delta_T = {blk['dT']:+.1e}; -m / (p L) = {-blk['m'] / (p_ * blk['L']):.9f}")
    assert abs(pm - p_) < 1e-8 and abs(em - eta_) < 1e-8 and abs(blk["dT"]) < 1e-9 and abs(-blk["m"] / (p_ * blk["L"]) - K0) < 1e-7

    print("6. stationary points near the event, at 30 digits")
    mp.dps = 30; s, b, tc, th, chi, k, m = [mpf(v) for v in CENTRE]; tol = mpf(10) ** -22

    def report(label, sv, p):
        g8 = first_variations(sv, *physical(p)); Hc, _ = hessian7(sv, p, mpf(10) ** -8)
        eig = spectrum(Hc, list(range(7)))
        return f"   {label}: gradient {f8(max(abs(v) for v in g8))}, negative eigenvalues {sum(1 for v in eig if v < 0)}, eigenvalues {', '.join(mp.nstr(v, 6) for v in eig)}"

    x = [b, tc, th, chi]
    for ds in ("-1e-4", "1e-4"):
        sv = s + mpf(ds); x, _ = newton(lambda z: grad7(sv, list(z) + [0, 0, 0])[:4], [b, tc, th, chi], mpf(10) ** -10, tol)
        print(report(f"branch from s_2 at s - s* = {ds}", sv, list(x) + [mpf(0)] * 3))
    for yv in ("0.002", "0.001", "0.0005", "-0.0005"):
        y = mpf(yv)
        def fun(z):
            gg = grad7(z[0], [z[1], z[2], z[3], z[4], y, y * z[5], y * z[6]]); return gg[:4] + [v / y for v in gg[4:]]
        z, _ = newton(fun, [s + (y / mpf("0.2417")) ** 2, b, tc, th, chi, k, m], mpf(10) ** -10, tol)
        print(report(f"born at the event, y = {yv}: s - s* = {mp.nstr(z[0] - s, 10)}, |y| / sqrt(s - s*) = {mp.nstr(abs(y) / sqrt(z[0] - s), 8)}, (d, l) / y = ({mp.nstr(z[5], 7)}, {mp.nstr(z[6], 7)})",
                     z[0], [z[1], z[2], z[3], z[4], y, y * z[5], y * z[6]]))
