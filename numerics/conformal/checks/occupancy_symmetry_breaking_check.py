"""Numerical checks behind section 2 of frozen/equatorial-pair-symmetry-breaking.md: the expansion of the variance to fourth order along
the mixed tilt and the latitude shift of a member of the equatorial-pair family, and the branches of stationary points
that leave the family at its three degeneracies s_1 < s_2 < s_3.

The variance of four cone points is evaluated here by Gauss-Legendre quadrature in the phase, split at the ordinates of
the cone points inside the band and graded at both ends of every piece; the formulas of the note are coded from the
note. Nothing is shared with the interval programs of formalization/crossing.

1. The evaluation against the general evaluation of occupancy_collision_check and against the formula of the family.
2. The four moments of the strip 0 < Y < b against quadrature.
3. The quadratic forms of the two displacements against second differences of the variance.
4. The seven fourth-order terms against fourth differences of the variance, in both charts and several directions.
5. At s_1, s_2, s_3: the null direction, C_4, the correction from the family, C_red, Q' and the amplitude coefficient,
   against the enclosures of the note.
6. The branches: stationary points in the two charts near each degeneracy, amplitude against the square root of the
   distance in s, gradient in all eight coordinates, eigenvalues of the Hessian modulo rotation.
7. Along the branch from s_2: the inclination at which a third eigenvalue changes sign.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_symmetry_breaking_check.py.
"""
import numpy as np
from scipy.optimize import brentq, root
from scipy.special import spence, roots_legendre
from numerics.conformal.checks import occupancy_collision_check as oc
from numerics.conformal.checks import occupancy_equatorial_pair_check as eq

PI = np.pi
li2 = lambda z: spence(1.0 - np.asarray(z, dtype=complex))
L3 = lambda z: z / (1 - z) ** 2                    # Li_{-1}
L4 = lambda z: z * (1 + z) / (1 - z) ** 3          # Li_{-2}
GX, GW = roots_legendre(96)
PHI = lambda v: (v - v**3 + 0.6 * v**5 - v**7 / 7) * 35 / 16       # grading: (1 - v^2)^3 integrated, PHI(1) = 1
DPHI = lambda v: (1 - v * v) ** 3 * 35 / 16


def variance(s, t, lam):
    """the variance of the cone points with Mercator ordinates t and longitudes lam"""
    t = np.asarray(t, float); lam = np.asarray(lam, float)
    cuts = sorted({-PI / 2, PI / 2} | {float(np.arcsin(np.tanh(tj) / s)) for tj in t if abs(np.tanh(tj)) < s})
    U = []; Wt = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        U.append((a + b) / 2 + (b - a) / 2 * PHI(GX)); Wt.append((b - a) / 2 * DPHI(GX) * GW / PI)
    U = np.concatenate(U); w = np.concatenate(Wt); T = np.arctanh(s * np.sin(U))
    d = np.abs(T[None, :] - t[:, None])
    f = d.sum(axis=0) / 4 - np.log(np.cosh(T))
    az = sum(li2(np.exp(-2 * d[j])).real for j in range(4)) / 8
    for j in range(4):
        for l in range(j + 1, 4):
            az = az + li2(np.exp(-d[j] - d[l] + 1j * (lam[j] - lam[l]))).real / 4
    return w @ (f * f) - (w @ f) ** 2 + w @ az


def tilt(rho, c, b, chi):
    tc = -np.log(rho); th = np.arccos(c); return [b, -b, tc, -tc], [th, -th, PI + chi, PI - chi]


def shift(rho, c, b, d):
    tc = -np.log(rho); th = np.arccos(c); return [b, b, tc + d, -tc + d], [th, -th, PI, PI]


def means(s, n=200):
    """quantities of the track: x = s sin U on the half track, R, weights, M, G, h_0, h_2, gamma"""
    X, Wq = roots_legendre(n); x = s * np.sin(PI * (1 + X) / 4); w = Wq / 2; R = (1 - x) / (1 + x)
    M = w @ np.log1p(x); G = -(w @ np.log1p(-x * x)) / 2; h0 = 1 / (PI * s); h2 = h0 * (1 / s**2 - 2)
    gamma = -24 * h0 * h0 - 4 * h0 - 4 * M * h2 + 8 * h2 * (np.log(4 * s) - 2)
    return R, w, M, G, h0, h2, gamma


def blocks(s, p, eta):
    """e_+, e_-, C, L, m, J and the determinants delta_L, delta_T of section 7"""
    R, w, M, G, h0, h2, _ = means(s); q = p * eta * eta
    Np = 1 + 2 * p * eta + p; Nm = 1 + 2 * p * eta * R + p * R * R
    Pe = w @ ((1 - R * R) / ((1 + R) ** 2 - 4 * q * R))
    Sp = 2 * (eta + 1) / Np; Sm = 2 * (w @ ((eta * R + R * R) / Nm)); S = (Sp + Sm) / 2
    common = -0.5 + Pe / 8 + (1 - p * S) / 4 + (np.log(8 * s) + np.log(1 - q) / 2 - M + G + np.log(Np)) / (2 * PI * s)
    C = (w @ (1 / (R - p) + R / (1 - p * R)) - S) / 4; L = (S - 2 / (1 - p)) / 4
    K = w @ (R / Nm) - 1 / Np; m = np.sqrt(p * (1 - q)) * K / 4; J = (Sp - Sm) / 8
    ep, em = common + Pe / 8, common - Pe / 8
    return dict(ep=ep, em=em, C=C, L=L, m=m, J=J, dL=ep * C - p * (Sp - Sm) ** 2 / 64, dT=em * L - (1 - q) * K * K / 16)


def quadratic(s, p, eta, B, cap, chart):
    k = blocks(s, p, eta)
    return k["em"] * B * B + 2 * k["m"] * B * cap + p * k["L"] * cap**2 if chart == "tilt" else k["ep"] * B * B + 2 * p * k["J"] * B * cap + p * k["C"] * cap**2


def quartic_terms(s, p, eta, B, cap, chart):
    """the seven fourth-order terms, in the order of the note"""
    R, w, M, G, h0, h2, gamma = means(s); rho = np.sqrt(p); c = rho * eta; q = c * c; th = np.arccos(c)
    z = rho * np.exp(1j * (th - PI)); W_ = np.exp(2j * th); Np = 1 + 2 * p * eta + p
    l1 = -np.log(4 * (1 - q)) / 2; l3 = -1 / (4 * (1 - q)); m = 1j * cap if chart == "tilt" else cap
    terms = [B**4 * gamma / 192, B**4 * (-h0 / 6 - h0 * h0 - M * h2 / 6) / 8]
    if chart == "tilt": terms.append(B**4 * (-h0 * l3 / 2 - h2 * l1 / 24))
    else: terms.append(B**4 * ((w @ L4(W_ * R)).real / 6 - h0 * l3 / 6 - h2 * l1 / 24))
    terms.append(B**4 * (h2 * G - h0) / 24)
    terms.append((L4(z) * (B - m) ** 4 + (w @ L4(z * R)) * (B + m) ** 4).real / 48)
    terms.append(h0 / 6 * (L3(z) * (-B**4 + 2 * m * B**3 - 3 * m * m * B * B)).real + h2 * B**4 * np.log(Np) / 24)
    terms.append(cap**4 * p * (1 + p) / (6 * (1 - p) ** 3) if chart == "tilt" else cap**4 * (w @ (L4(p / R) + L4(p * R))) / 12)
    return np.array(terms, float)


def family_variance(s, p, eta): rho = np.sqrt(p); return variance(s, *tilt(rho, rho * eta, 0.0, 0.0))


def minimizer(s, guess=None):
    """the minimizer of the family in (p, eta), by Newton iteration on central differences of the variance"""
    if guess is None: rho, c, _ = eq.minimum(s); guess = (rho * rho, c / rho)
    h = 1e-4
    def grad(x):
        f = lambda dp, de: family_variance(s, x[0] + dp, x[1] + de)
        return [(f(h, 0) - f(-h, 0)) / (2 * h), (f(0, h) - f(0, -h)) / (2 * h)]
    return root(grad, guess, tol=1e-13).x


def family_hessian(s, p, eta, h=2e-3):
    f = lambda dp, de: family_variance(s, p + dp, eta + de); f0 = f(0, 0)
    a = (f(h, 0) - 2 * f0 + f(-h, 0)) / h**2; d = (f(0, h) - 2 * f0 + f(0, -h)) / h**2
    b = (f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4 * h * h)
    return np.array([[a, b], [b, d]])


def at_root(name, lo, hi):
    """the constants of the reduction at a zero of delta_L (s_1) or delta_T (s_2, s_3)"""
    key = "dL" if name == "s_1" else "dT"
    det = lambda s: blocks(s, *minimizer(s))[key]
    sj = brentq(det, lo, hi, xtol=1e-11); p, eta = minimizer(sj); k = blocks(sj, p, eta)
    if name == "s_1": chart = "shift"; B, cap = 1.0, -k["J"] / k["C"]; scale = lambda kk: 1 / kk["C"]
    elif name == "s_2": chart = "tilt"; B, cap = 1.0, -k["m"] / (p * k["L"]); scale = lambda kk: 1 / kk["L"]
    else: chart = "tilt"; B, cap = -k["m"] / k["em"], 1.0; scale = lambda kk: None
    C4 = quartic_terms(sj, p, eta, B, cap, chart)
    h = 1e-5; g = np.array([(quadratic(sj, p + h, eta, B, cap, chart) - quadratic(sj, p - h, eta, B, cap, chart)) / (2 * h),
                            (quadratic(sj, p, eta + h, B, cap, chart) - quadratic(sj, p, eta - h, B, cap, chart)) / (2 * h)])
    HF = family_hessian(sj, p, eta); corr = g @ np.linalg.solve(HF, g) / 2
    def Q(s):
        pp, ee = minimizer(s, (p, eta)); kk = blocks(s, pp, ee)
        return kk["dL"] / kk["C"] if name == "s_1" else kk["dT"] / kk["L"] if name == "s_2" else pp * kk["dT"] / kk["em"]
    ds = 2e-4; Qp = (Q(sj + ds) - Q(sj - ds)) / (2 * ds); Cred = C4.sum() - corr
    return dict(s=sj, p=p, eta=eta, chart=chart, B=B, cap=cap, terms=C4, C4=C4.sum(), corr=corr, Cred=Cred, Qp=Qp,
                A=np.sqrt(Qp / (2 * abs(Cred))), eig=np.linalg.eigvalsh(HF), Qnull=quadratic(sj, p, eta, B, cap, chart))


def coordinates(chart, x):
    b, tc, th, e = x
    return np.array([b, -b, tc, -tc, th, -th, PI + e, PI - e]) if chart == "tilt" else np.array([b, b, tc + e, -tc + e, th, -th, PI, PI])


def gradient(f, x, h=1e-5):
    g = np.zeros(len(x))
    for i in range(len(x)):
        e = np.zeros(len(x)); e[i] = h; g[i] = (f(x + e) - f(x - e)) / (2 * h)
    return g


def hessian(f, x, h=2e-4):
    n = len(x); e = np.eye(n); H = np.zeros((n, n)); f0 = f(x)
    for i in range(n):
        H[i, i] = (f(x + h * e[i]) - 2 * f0 + f(x - h * e[i])) / h**2
        for j in range(i):
            H[i, j] = H[j, i] = (f(x + h * (e[i] + e[j])) - f(x + h * (e[i] - e[j])) - f(x - h * (e[i] - e[j])) + f(x - h * (e[i] + e[j]))) / (4 * h * h)
    return H


def stationary(s, chart, start):
    """a stationary point in the chart; the gradient in all eight coordinates; the eigenvalues modulo rotation"""
    V8 = lambda y: variance(s, y[:4], y[4:])
    r = root(lambda x: gradient(lambda z: V8(coordinates(chart, z)), x), start, tol=1e-12)
    y = coordinates(chart, r.x); ev = np.linalg.eigvalsh(hessian(V8, y)); k = int(np.argmin(np.abs(ev)))
    return r.x, np.linalg.norm(gradient(V8, y)), np.delete(ev, k), V8(y)


if __name__ == "__main__":
    print("1. the evaluation of the variance against the general evaluation and against the formula of the family")
    rng = np.random.default_rng(20261205)
    for s, t, lam in ((0.3, [0.1, -0.2, 0.9, -0.7], [0.3, -1.0, 2.9, 3.6]), (0.6, [0.4, 0.4, 1.3, -1.1], [1.0, -1.0, PI, PI]), (0.8, [0.0, 0.0, 1.9, -1.9], [1.1, -1.1, PI, PI])):
        print(f"   s = {s}, t = {t}: {variance(s, t, lam):.13f}, general evaluation {oc.variance(s, [(np.tanh(t[j]), lam[j]) for j in range(4)]):.13f}")
    for s, rho, c in ((0.27, 0.44, 0.59), (0.7, 0.25, 0.6)):
        v = variance(s, *tilt(rho, c, 0, 0)); print(f"   s = {s}, rho = {rho}, c = {c}: {v:.13f}, general evaluation {oc.variance(s, eq.configuration(rho, c)):.13f}, formula of the family with its 48-node inner quadrature {eq.family(s, rho, c) - v:+.1e}")

    print("2. moments of the strip: (moment - series) / b^5 stays bounded")
    s = 0.27; h0 = 1 / (PI * s); h2 = h0 * (1 / s**2 - 2); X, Wq = roots_legendre(60)
    for b in (0.04, 0.02, 0.01):
        y = b * (1 + X) / 2; wy = b * Wq / 2; h = (1 / np.cosh(y) ** 2) / (PI * np.sqrt(s * s - np.tanh(y) ** 2)); F = y - np.log(np.cosh(y))
        tail = 1 - 2 * (wy @ h)
        m = [2 * (wy @ (h * (b - y))), 4 * (wy @ (h * F * (b - y))), 2 * (wy @ (h * (b - y) ** 2)), 2 * (wy @ (h * y * y)) + b * b * tail]
        ser = [h0 * b**2 + h2 * b**4 / 12, 2 * h0 * b**3 / 3 - h0 * b**4 / 6, 2 * h0 * b**3 / 3, b**2 - 4 * h0 * b**3 / 3]
        print(f"   b = {b}: E u, 2 E(F u), E u^2, E v^2: " + ", ".join(f"{(a - c) / b**5:+.3f}" for a, c in zip(m, ser)))

    print("3. the quadratic forms against second differences of the variance")
    worst = 0.0
    for s, rho, c in ((0.27, 0.44, 0.59), (0.5, 0.3, 0.35)):
        p, eta = rho * rho, c / rho
        for chart, conf in (("tilt", tilt), ("shift", shift)):
            for B, cap in ((1.0, 0.0), (0.0, 1.0), (0.6, 1.0), (0.6, -1.0)):
                V = lambda a: variance(s, *conf(rho, c, a * B, a * cap)); a = 2e-3
                num = (16 * (V(a) - V(0)) - (V(2 * a) - V(0))) / (12 * a * a)        # removes the fourth-order term
                form = quadratic(s, p, eta, B, cap, chart); worst = max(worst, abs(num - form))
                print(f"   s = {s}, {chart:5s} (B, cap) = ({B}, {cap:+.0f}): form {form:+.9f}, second difference {num:+.9f}")
    print(f"   largest difference {worst:.1e}"); assert worst < 1e-7

    print("4. the seven fourth-order terms against fourth differences of the variance")
    worst = 0.0
    for s, rho, c in ((0.27, 0.44, 0.59), (0.5, 0.3, 0.35)):
        p, eta = rho * rho, c / rho
        for chart, conf in (("tilt", tilt), ("shift", shift)):
            for B, cap in ((1.0, 0.0), (0.0, 1.0), (0.65, 1.0), (0.65, -1.0), (-0.65, 1.0), (0.2, 1.0)):
                V = lambda a: variance(s, *conf(rho, c, a * B, a * cap)); v0 = V(0)
                est = lambda a: ((V(2 * a) - v0) - 4 * (V(a) - v0)) / (12 * a**4)    # removes the second-order term
                num = (4 * est(0.006) - est(0.012)) / 3; form = quartic_terms(s, p, eta, B, cap, chart).sum(); worst = max(worst, abs(num - form))
                print(f"   s = {s}, {chart:5s} (B, cap) = ({B:+.2f}, {cap:+.0f}): terms {form:+.8f}, fourth difference {num:+.8f}")
    print(f"   largest difference {worst:.1e}"); assert worst < 2e-5

    print("5. the constants at the three degeneracies; enclosures of the note in brackets")
    note = {"s_1": ((0.11935, 0.11950), (-0.3516, -0.3475), (-14.7699, -14.6354), (0.6309, 0.6502), (-15.4200, -15.2663), (7.2514, 7.4203), (0.4849, 0.4930)),
            "s_2": ((0.12304, 0.12310), (-0.1860, -0.1847), (-13.0929, -13.0455), (0.5196, 0.5265), (-13.6194, -13.5652), (6.4150, 6.4749), (0.4852, 0.4886)),
            "s_3": ((0.3606, 0.3610), (0.0727, 0.0749), (0.04870, 0.04915), (0.04163, 0.04522), (0.00348, 0.00752), (0.0650, 0.0796), (2.08, 3.38))}
    roots = {}
    for name, (lo, hi) in (("s_1", (0.118, 0.1215)), ("s_2", (0.1215, 0.126)), ("s_3", (0.34, 0.38))):
        r = at_root(name, lo, hi); roots[name] = r; n = note[name]; ratio = r["B"] if name == "s_3" else r["cap"]
        vals = (r["s"], ratio, r["C4"], r["corr"], r["Cred"], r["Qp"], r["A"])
        print(f"   {name} = {r['s']:.8f}, p = {r['p']:.6f}, eta = {r['eta']:.6f}, {r['chart']}, null direction (B, cap) = ({r['B']:+.5f}, {r['cap']:+.5f}), form on it {r['Qnull']:+.1e}, eigenvalues of H_F {r['eig'][0]:.4f}, {r['eig'][1]:.4f}")
        print(f"      terms: " + ", ".join(f"{v:+.6f}" for v in r["terms"]))
        for label, v, (a, b) in zip(("root", "ratio in the null vector", "C_4", "correction", "C_red", "Q'", "amplitude coefficient"), vals, n):
            print(f"      {label}: {v:+.6f} [{a}, {b}]"); assert a < v < b, (name, label)

    print("6. the branches near the degeneracies")
    for name, sign in (("s_1", +1), ("s_2", +1), ("s_3", -1)):
        r = roots[name]; print(f"   branch from {name}, on the side s {'>' if sign > 0 else '<'} {name}; amplitude coefficient of the note {r['A']:.4f}")
        for ds in (0.004, 0.002, 0.001):
            s = r["s"] + sign * ds; p, eta = minimizer(s, (r["p"], r["eta"])); a = r["A"] * np.sqrt(ds)
            start = [a * r["B"], -np.log(p) / 2, np.arccos(np.sqrt(p) * eta), a * r["cap"]]
            x, g8, ev, val = stationary(s, r["chart"], start); amp = x[3] if name == "s_3" else x[0]; other = x[0] if name == "s_3" else x[3]
            base = family_variance(s, p, eta)
            print(f"      |s - {name}| = {ds}: amplitude / sqrt = {abs(amp) / np.sqrt(ds):.4f}, ratio {other / amp:+.4f}, gradient {g8:.1e}, V - min_Ce V_s = {val - base:+.3e}, "
                  f"predicted {-r['Qp']**2 / (4 * r['Cred']) * ds**2:+.3e}, negative eigenvalues {int((ev < -1e-7).sum())}: " + ", ".join(f"{v:+.5f}" for v in ev))

    print("7. the branch from s_2: bisection on the third eigenvalue modulo rotation")
    r = roots["s_2"]; lo, hi = 0.002, 0.004
    for _ in range(8):
        ds = (lo + hi) / 2; s = r["s"] + ds; p, eta = minimizer(s, (r["p"], r["eta"])); a = r["A"] * np.sqrt(ds)
        x, g8, ev, val = stationary(s, "tilt", [a, -np.log(p) / 2, np.arccos(np.sqrt(p) * eta), a * r["cap"]])
        print(f"   s - s_2 = {ds:.6f}, s = {s:.6f}: third eigenvalue {ev[2]:+.6f}, (b, t_c, theta, chi) = ({', '.join(f'{v:.5f}' for v in x)})", flush=True)
        if ev[2] > 0: lo = ds
        else: hi = ds
