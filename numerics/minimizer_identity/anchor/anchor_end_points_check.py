"""Floating point: whether the end points of the descents of anchor_survey.py and the stationary points of the polar orbit in
local-minima-survey.md are stationary in a chart that is regular at the poles. The descents run in the Mercator ordinates
and longitudes (t_j, lam_j) of the four cone points. There a displacement of one radian on the sphere is cosh(t_j) times
a displacement in t_j or lam_j, so both derivatives in a cone point tend to 0 as the point tends to a pole, whatever the
slope on the sphere. The regular chart of a cone point p is its tangent plane, p + a e1 + b e2 normalized with e1, e2 an
orthonormal basis (east and north; at less than 1 deg from a pole the directions of the longitudes 0 and 90 deg), so a and
b are in radians on the sphere. Gradients are central differences, Hessians central second differences with step 2e-3.

1. The descents of anchor_survey.py repeated with its generator and options, for the end points with all digits, against
   the five logs anchor_survey_*.log.
2. The end point V = 0.03068763 at s = 0.80: its coordinates, the variance, and the gradient in the coordinates of the
   descent and in the regular chart, with the steps 1e-4 and 1e-5.
3. BFGS from that end point in regular charts, recentred at each of its end points; the end, its gradient and Hessian,
   and the minimizer of the equatorial-pair family from numerics/conformal/checks/occupancy_equatorial_pair_check.py.
4. All end points of part 1 in the regular chart, by the groups of the logs. Where the largest component of the gradient
   exceeds 1e-6, Newton steps in the regular chart (minimum norm, so without the common rotation) look for a stationary
   point within 1 deg. An end point is counted as stationary if such a point with a gradient below 1e-8 lies within
   0.1 deg in each cone point. Groups with two cone points closer than 2 deg are approaches to a collision and are
   listed without a test.
5. The polar orbit: the minimum polar/y0.npy with all digits, and the stationary points of the table of section 2 of the
   survey from the digits printed in polar/polar_stationary_points_check.log.
The program runs for about 12 min on one core, most of it in part 1.

    uv run --locked python numerics/minimizer_identity/anchor/anchor_end_points_check.py > numerics/minimizer_identity/anchor/anchor_end_points_check.log
"""
import pathlib, re, sys
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_equatorial_pair_check as ep
from numerics.minimizer_identity.anchor.variance import V, mercator
from numerics.minimizer_identity.polar.polar_variance import V as V_polar

HERE = pathlib.Path(__file__).resolve().parent; POLAR = HERE.parent / "polar"
RUNS = ("0.80", "0.866025", "0.92", "0.96", "0.99"); STARTS = 120
T_MAX = 36.0                                                                       # ordinate that stands for a pole
failed = []


def check(ok, text):
    print(f"   {'PASS' if ok else 'FAIL'}  {text}", flush=True)
    if not ok: failed.append(text)


# ---------------------------------------------------------------- the two sets of coordinates
def y_of(P):
    r = np.maximum(np.hypot(P[:, 0], P[:, 1]), 1e-30)
    return np.concatenate((np.clip(np.arcsinh(P[:, 2] / r), -T_MAX, T_MAX), np.arctan2(P[:, 1], P[:, 0])))
def xyz(y):
    c = 1 / np.cosh(y[:4]); return np.stack((c * np.cos(y[4:]), c * np.sin(y[4:]), np.tanh(y[:4])), 1)
def colatitude(P): return np.degrees(np.arctan2(np.hypot(P[:, 0], P[:, 1]), np.abs(P[:, 2])))   # from the nearer pole
def frame(P):
    out = []
    for p, d in zip(P, colatitude(P)):
        if d < 1: e1 = np.array([1.0, 0, 0]) - p[0] * p; e1 /= np.linalg.norm(e1); e2 = np.array([0, 1.0, 0]) - p[1] * p; e2 -= (e2 @ e1) * e1; e2 /= np.linalg.norm(e2)
        else: e1 = np.array([-p[1], p[0], 0]); e1 /= np.linalg.norm(e1); e2 = np.cross(p, e1)
        out.append((e1, e2))
    return np.array(out)
def chart(P, fr, u):
    Q = P + u[0::2, None] * fr[:, 0] + u[1::2, None] * fr[:, 1]; return Q / np.linalg.norm(Q, axis=1)[:, None]
def grad(W, P, h=1e-4):
    fr = frame(P); return np.array([(W(chart(P, fr, h * e)) - W(chart(P, fr, -h * e))) / (2 * h) for e in np.eye(8)])
def hess(W, P, h=2e-3):
    fr = frame(P); I = h * np.eye(8); H = np.zeros((8, 8)); f0 = W(P)
    for a in range(8):
        H[a, a] = (W(chart(P, fr, I[a])) - 2 * f0 + W(chart(P, fr, -I[a]))) / h**2
        for b in range(a + 1, 8):
            H[a, b] = H[b, a] = (W(chart(P, fr, I[a] + I[b])) - W(chart(P, fr, I[a] - I[b])) - W(chart(P, fr, I[b] - I[a])) + W(chart(P, fr, -I[a] - I[b]))) / (4 * h * h)
    return H
def angle(P, Q): return np.degrees(2 * np.arcsin(np.minimum(1, np.linalg.norm(P - Q, axis=1) / 2)))
def separation(P): return min(angle(P[[j]], P[[l]])[0] for j in range(4) for l in range(j))
def newton(W, P0):
    """the stationary point reached by Newton steps, or None when a cone point leaves the disk of 1 deg"""
    P = P0
    for _ in range(12):
        g = grad(W, P)
        if np.abs(g).max() < 1e-9: break
        P = chart(P, frame(P), -np.linalg.lstsq(hess(W, P), g, rcond=1e-4)[0])
        if angle(P, P0).max() > 1: return None
    return P
def negative(ev): return int((ev < -1e-5).sum())
def places(P):
    lat = np.degrees(np.arcsin(np.clip(P[:, 2], -1, 1))); o = np.argsort(lat); lon = np.degrees(np.arctan2(P[:, 1], P[:, 0])); lon = np.mod(lon - lon[o[0]], 360)
    return "latitudes %s  longitudes %s" % (" ".join("%.2f" % (v + 0.0 if abs(v) >= 0.005 else 0) for v in lat[o]), " ".join("%.1f" % (round(v, 1) % 360) for v in lon[o]))


# ---------------------------------------------------------------- 1. the descents of anchor_survey.py
def descents(s):
    rng = np.random.default_rng(int(1e6 * s)); out = []
    for k in range(STARTS):
        z = rng.uniform(-0.99, 0.99, 4); y = np.concatenate((np.arctanh(z), rng.uniform(0, 2 * np.pi, 4)))
        r = minimize(lambda v: V(s, v), y, method="BFGS", options=dict(gtol=1e-8, maxiter=500))
        lat = np.degrees(np.arcsin(np.tanh(r.x[:4]))); o = np.argsort(lat); lon = np.degrees(np.mod(r.x[4:] - r.x[4:][o[0]], 2 * np.pi))[o]
        out.append((r.fun, tuple(np.round(lat[o], 2)), tuple(np.round(lon, 1)), np.abs(r.jac).max(), r.x))
    out.sort(key=lambda f: f[:4]); groups = []
    for f in out:
        if groups and abs(f[0] - groups[-1][0][0]) < 3e-6: groups[-1].append(f)
        else: groups.append([f])
    return groups
def printed(s, groups):
    text = "s = %.6f (%.2f deg), Mercator %.8f, %d descents\n" % (s, np.degrees(np.arcsin(s)), mercator(s), STARTS)
    for g in groups: text += "  V = %.8f  latitudes %s  longitudes %s  |grad| %.0e  count %d\n" % (g[0][0], [float(v) for v in g[0][1]], [float(v) for v in g[0][2]], g[0][3], len(g))
    return text


if __name__ == "__main__":
    print("1. the descents of anchor_survey.py, repeated"); FOUND = {}
    for run in RUNS:
        FOUND[run] = descents(float(run))
        check(printed(float(run), FOUND[run]) == (HERE / f"anchor_survey_{run}.log").read_text(encoding="utf-8"), f"s = {run}: the {STARTS} end points give anchor_survey_{run}.log")

    s = 0.80; W = lambda P: V(s, y_of(P))
    print("\n2. s = 0.80, the end point V = 0.03068763")
    group = [g for g in FOUND["0.80"] if "%.8f" % g[0][0] == "0.03068763"]; check(len(group) == 1 and len(group[0]) == 1, "one descent of the 120 ends there")
    y = group[0][0][4]; P = xyz(y); o = np.argsort(y[:4]); y = y[np.concatenate((o, o + 4))]; P = P[o]; near = colatitude(P)
    print("   cone point | ordinate t | longitude, rad | latitude, deg | distance from the nearer pole, deg | 1 / cosh t")
    for j in range(4): print("      %d | %.12f | %.12f | %.8f | %.1e | %.3e" % (j + 1, y[j], y[4 + j], np.degrees(np.arcsin(np.tanh(y[j]))), near[j], 1 / np.cosh(y[j])))
    print("   variance in the coordinates of the descent %.10f, from the points on the sphere %.10f" % (V(s, y), W(P)))
    check("%.8f" % V(s, y) == "%.8f" % W(P) == "0.03068763", "both are 0.03068763")
    own = {h: np.array([(V(s, y + h * e) - V(s, y - h * e)) / (2 * h) for e in np.eye(8)]) for h in (1e-4, 1e-5)}; reg = {h: grad(W, P, h) for h in own}
    print("   gradient in the coordinates of the descent (d/dt, d/dlam) and in the regular chart (two orthonormal directions, per radian), step 1e-4")
    for j in range(4): print("      %d | %+.1e %+.1e | %+.6f %+.6f | length in the regular chart %.6f" % (j + 1, own[1e-4][j], own[1e-4][4 + j], *(0.0 if abs(v) < 5e-7 else v for v in reg[1e-4][2 * j:2 * j + 2]), np.hypot(*reg[1e-4][2 * j:2 * j + 2])))
    slope = np.hypot(*reg[1e-4][:2]); others = np.abs(reg[1e-4][2:]).max()
    change = {n: np.abs(g[1e-4] - g[1e-5]).max() for n, g in (("descent", own), ("regular", reg))}
    check(change["descent"] < 1e-8 and change["regular"] < 1e-8, "the steps 1e-4 and 1e-5 give the same gradients within 1e-8")
    check(np.abs(own[1e-4]).max() < 3e-7, "in the coordinates of the descent every component is below 3e-7")
    check(slope > 0.01 and others < 3e-7, "in the regular chart the gradient in the cone point at the pole is above 0.01, and every component in the three others is below 3e-7")
    fr = frame(P); g = reg[1e-4] / np.linalg.norm(reg[1e-4])
    print("   along the direction of steepest descent, displacement in deg and change of the variance:", "; ".join("%g %+.2e" % (a, W(chart(P, fr, -np.tan(np.radians(a)) * g)) - W(P)) for a in (0.1, 1, 2)))

    print("\n3. descent from that end point in the regular chart"); Q = P
    for k in range(8):
        fr = frame(Q); r = minimize(lambda u: W(chart(Q, fr, u)), np.zeros(8), method="BFGS", options=dict(gtol=1e-9)); Q = chart(Q, fr, r.x)
        if np.abs(r.x).max() < 1e-6: break
    ev = np.linalg.eigvalsh(hess(W, Q)); gQ = np.abs(grad(W, Q)).max(); rho, c, v_pair = ep.minimum(s)
    cap, theta = np.degrees(np.arcsin((1 - rho * rho) / (1 + rho * rho))), np.degrees(np.arccos(c))
    print("   start %.10f, end %.10f, %s" % (W(P), W(Q), places(Q)))
    print("   Hessian at the end, eigenvalues in the regular chart:", " ".join("%.4f" % (0 if abs(v) < 5e-5 else v) for v in ev))
    print("   minimizer of the equatorial-pair family: %.10f, cap points at +-%.2f deg, equatorial points at +-%.2f deg from the opposite meridian" % (v_pair, cap, theta))
    E = xyz(np.array([np.arctanh(np.sin(np.radians(cap))), -np.arctanh(np.sin(np.radians(cap))), 0, 0, np.pi, np.pi, np.radians(theta), -np.radians(theta)]))
    print("   variance.py at that minimizer: %.10f" % W(E))
    pairs = lambda P: np.sort([angle(P[[j]], P[[l]])[0] for j in range(4) for l in range(j)]); lats = lambda P: np.sort(np.abs(np.degrees(np.arcsin(P[:, 2]))))
    check(gQ < 1e-7, "every component of the gradient at the end is below 1e-7 in the regular chart")
    check(negative(ev) == 0 and (ev > 1e-3).sum() == 7, "the Hessian at the end is positive in the seven directions other than the common rotation")
    check(abs(W(Q) - W(E)) < 1e-9 and abs(W(Q) - v_pair) < 1e-8, "the variance at the end is that of this minimizer, within 1e-9 by variance.py and within 1e-8 of the evaluation of the family")
    check(np.abs(pairs(Q) - pairs(E)).max() < 0.01 and np.abs(lats(Q) - lats(E)).max() < 0.01, "the latitudes and the six distances between cone points are those of that minimizer within 0.01 deg")

    print("\n4. all end points in the regular chart, by group")
    print("   V | count | with a cone point within 0.1 deg of a pole | largest gradient component | farthest from a stationary point, deg | negative Hessian eigenvalues there | latitudes and longitudes of the lowest member")
    total = tested = polar_points = 0; bad = []
    for run in RUNS:
        s = float(run); W = lambda P: V(s, y_of(P)); print(f"   s = {run}")
        for g in FOUND[run]:
            Ps = [xyz(f[4]) for f in g]; total += len(g); at = sum(colatitude(P).min() < 0.1 for P in Ps); head = "      %.8f | %d | %d | " % (g[0][0], len(g), at)
            close = [separation(P) < 2 for P in Ps]; assert all(close) or not any(close)
            if all(close): print(head + "two cone points closer than 2 deg, no test | " + places(Ps[0]), flush=True); continue
            gs = [np.abs(grad(W, P)).max() for P in Ps]; tested += len(g); polar_points += at; far = 0.0; counts = set(); lost = 0
            for k, (P, m) in enumerate(zip(Ps, gs)):
                S = P if m < 1e-6 else newton(W, P)
                if S is None or (m >= 1e-6 and (np.abs(grad(W, S)).max() > 1e-8 or angle(S, P).max() > 0.1)): lost += 1; bad.append((run, "%.8f" % g[k][0], m)); continue
                far = max(far, angle(S, P).max())
                if k == 0: counts.add(negative(np.linalg.eigvalsh(hess(W, S))))
            print(head + "%.1e | %s | %s | %s" % (max(gs), "none within 0.1" if lost else "%.3f" % far, "-" if lost else counts.pop(), places(Ps[0])), flush=True)
    print(f"   {total} end points, {tested} with cone points at least 2 deg apart, {polar_points} of these with a cone point within 0.1 deg of a pole; not stationary: {len(bad)}")
    check(total == 5 * STARTS, "every end point is in a group")
    check([b[:2] for b in bad] == [("0.80", "0.03068763")], "the end point V = 0.03068763 at s = 0.80 is the only one that is not stationary")

    print("\n5. the polar orbit"); W = lambda P: V_polar(y_of(P)); y0 = np.load(POLAR / "y0.npy"); P0 = xyz(y0); v0 = V_polar(y0)
    m = np.abs(grad(W, P0)).max(); print("   minimum %.10f, %s" % (v0, places(P0)))
    check(m < 1e-7, "every component of its gradient is below 1e-7 in the regular chart")
    num = lambda t: [float(x) for x in re.findall(r"float64\((-?[\d.]+)\)", t)]
    rows = re.findall(r"^V - V\(y0\) = ([\d.]+)  negative eigenvalues (\d)  latitudes (.*?)  longitudes (.*)$", (POLAR / "polar_stationary_points_check.log").read_text(encoding="utf-8"), re.M)
    print("   the other stationary points as printed (0.01 deg in latitude, 0.1 deg in longitude): V - minimum in the log | nearest cone point to a pole, deg | largest gradient component | distance to the stationary point, deg | V - minimum there | negative eigenvalues there, in the log")
    good = 0
    for v, neg, la, lo in rows[1:]:
        la, lo = np.radians(num(la)), np.radians(num(lo)); P = xyz(np.concatenate((np.arctanh(np.sin(la)), lo))); head = "      %s | %.2f | " % (v, colatitude(P).min())
        if separation(P) < 2: print(head + "two cone points coincide in the digits printed, no test"); continue
        S = newton(W, P); assert S is not None; n = negative(np.linalg.eigvalsh(hess(W, S)))
        ok = np.abs(grad(W, S)).max() < 1e-8 and angle(S, P).max() < 0.1 and abs(W(S) - v0 - float(v)) < 1.5e-6 and n == int(neg); good += ok
        print(head + "%.1e | %.3f | %.6f | %d, %s" % (np.abs(grad(W, P)).max(), angle(S, P).max(), W(S) - v0, n, neg))
    check(good == 3, "the three stationary points with a line of their own in the survey are stationary within 0.1 deg of the printed positions, with the values and the counts of the log")
    print("\n" + ("PASS" if not failed else "FAIL")); sys.exit(bool(failed))
