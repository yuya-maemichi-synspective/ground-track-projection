"""Floating point: local descents of the fleet objective F_max of report.md, section 3.3, over all configurations of four
cone points of weight 1/2, under the occupancy measures of the twelve orbits of fleet_2026-12-07.json.

F_max is the largest of the twelve standard deviations sigma_j of ln k.  It has a kink where two orbits attain it, as at
the minimum of the family M(alpha, beta) (notes/fleet/fleet-optimum.md, section 6), so it is minimized in the smooth form
    minimize t subject to sigma_j <= t for j = 1, ..., 12,
by sequential quadratic programming (SLSQP) in the four latitudes, three longitudes and t.  The longitude of the first cone
point is held at 0, since a rotation about the Earth's axis changes no sigma_j.

Two evaluations of the kernel form of the variance are used.
    descent  occupancy_collision_check.variance: the Fourier form of the kernel on fixed Gauss-Legendre nodes, with the
             phase cut at the latitudes of the cone points; the gradients are central differences of step 1e-5 rad;
    kernel   occupancy_kernel.sigma, by adaptive quadrature with the tolerance 1e-10 for each integral.
A descent stops when a step of SLSQP changes t by less than 1e-10, or after 100 iterations.  It is then restarted from its
own result until a restart lowers F_max by less than 1e-9, at most 8 times.  The values printed are those of the kernel.

1. The kernel at the minimum of F_max in the family, alpha = 54.61413, beta = 52.31149 deg, against the enclosed value
   0.19383360 of fleet-optimum.md, section 6, within 5e-8 as in occupancy_search_end_points_check.py; and the two
   evaluations against each other there, within 1e-9 for each orbit.
2. The descents, from 22 starts: two points of the curve q(a) = q* + a v + a^2 d / 2 of fleet-optimum.md, section 6, which
   leaves the family at its minimum q*, at a = 0.02 and a = 0.1; the best four end points of the search for F_max of
   report.md, section 7.2 (occ_max in opt4_round1.json); eight starts at q* with normal deviates added to the seven
   coordinates, four of standard deviation 5 deg and four of 20 deg; and eight starts uniform on the sphere.  Each end
   point is printed with its cone points in the order of decreasing latitude, the first at longitude 0, turned and
   reflected in a meridian so that the last has a longitude from 0 to 180 deg.
3. The configuration with the lowest value, its cone points rounded to 1e-5 deg: the twelve sigma_j, the orbits that attain
   the maximum within 1e-7, F_max and F_mean.
4. The first-order condition there: the weights w_j >= 0 of sum 1 on the orbits that attain the maximum for which the sum of
   w_j grad sigma_j is shortest, and the length of that sum, per radian, required below 1e-5.
5. The same configuration by the midpoint rule on 720 by 1440 and on 1440 by 2880 nodes (opt4.occupancy_points), which
   shares no code with the kernel, and F_max of the family minimum on the same nodes.  On the finer rule both values are
   required within 2e-5 of the kernel.
6. The lowest value less the minimum of F_max in the family, by the kernel and on the finer rule, which must agree in sign.
A descent is local: its end is an upper bound of the minimum of F_max and proves no minimum.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_fleet_maximum_descent_check.py.

    uv run --locked python numerics/conformal/checks/occupancy_fleet_maximum_descent_check.py > numerics/conformal/checks/occupancy_fleet_maximum_descent_check.log
"""
import json

import numpy as np
from scipy.optimize import minimize, nnls

from numerics import ROOT
from numerics.conformal.checks.occupancy_collision_check import variance
from numerics.conformal.checks.occupancy_kernel import sigma, unit
from numerics.conformal.opt4 import lnk, occupancy_points, wstd

HERE = ROOT / "conformal"
ALPHA, BETA, ENCLOSED = 54.61413, 52.31149, 0.19383360          # fleet-optimum.md, section 6
SEED, STEP = 20261229, 1e-5

with open(HERE / "fleet_2026-12-07.json") as file:
    INC = sorted(float(s["INCLINATION"]) for s in json.load(file))
IOTA = [min(i, 180 - i) for i in INC]


def full(x):
    """latitudes and longitudes in radians of the coordinates x: four latitudes, then the longitudes of points 2 to 4"""
    return x[:4], np.r_[0.0, x[4:7]]


def fast(x):
    la, lo = full(x)
    return np.array([np.sqrt(variance(np.sin(np.radians(i)), list(zip(np.sin(la), lo)))) for i in IOTA])


def slopes(x):
    return np.array([(fast(x + STEP * e) - fast(x - STEP * e)) / (2 * STEP) for e in np.eye(7)]).T


def points(x):
    return np.array([unit(a, b) for a, b in np.degrees(np.stack(full(x), axis=1))])


def kernel(x):
    return np.array([sigma(points(x), [0.5] * 4, inc_deg=i, tol=1e-10) for i in IOTA])


def curve(a):
    """q(a) of fleet-optimum.md, section 6, from ordinates and longitudes to the coordinates x"""
    t, b = np.arctanh(np.sin(np.radians(ALPHA))), np.radians(BETA)
    q = np.array([0, 0, t, -t, b, -b, np.pi, np.pi]) + a * np.array([0.6, -0.6, 0, 0, 0, 0, 1, -1]) + a * a / 2 * np.array([0, 0, 0.2, -0.2, 0, 0, 0, 0])
    return np.r_[np.arcsin(np.tanh(q[:4])), q[5:] - q[4]]


def coordinates(A):
    lo = np.arctan2(A[:, 1], A[:, 0])
    return np.r_[np.arcsin(A[:, 2]), lo[1:] - lo[0]]


def standard(x):
    """the configuration in the order and position in which it is printed"""
    P = points(x); P = P[np.argsort(-P[:, 2])]
    la, lo = np.arcsin(P[:, 2]), np.arctan2(P[:, 1], P[:, 0]); lo = (lo - lo[0] + np.pi) % (2 * np.pi) - np.pi
    return np.r_[la, (lo if lo[3] >= 0 else -lo)[1:]]


def descend(x):
    value, rounds, steps = fast(x).max(), 0, 0
    for _ in range(9):
        o = minimize(lambda z: z[7], np.r_[x, value], jac=lambda z: np.r_[np.zeros(7), 1.0], method="SLSQP",
                     constraints=dict(type="ineq", fun=lambda z: z[7] - fast(z[:7]), jac=lambda z: np.c_[-slopes(z[:7]), np.ones(12)]),
                     options=dict(ftol=1e-10, maxiter=100))
        new = fast(o.x[:7]).max(); gain = value - new; rounds, steps = rounds + 1, steps + o.nit
        if new < value:
            x, value = o.x[:7], new
        if gain < 1e-9:
            break
    return x, rounds, steps


def rule(x, nu, nl):
    A = points(x)
    return np.array([wstd(lnk(occupancy_points(i, nu, nl), A)) for i in IOTA])


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return bool(ok)


def show(x):
    la, lo = np.degrees(full(x))
    return " ".join(f"({a:+.4f}, {b:+.4f})" for a, b in zip(la, lo))


def main():
    ok = True
    print("1. the minimum of F_max in the family M")
    q = curve(0.0); family = kernel(q)
    ok &= report(abs(family.max() - ENCLOSED) < 5e-8, f"F_max by the kernel {family.max():.8f}, enclosed {ENCLOSED:.8f}, within 5e-8; F_mean {family.mean():.6f}")
    ok &= report(np.abs(fast(q) - family).max() < 1e-9, "the two evaluations agree within 1e-9 for each of the twelve orbits")

    with open(HERE / "opt4_round1.json") as file:
        ends = json.load(file)["occ_max"]
    rng = np.random.default_rng(SEED)
    starts = {f"curve, a = {a}": curve(a) for a in (0.02, 0.1)}
    starts |= {f"search occ_max #{n + 1}": coordinates(np.array(ends[n]["points"])) for n in range(4)}
    starts |= {f"family + {sd} deg #{n + 1}": q + np.radians(rng.normal(0, sd, 7)) for sd in (5, 20) for n in range(4)}
    starts |= {f"random #{n + 1}": np.r_[np.arcsin(rng.uniform(-1, 1, 4)), rng.uniform(-np.pi, np.pi, 3)] for n in range(8)}
    print(f"\n2. descents from {len(starts)} starts: F_max at the start; F_max and F_mean at the end; rounds and steps of SLSQP; the end point, (latitude, longitude) in degrees")
    found = []
    for name, x in starts.items():
        first = kernel(x).max(); x, rounds, steps = descend(x); x = standard(x); v = kernel(x); found.append((v.max(), x))
        print(f"   {name:20s} {first:.6f} -> {v.max():.6f}  {v.mean():.6f}   {rounds} {steps:3d}   {show(x)}", flush=True)
    low = min(v for v, _ in found); near = sum(v < low + 1e-6 for v, _ in found)
    print(f"   lowest F_max {low:.6f}; end points within 1e-6 of it: {near} of {len(found)}; end points below the minimum of the family: {sum(v < family.max() for v, _ in found)}")

    x = np.radians(np.round(np.degrees(min(found, key=lambda f: f[0])[1]), 5)); v = kernel(x); top = np.flatnonzero(v > v.max() - 1e-7)
    print("\n3. the configuration with the lowest F_max, cone points rounded to 1e-5 deg")
    la, lo = np.degrees(full(x))
    print("   cone points (latitude, longitude):", " ".join(f"({a:+.5f}, {b:+.5f})" for a, b in zip(la, lo)))
    print("   inclination   sigma_j")
    for j, i in enumerate(INC):
        print(f"   {i:9.4f}   {v[j]:.8f}{'   attains the maximum' if j in top else ''}")
    print(f"   F_max {v.max():.6f}   F_mean {v.mean():.6f}")

    G = slopes(x)[top]; big = 1e3                                  # least squares with the constraint sum w = 1 as a heavy row
    w = nnls(np.r_[G.T, big * np.ones((1, len(top)))], np.r_[np.zeros(7), big])[0]; w = w / w.sum(); size = np.linalg.norm(w @ G)
    print("\n4. first-order condition")
    ok &= report(size < 1e-5, "weights " + ", ".join(f"{a:.4f} at {INC[j]:.4f} deg" for a, j in zip(w, top)) + "; length of the weighted sum of the gradients below 1e-5")

    print("\n5. F_max by the midpoint rule: 720 x 1440; 1440 x 2880; kernel")
    fine = {}
    for name, y, k in (("lowest found", x, v), ("family", q, family)):
        a, b = rule(y, 720, 1440), rule(y, 1440, 2880); fine[name] = b
        print(f"   {name:13s} {a.max():.6f}; {b.max():.6f}; {k.max():.6f}   F_mean {a.mean():.6f}; {b.mean():.6f}; {k.mean():.6f}", flush=True)
        ok &= report(max(abs(b.max() - k.max()), abs(b.mean() - k.mean())) < 2e-5, "the finer rule and the kernel agree within 2e-5 in F_max and in F_mean")

    print("\n6. the lowest F_max found less the minimum of F_max in the family")
    d, e = v.max() - family.max(), fine["lowest found"].max() - fine["family"].max()
    ok &= report(d < 0 and e < 0, f"by the kernel {d:+.6f}, on the finer rule {e:+.6f}")
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
