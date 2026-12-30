"""Fleet values of the three p2 families of the notes, in floating point: for the fleets of fleet_2026-10-15.json and
fleet_2026-12-07.json, the mean and the maximum over the satellites of the standard deviation of ln k under each
satellite's occupancy measure, at Peirce's square, at M* of report.md section 7.2, at the minimizing member of the
symmetric family M(alpha, beta), of the two-ring family and of the pole-triangle family; for the later fleet also at
the best configuration found by descent of the mean over all eight coordinates from four starts; with the per-satellite
best known values, the Mercator limit or a family minimum, as a reference that no single configuration attains.

    uv run --locked python occupancy_fleet_family_check.py > occupancy_fleet_family_check.log
"""
import json, pathlib, numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_collision_check as oc
from numerics.conformal.checks import occupancy_equatorial_pair_check as eq
from numerics.conformal.checks import occupancy_pole_triangle_check as pt

rad = np.radians
def sig(S, pts): return np.array([np.sqrt(oc.variance(s, pts)) for s in S])
def M(a, b): return [(np.sin(a), 0.0), (-np.sin(a), 0.0), (0.0, np.pi + b), (0.0, np.pi - b)]
def ring(p): return [(np.sin(p) * (-1) ** k, k * np.pi / 2) for k in range(4)]
def tri(p): return [(1.0, 0.0)] + [(np.sin(p), k * 2 * np.pi / 3) for k in range(3)]
def free(x): return [(np.tanh(x[j]), x[4 + j]) for j in range(4)]
def best(f, starts, **kw):
    r = min((minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-9, maxfev=3000), **kw) for x0 in starts), key=lambda r: r.fun)
    return r.x, r.fun

if __name__ == "__main__":
    rng = np.random.default_rng(20261207)
    for name in ("fleet_2026-10-15.json", "fleet_2026-12-07.json"):
        sats = json.loads((pathlib.Path(__file__).parents[1] / name).read_text())
        incs = sorted(float(x["INCLINATION"]) for x in sats); S = np.sin(rad(incs))
        print(f"\n{name}: {len(incs)} satellites, inclinations {incs}", flush=True)
        def row(label, pts, note=""):
            v = sig(S, pts); print(f"  {label:44s} F_mean {v.mean():.5f}  F_max {v.max():.5f}  {note}", flush=True)
        row("Peirce's square", ring(0.0))
        row("Lee vertex-up", tri(rad(-19.4712)))
        row("M*, alpha 58.6, beta 56.6", M(rad(58.6), rad(56.6)))
        row("regular member of M, 54.74", M(rad(54.7356), rad(54.7356)))
        for crit, fn in (("F_mean", np.mean), ("F_max", np.max)):
            print(f" minimizing {crit}")
            x, f = best(lambda x: fn(sig(S, M(*x))), [rad([58.6, 56.6]), rad([50, 50]), rad([70, 60])])
            row("  M(alpha, beta)", M(*x), f"alpha {np.degrees(x[0]):.2f} beta {np.degrees(x[1]):.2f}")
            x, f = best(lambda x: fn(sig(S, ring(x[0]))), [rad([10.0]), rad([50.0]), rad([70.0])])
            row("  two-ring family", ring(x[0]), f"latitude {np.degrees(x[0]):.2f}")
            x, f = best(lambda x: fn(sig(S, tri(x[0]))), [rad([-19.47]), rad([-40.0]), rad([10.0])])
            row("  pole-triangle family", tri(x[0]), f"latitude of the parallel {np.degrees(x[0]):.2f}")
        if name.endswith("12-07.json"):
            a, b = rad(58.6), rad(56.6)
            starts = [np.array([np.arctanh(np.sin(a)), -np.arctanh(np.sin(a)), 0, 0, 0, 0, np.pi + b, np.pi - b]),
                      np.array([3.0, -0.35, -0.35, -0.35, 0, 0, 2.1, 4.2])]
            starts += [np.concatenate([np.arctanh(rng.uniform(-0.95, 0.95, 4)), rng.uniform(0, 2 * np.pi, 4)]) for _ in range(2)]
            for x0 in starts:
                x, f = best(lambda x: np.mean(sig(S, free(x))), [x0])
                lat = np.degrees(np.arcsin(np.tanh(x[:4]))); lon = np.degrees((x[4:] - x[4]) % (2 * np.pi))
                row("  descent of F_mean, eight coordinates", free(x), "latitudes " + " ".join(f"{v:+.1f}" for v in lat) + "; longitudes " + " ".join(f"{v:.1f}" for v in lon))
        ref = []
        for s in S:
            c = [np.sqrt(pt.mercator(s)), np.sqrt(eq.minimum(s)[2])]
            if s >= 0.62: c.append(np.sqrt(pt.minimum(s)[0]))
            if s > 0.6944: c.append(np.sqrt(pt.two_ring(s)))
            ref.append(min(c))
        print(f"  per-satellite best known: mean {np.mean(ref):.5f}  max {np.max(ref):.5f}")
        print("   " + " ".join(f"{v:.4f}" for v in ref), flush=True)
