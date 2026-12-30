"""Floating point: the fleet objectives of report.md, section 3.3, for cone-point configurations of the four tiling
signatures (report.md, section 7.2).

F_mean and F_max are the mean and the maximum, over the satellites of the fleet, of the standard deviation of ln k
under the occupancy measure of each satellite's inclination i (for a retrograde orbit, 180 deg - i).
ln k(p) = -(1/2) sum_j a_j ln(2 - 2 p.A_j) + const with a_j = 1 - 1/n_j for a cone point of order n_j.
The occupancy measure of a circular orbit is the image of the uniform measure in (u, longitude) under
sin(latitude) = sin(i) sin(u); it is integrated by the midpoint rule on a grid of arguments u by longitudes.

1. Named configurations on the grid 720 by 1440, against the values of report.md, section 7.2, where it has them.
2. For each signature and each objective: Nelder-Mead from 40 random configurations on the grid 48 by 96, each run
   stopped after 1500 iterations; the six best are continued, Nelder-Mead restarted from its own result, until a restart
   lowers the value by less than 1e-9; the three best are then evaluated on the grid 720 by 1440.
3. Summary: the smallest F_mean and F_max found for each signature, on the fine grid.
The search is local. It proves no minimum.
"""
import json
import numpy as np
from scipy.optimize import minimize
from numerics import ROOT

FLEET = ROOT / "conformal/fleet_2026-12-07.json"
inc = np.array([float(s["INCLINATION"]) for s in json.load(open(FLEET))])
IOTA = np.radians(np.minimum(inc, 180 - inc))
STARTS, REFINE = 40, 6


def grid(nu, nl):
    u = (np.arange(nu) + 0.5) / nu * np.pi - np.pi / 2          # half an orbit: the latitude runs once from -i to i
    lam = (np.arange(nl) + 0.5) / nl * 2 * np.pi
    S = np.sin(IOTA)[:, None] * np.sin(u)[None, :]
    return S, np.sqrt(1 - S * S), np.cos(lam), np.sin(lam)


def objectives(lat, lon, w, G):
    S, C, cl, sl = G
    f = 0.0
    for la, lo, a in zip(lat, lon, w):
        d = np.sin(la) * S[:, :, None] + np.cos(la) * C[:, :, None] * (np.cos(lo) * cl + np.sin(lo) * sl)[None, None, :]
        f = f - 0.5 * a * np.log(np.maximum(2 - 2 * d, 1e-300))
    sd = f.reshape(len(IOTA), -1).std(axis=1)
    return sd.mean(), sd.max()


COARSE, FINE = grid(48, 96), grid(720, 1440)
SIG = {"2222": [0.5] * 4, "333": [2 / 3] * 3, "442": [0.75, 0.75, 0.5], "632": [5 / 6, 2 / 3, 0.5]}
T = np.degrees(np.arctan(np.sqrt(2)))                           # 54.7356 deg
NAMED = [("Peirce (2222)", [0, 0, 0, 0], [0, 90, 180, 270], "2222", (0.209, 0.229)),
         ("M regular, the oblique Lee map (2222)", [T, -T, 0, 0], [0, 0, 180 - T, 180 + T], "2222", (0.1748, 0.1945)),
         ("M* = M(58.6, 56.6) (2222)", [58.6, -58.6, 0, 0], [0, 0, 180 - 56.6, 180 + 56.6], "2222", (0.1725, 0.1993)),
         ("Adams world in a square I (2222)", [90, -90, np.degrees(np.arccos(1 / 3)), -np.degrees(np.arccos(1 / 3))], [0, 0, 180, 180], "2222", None),
         ("Adams world in a square II (442)", [90, -90, 0], [0, 0, 180], "442", None),
         ("333, three points on the equator 120 deg apart", [0, 0, 0], [0, 120, 240], "333", None),
         ("632, orders 6 and 3 at the poles, 2 on the equator", [90, -90, 0], [0, 0, 180], "632", None)]


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text)
    return ok


def search(w, ob, rng):
    m = len(w)
    unpack = lambda v: (v[:m], np.r_[0.0, v[m:]])               # the first longitude is 0: the objectives do not depend on a rotation about the axis
    f = lambda v: objectives(*unpack(v), w, COARSE)[ob]
    ends = []
    for _ in range(STARTS):
        v0 = np.r_[np.arcsin(rng.uniform(-1, 1, m)), rng.uniform(-np.pi, np.pi, m - 1)]
        o = minimize(f, v0, method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-4, fatol=1e-7))
        ends.append((o.fun, o.x))
    ends.sort(key=lambda e: e[0])
    for j in range(REFINE):
        val, x = ends[j]
        for _ in range(12):
            o = minimize(f, x, method="Nelder-Mead", options=dict(maxiter=3000, xatol=1e-7, fatol=1e-10))
            gain = val - o.fun
            if o.fun < val:
                val, x = o.fun, o.x
            if gain < 1e-9:
                break
        ends[j] = (val, x)
    ends.sort(key=lambda e: e[0])
    return [(val, *unpack(x)) for val, x in ends]


def main():
    ok = True
    print(f"fleet: {len(inc)} satellites, inclinations taken as", " ".join(f"{x:.2f}" for x in np.degrees(IOTA)))
    print("\n1. named configurations, F_mean / F_max on the grid 720 by 1440")
    for name, la, lo, s, ref in NAMED:
        a = objectives(np.radians(la), np.radians(lo), SIG[s], FINE)
        print(f"   {name:52s} {a[0]:.4f} / {a[1]:.4f}", flush=True)
        if ref:
            tol = 0.0006 if len(f"{ref[0]}") < 6 else 0.00006
            ok &= report(abs(a[0] - ref[0]) < tol and abs(a[1] - ref[1]) < tol, f"report.md, section 7.2, has {ref[0]} / {ref[1]}")
    print(f"\n2. search: {STARTS} random starts for each signature and objective on the grid 48 by 96, the {REFINE} best continued to convergence;")
    print("   the three best, with F_mean / F_max on the grid 720 by 1440 and the points as (latitude, longitude) in the order of the weights")
    rng = np.random.default_rng(0)
    best = {}
    for s, w in SIG.items():
        for ob, label in ((0, "F_mean"), (1, "F_max")):
            ends = search(w, ob, rng)
            print(f"   {s} {label}: values on the coarse grid", " ".join(f"{e[0]:.4f}" for e in ends[:8]), "...", flush=True)
            for val, la, lo in ends[:3]:
                fine = objectives(la, lo, w, FINE)
                lo = np.where(np.cos(la) < 0, lo + np.pi, lo)       # a latitude past a pole is folded back below: that point lies on the opposite meridian
                la = np.arcsin(np.sin(la))
                pts = " ".join(f"({np.degrees(a):+.1f}, {np.degrees(b) % 360:.1f})" for a, b in zip(la, lo))
                print(f"      coarse {val:.4f}; fine {fine[0]:.4f} / {fine[1]:.4f}; {pts}", flush=True)
                best[s, label] = min(best.get((s, label), 9.0), fine[ob])
    print("\n3. smallest values found, on the grid 720 by 1440")
    print("   signature  weights                 F_mean   F_max")
    for s, w in SIG.items():
        print(f"   {s:9s}  {' '.join(f'{x:.3f}' for x in w):22s}  {best[s, 'F_mean']:.4f}   {best[s, 'F_max']:.4f}")
    ok &= report(all(best["2222", l] < best[s, l] for s in ("333", "442", "632") for l in ("F_mean", "F_max")), "the signature 2222 has the smallest value found for both objectives")
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
