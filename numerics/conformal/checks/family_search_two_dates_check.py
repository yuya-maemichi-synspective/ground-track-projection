"""Floating point: the search in the family M(alpha, beta) of opt4_round2.py on the fleet elements of two dates (report.md,
section 7.2, A symmetric family and oblique Lee), and the member of the family that the best end point of the search over
all eight coordinates is.

The search is that of opt4_round2.py: Nelder-Mead from alpha = beta = 55 deg on the occupancy values of the 96 by 96
quadrature of opt4.py. The elements are those of fleet_2026-12-07.json, the fleet of report.md, and of
fleet_2026-10-15.json, without the satellite at 38.0175 deg.

1. The end points on the elements of 2026-12-07 against opt4_round2.log and cone_point_land_distance_check.log.
2. The end points on the elements of 2026-10-15, and F_mean at M(58.6, 56.6), M* of report.md, on both.
3. The search for F_mean from two other starts, on both.
4. The first end point for occ_mean in opt4_round1.json as a member of the family.
Run from the top of the archive as

    uv run --locked python numerics/conformal/checks/family_search_two_dates_check.py > numerics/conformal/checks/family_search_two_dates_check.log
"""
import json

import numpy as np
from scipy.optimize import minimize

from numerics import ROOT
from numerics.conformal.opt4 import Problem, unit

HERE = ROOT / "conformal"
DATES = ("2026-12-07", "2026-10-15")


def member(a, b):
    return unit(np.array([a, -a, 0.0, 0.0]), np.array([0.0, 0.0, 180.0 - b, 180.0 + b]))


def search(problem, name, start=55.0):
    f = problem.objective(name)
    r = minimize(lambda x: f(member(x[0], x[1])), [start, start], method="Nelder-Mead", options={"xatol": 0.05, "fatol": 1e-6})
    return r.x[0], r.x[1], r.fun


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return bool(ok)


def main():
    ok, problem = True, {d: Problem(str(HERE / f"fleet_{d}.json"), with_tracks=False) for d in DATES}
    end = {(d, o): search(problem[d], o) for d in DATES for o in ("occ_mean", "occ_max")}
    log = (HERE / "opt4_round2.log").read_text(encoding="utf-8")
    land = (HERE / "checks" / "cone_point_land_distance_check.log").read_text(encoding="utf-8")

    print("1. the elements of 2026-12-07")
    for o in ("occ_mean", "occ_max"):
        a, b, f = end[DATES[0], o]
        ok &= report(f"  argmin {o}: alpha={a:.1f} beta={b:.1f}  value={f:.3f}\n" in log, f"{o}: alpha {a:.1f}, beta {b:.1f}, value {f:.3f}, as in opt4_round2.log")
    a, b, _ = end[DATES[0], "occ_mean"]
    ok &= report(f"M*, alpha {a:.3f}, beta {b:.3f}, rotated" in land, f"occ_mean: alpha {a:.3f}, beta {b:.3f}, as in cone_point_land_distance_check.log")

    print("\n2. end points: elements | satellites | F_mean: alpha, beta, value | F_max: alpha, beta, value | F_mean at M(58.6, 56.6)")
    for d in DATES:
        m, x = end[d, "occ_mean"], end[d, "occ_max"]
        print(f"   {d} | {len(problem[d].incs)} | {m[0]:.4f} {m[1]:.4f} {m[2]:.6f} | {x[0]:.4f} {x[1]:.4f} {x[2]:.6f} | {problem[d].objective('occ_mean')(member(58.6, 56.6)):.6f}")
    a, b, _ = end[DATES[1], "occ_mean"]
    ok &= report((f"{a:.1f}", f"{b:.1f}") == ("58.6", "56.6"), "F_mean, elements of 2026-10-15: to one decimal the end point is M(58.6, 56.6)")
    old, new = (sorted(problem[d].incs) for d in (DATES[1], DATES[0]))
    near = [min(range(len(new)), key=lambda j: abs(new[j] - i)) for i in old]
    left = [new[j] for j in range(len(new)) if j not in near]
    ok &= report(len(set(near)) == len(old) and left == [38.0175], "the satellite of 2026-12-07 without a counterpart in the earlier elements is at 38.0175 deg")

    print("\n3. F_mean from alpha = beta = 50 and 60 deg: elements | start | alpha, beta, value")
    for d in DATES:
        for start in (50.0, 60.0):
            a, b, f = search(problem[d], "occ_mean", start)
            print(f"   {d} | {start:.0f} | {a:.4f} {b:.4f} {f:.6f}")

    print("\n4. the first end point for occ_mean in opt4_round1.json")
    A = np.array(json.loads((HERE / "opt4_round1.json").read_text(encoding="utf-8"))["occ_mean"][0]["points"])
    A = A[np.argsort(-A[:, 2])]
    lat, lon = np.degrees(np.arcsin(A[:, 2])), np.degrees(np.arctan2(A[:, 1], A[:, 0]))
    wrap = lambda x: (x + 180.0) % 360.0 - 180.0
    mid = lon[0] + wrap(lon[3] - lon[0]) / 2 + 180.0
    alpha, sides = (lat[0] - lat[3]) / 2, [abs(wrap(lon[j] - mid)) for j in (1, 2)]
    beta = sum(sides) / 2
    print(f"   latitudes {' '.join(f'{x:+.3f}' for x in lat)}; alpha {alpha:.4f}, beta {beta:.4f} (sides {sides[0]:.4f} and {sides[1]:.4f}); meridian pair {abs(wrap(lon[3] - lon[0])):.4f} deg apart")
    ok &= report((f"{alpha:.1f}", f"{beta:.1f}") == ("58.9", "58.1"), "to one decimal the member M(58.9, 58.1)")
    print("\nPASS" if ok else "\nFAIL")


if __name__ == "__main__":
    main()
