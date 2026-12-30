"""Floating point: the fleet objectives F_mean and F_max of report.md, section 3.3, under the occupancy measures, at the
best end points of the two occupancy searches of report.md, section 7.2, and at four members of the family M(alpha, beta),
on the quadrature of the search and on two finer evaluations.

M(alpha, beta) has the cone points (+alpha, 0), (-alpha, 0), (0, 180 - beta), (0, 180 + beta) in (latitude, longitude),
turned here by 328 deg about the Earth's axis as in opt4_check.py, so that the meridian pair is at 32 W.  The members are
M* = M(58.6, 56.6), M regular = M(arctan sqrt 2, arctan sqrt 2) and the two minima of the family of
notes/fleet/fleet-optimum.md, sections 5 and 6.  The end points are the first four of opt4_round1.json for occ_mean and
for occ_max.  The three evaluations, for the twelve orbits of fleet_2026-12-07.json:
    search   the quadrature of the search, 96 arguments of latitude by 96 longitudes (opt4.occupancy_points);
    fine     the same rule on 720 by 1440, as in opt4_check.py, part 9;
    kernel   occupancy_kernel.sigma, which has no grid in longitude, by adaptive quadrature in the argument of latitude
             with the tolerance 1e-10 for each integral, two orders of magnitude below the narrowest comparison, part 3.

1. The search quadrature against opt4_round1.json and against the digits of opt4_round1.log.
2. M* and M regular against opt4_check.log, part 9, on both quadratures.
3. The kernel form against the enclosures of fleet-optimum.md, sections 5 and 6.  The angles are given there to 1e-5 deg.
   At the minimum of F_mean the gradient vanishes, and the value is required within the enclosure, 1e-8 on either side of
   0.17236352.  At the minimum of F_max the two largest variances cross with the slopes -0.0734 and 0.0091 in the ordinate
   (occupancy_fleet_optimum_check.log), so half a unit of the last digit of alpha changes F_max by up to 3e-8; the value is
   required within 5e-8 of 0.19383360.
4. The three evaluations of the twelve configurations.  The fine quadrature is required within 1e-4 of the kernel form and
   the quadrature of the search within 0.003, the two bounds that report.md, section 7.2, states for the named maps.
5. On the search quadrature a rotation about the Earth's axis moves the cone points relative to the grid and changes the
   value; it does not change the value of the measure.  Smallest and largest value of F_mean and of F_max over the
   rotations by 0, 0.25, ..., 3.5 deg, which cover one step of the grid in longitude, 3.75 deg.
6. The best end point for F_max less the minimum of F_max in the family, and the best end point for F_mean less the
   minimum of F_mean in the family, on each evaluation, with the meridian pair of the members at 32 W; and how many of
   the 63 end points of each search are below the minimum of the family, by the kernel form.
Each comparison prints PASS or FAIL.  The run takes about two minutes.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_search_end_points_check.py.

    uv run --locked python numerics/conformal/checks/occupancy_search_end_points_check.py > numerics/conformal/checks/occupancy_search_end_points_check.log
"""
import json
import re

import numpy as np

from numerics import ROOT
from numerics.conformal.checks.occupancy_kernel import sigma, unit
from numerics.conformal.opt4 import lnk, occupancy_points, wstd

HERE = ROOT / "conformal"
TET = float(np.rad2deg(np.arctan(np.sqrt(2))))                  # 54.7356 deg
ROT = 328.0
NAMES = {"M*": "M* = M(58.6, 56.6)", "M regular": "M regular = M(54.74, 54.74)"}      # the labels of opt4_check.log


def turn(A, deg):
    c, s = np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg))
    return A @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def family(alpha, beta):
    return turn(np.array([unit(alpha, 0), unit(-alpha, 0), unit(0, 180 - beta), unit(0, 180 + beta)]), ROT)


def grid(points, A):
    v = [wstd(lnk(P, A)) for P in points]
    return np.array([np.mean(v), np.max(v)])


def kernel(A, incs):
    v = [sigma(A, [0.5] * 4, inc_deg=i, tol=1e-10) for i in incs]
    return np.array([np.mean(v), np.max(v)])


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return bool(ok)


def main():
    ok = True
    with open(HERE / "fleet_2026-12-07.json") as file:
        incs = [float(s["INCLINATION"]) for s in json.load(file)]
    iota = [min(i, 180 - i) for i in incs]
    coarse, fine = [occupancy_points(i) for i in incs], [occupancy_points(i, 720, 1440) for i in incs]
    with open(HERE / "opt4_round1.json") as file:
        ends = json.load(file)
    log = (HERE / "opt4_round1.log").read_text()

    print("1. the search quadrature against opt4_round1.json and opt4_round1.log: F_mean, F_max")
    cfg, col = {}, {"occ_mean": 0, "occ_max": 1}
    for name, j in col.items():
        lines = log.split(f"== minimize {name}:")[1].split("\n== ")[0].splitlines()[1:5]
        for n, line in enumerate(lines):
            A = np.array(ends[name][n]["points"]); v = grid(coarse, A)
            recorded = re.search(r"occ_mean=([\d.]+) occ_max=([\d.]+)", line).groups()
            here = tuple(f"{x:.3f}" for x in v); gap = abs(v[j] - ends[name][n]["value"])
            ok &= report(here == recorded and gap < 1e-12, f"{name} #{n + 1}  {here[0]} {here[1]}, recorded {recorded[0]} {recorded[1]}; the stored value within 1e-12")
            cfg[f"{name} #{n + 1}"] = A
    cfg["M*"], cfg["M regular"] = family(58.6, 56.6), family(TET, TET)
    cfg["min F_mean in M"], cfg["min F_max in M"] = family(58.46544, 57.60720), family(54.61413, 52.31149)
    value = {n: (grid(coarse, A), grid(fine, A), kernel(A, iota)) for n, A in cfg.items()}

    print("\n2. against opt4_check.log, part 9: F_mean on 96 x 96 and 720 x 1440, F_max on both")
    part = (HERE / "opt4_check.log").read_text().split("9. fleet occupancy objectives")[1]
    for n, label in NAMES.items():
        recorded = re.search(re.escape(label) + r"\s+([\d.]+) -> ([\d.]+) ; ([\d.]+) -> ([\d.]+)", part).groups()
        c, f, _ = value[n]; here = tuple(f"{x:.4f}" for x in (c[0], f[0], c[1], f[1]))
        ok &= report(here == recorded, f"{n:10s} {' '.join(here)}, recorded {' '.join(recorded)}")

    print("\n3. the kernel form against fleet-optimum.md, sections 5 and 6")
    a, b = value["min F_mean in M"][2][0], value["min F_max in M"][2][1]
    ok &= report(abs(a - 0.17236352) < 1e-8, f"F_mean at alpha 58.46544, beta 57.60720: {a:.8f}, enclosed 0.17236352, within 1e-8")
    ok &= report(abs(b - 0.19383360) < 5e-8, f"F_max  at alpha 54.61413, beta 52.31149: {b:.8f}, enclosed 0.19383360, within 5e-8")

    print("\n4. F_mean / F_max")
    print(f"   {'configuration':16s}  {'search, 96 x 96':19s}  {'fine, 720 x 1440':19s}  kernel form")
    for n, (c, f, k) in value.items():
        print(f"   {n:16s}  {c[0]:.5f} / {c[1]:.5f}    {f[0]:.5f} / {f[1]:.5f}    {k[0]:.6f} / {k[1]:.6f}")
    worst = max(np.abs(f - k).max() for _, f, k in value.values())
    ok &= report(worst < 1e-4, f"fine quadrature and kernel form within 1e-4, largest difference {worst:.1e}")
    worst = max(np.abs(c - k).max() for c, _, k in value.values())
    ok &= report(worst < 3e-3, f"search quadrature and kernel form within 0.003, largest difference {worst:.5f}")

    print("\n5. search quadrature, smallest and largest value under rotation about the Earth's axis")
    for n, A in cfg.items():
        v = np.array([grid(coarse, turn(A, d)) for d in np.arange(0, 3.75, 0.25)]); lo, hi = v.min(axis=0), v.max(axis=0)
        print(f"   {n:16s}  F_mean {lo[0]:.5f} to {hi[0]:.5f}   F_max {lo[1]:.5f} to {hi[1]:.5f}", flush=True)

    print("\n6. the best end point of a search less the minimum of the family, meridian pair of the member at 32 W")
    for name, j, text in (("occ_max", 1, "F_max"), ("occ_mean", 0, "F_mean")):
        e, m = value[f"{name} #1"], value[f"min {text} in M"]
        print(f"   {text:6s}  search {e[0][j] - m[0][j]:+.5f}   fine {e[1][j] - m[1][j]:+.5f}   kernel {e[2][j] - m[2][j]:+.6f}")
    for name, j, text in (("occ_max", 1, "F_max"), ("occ_mean", 0, "F_mean")):
        m = value[f"min {text} in M"][2][j]; v = np.array([kernel(np.array(e["points"]), iota)[j] for e in ends[name]])
        print(f"   {text:6s}  kernel form at all {len(v)} end points: smallest {v.min():.6f}; below the minimum of the family: {(v < m).sum()}", flush=True)

    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
