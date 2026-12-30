"""Floating point: sigma_ls and CV_eps of seven maps on a fine set of inclinations (report.md, section 6.3, Figure 1).

The orbits, the maps and the two measures are those of the sweep of reeval.py: circular orbits at 500 km, 24 h at 10 s steps,
mean over six nodes 60 deg apart.  The inclinations are every 0.5 deg from 0 to 89 deg, every 0.1 deg from 89 to 90 deg, and
82.6 deg.  They hold the twelve inclinations up to 90 deg of reeval_sweep.md, those of the tables of section 6.3.  Up to 90 deg
the inclination of an orbit is its effective inclination.

1. The values at the twelve inclinations against reeval_sweep.md, in its three decimals.
2. sigma_ls of each map: the largest and the smallest value over the set, each with the first inclination at which it occurs.
3. sigma_ls of each map against the straight segments that join its values at the twelve inclinations: the largest absolute
   difference over the set, and the largest between 30 and 45 deg and between 87 and 90 deg.
4. Lee edge-up from 30 to 45 deg: the largest value, the inclinations at which sigma_ls is within 0.001 of it, and the value at
   38 deg beside the one under the occupancy measure in opt4_check.log, part 2.
5. Kavrayskiy VII from 87 to 90 deg.
6. sigma_ls from 15 deg up, and from 82.6 deg up: the range of each map.  The largest spread (standard deviation) over the six
   nodes, over the set.
7. The map with the lowest value, among all seven and among the three that tile the plane; and for each pair of maps the
   consecutive inclinations between which their order changes.  sigma_ls, then CV_eps.
8. The table: sigma_ls, then CV_eps.  plot_sweep.py reads the first.
Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/sweep_fine_check.py > numerics/conformal/checks/sweep_fine_check.log
"""
import re
from itertools import combinations, groupby

import numpy as np

from numerics import ROOT
from numerics.conformal.reeval import PROJS, metrics
from numerics.tracks import sample_track, satellite_from_elements

INCS = [t / 10 for t in sorted({*range(0, 890, 5), *range(890, 901), 826})]
TABLE, NODES, DT = (0, 2, 5, 15, 30, 45, 55, 65, 75, 82.6, 87, 90), range(0, 360, 60), 10.0
NAMES = list(PROJS)
TILING = ["Peirce", "Lee edge-up", "Lee vertex-up"]


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return bool(ok)


def runs(labels):
    """'label, first to last' for each run of equal labels over INCS"""
    out = []
    for lab, g in groupby(range(len(INCS)), key=lambda i: labels[i]):
        g = list(g)
        out.append(f"{lab} {INCS[g[0]]:.1f} to {INCS[g[-1]]:.1f}")
    return "; ".join(out)


def main():
    v = np.array([[[metrics(n, t.lat_deg, t.lon_deg, DT)[:2] for n in NAMES]
                   for t in (sample_track(satellite_from_elements("s", 500, inc, node), 24 * 3600, DT) for node in NODES)] for inc in INCS])
    mean, spread, x = v.mean(1), v.std(1), np.array(INCS)                   # inclination, map, measure
    sig = {n: mean[:, j, 0] for j, n in enumerate(NAMES)}
    at = {inc: INCS.index(inc) for inc in TABLE}
    print(f"{len(INCS)} inclinations: every 0.5 deg from 0 to 89 deg, every 0.1 deg from 89 to 90 deg, and 82.6 deg; circular orbits at 500 km, 24 h, step 10 s, mean over six nodes")

    print("\n1. the twelve inclinations against reeval_sweep.md, sigma_ls / CV_eps of the seven maps")
    lines, ok = (ROOT / "conformal/reeval_sweep.md").read_text(encoding="utf-8").split("\n"), True
    ok &= report(lines[0] == "| i [°] | " + " | ".join(NAMES) + " |", "the seven maps, in this order: " + ", ".join(NAMES))
    for inc in TABLE:
        row = " | ".join(f"{a:.3f} / {b:.3f}" for a, b in mean[at[inc]])
        ok &= report(f"| {inc} | {row} |" in lines, f"{inc} deg: {row}")

    print("\n2. sigma_ls over the set: largest value, at | smallest value, at")
    for n in NAMES:
        s = sig[n]
        print(f"   {n:15s} {s.max():.6f}  {INCS[s.argmax()]:4.1f} | {s.min():.6f}  {INCS[s.argmin()]:4.1f}")

    print("\n3. sigma_ls minus the straight segments between the twelve inclinations: the largest in absolute value, at, sigma_ls there, the segment there | the same from 30 to 45 deg | from 87 to 90 deg")
    for n in NAMES:
        line = np.interp(x, TABLE, [sig[n][at[i]] for i in TABLE])
        d, cells = sig[n] - line, []
        for lo, hi in ((0, 90), (30, 45), (87, 90)):
            k = max((i for i in range(len(INCS)) if lo <= INCS[i] <= hi), key=lambda i: abs(d[i]))
            cells.append(f"{d[k]:+.6f}  {INCS[k]:4.1f}  {sig[n][k]:.6f} {line[k]:.6f}")
        print(f"   {n:15s} " + " | ".join(cells))

    print("\n4. Lee edge-up from 30 to 45 deg")
    s = sig["Lee edge-up"]
    inside = [i for i in range(len(INCS)) if 30 <= INCS[i] <= 45]
    k = max(inside, key=lambda i: s[i])
    near = [INCS[i] for i in inside if s[i] >= s[k] - 0.001]
    ok &= report(k == s.argmax(), f"the largest value over the whole set is here: {s[k]:.6f} at {INCS[k]:.1f} deg")
    print(f"   within 0.001 of it: {near[0]:.1f} to {near[-1]:.1f} deg, {len(near)} inclinations, consecutive in the set: {'yes' if len(near) == INCS.index(near[-1]) - INCS.index(near[0]) + 1 else 'no'}")
    o4 = (ROOT / "conformal/opt4_check.log").read_text(encoding="utf-8").split("\n2. ")[1].split("\n3. ")[0]
    occ = re.search(r"^ +38 +[\d.]+ +([\d.]+) ", o4, re.M)[1]
    i38 = INCS.index(38)
    ok &= report(abs(s[i38] - float(occ)) < 0.002, f"38 deg: {s[i38]:.6f} on the tracks, {occ} under the occupancy measure in opt4_check.log; bound 0.002")

    print("\n5. Kavrayskiy VII, sigma_ls / CV_eps")
    j = NAMES.index("Kavrayskiy VII")
    for i, inc in enumerate(INCS):
        if inc >= 87:
            print(f"   {inc:4.1f}  {mean[i, j, 0]:.6f} / {mean[i, j, 1]:.6f}")

    print("\n6. sigma_ls from 15 deg up, smallest and largest | from 82.6 deg up | largest spread over the six nodes, sigma_ls, at | CV_eps, at")
    for j, n in enumerate(NAMES):
        a, b = (sig[n][x >= lo] for lo in (15, 82.6))
        k = spread[:, j].argmax(0)
        print(f"   {n:15s} {a.min():.6f} {a.max():.6f} | {b.min():.6f} {b.max():.6f} | {spread[k[0], j, 0]:.6f} {INCS[k[0]]:4.1f} | {spread[k[1], j, 1]:.6f} {INCS[k[1]]:4.1f}")

    print("\n7. order of the maps")
    for m, name in enumerate(("sigma_ls", "CV_eps")):
        print(f"   {name}, lowest of the seven: " + runs([NAMES[k] for k in mean[:, :, m].argmin(1)]))
        sub = [NAMES.index(n) for n in TILING]
        print(f"   {name}, lowest of the three that tile the plane: " + runs([TILING[k] for k in mean[:, sub, m].argmin(1)]))
        print(f"   {name}, highest of the three that tile the plane: " + runs([TILING[k] for k in mean[:, sub, m].argmax(1)]))
        for a, b in combinations(range(len(NAMES)), 2):
            print(f"      {name}, {NAMES[a]} and {NAMES[b]}, the lower: " + runs([NAMES[a] if p < q else NAMES[b] for p, q in mean[:, [a, b], m]]))

    for m, name in enumerate(("sigma_ls", "CV_eps")):
        print(f"\n8{'ab'[m]}. {name}\n   i [deg] | " + " | ".join(NAMES))
        for i, inc in enumerate(INCS):
            print(f"   {inc:7.1f} | " + " | ".join(f"{a:.6f}" for a in mean[i, :, m]))
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
