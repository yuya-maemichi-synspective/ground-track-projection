"""Floating point: the dispersion of ln k under the occupancy measure of one circular orbit, for Peirce's square, M* and
M regular over all effective inclinations from 0 to 90 deg (report.md, section 7.2, Where the configuration is weak), and
F_mean along the two-ring family for the fleet (section 7.2, Peirce is not a local minimum for this fleet).

M* = M(58.6, 56.6) and M regular = M(arctan sqrt 2, arctan sqrt 2), as in occupancy_weak_inclinations_check.py, whose
configurations and evaluation are used: the kernel of report.md, section 5.1, by occupancy_kernel.sigma.

1. The values recorded in occupancy_kernel_check.log, part 7, at twelve inclinations from 0 to 90 deg.
2. The table from 0 to 90 deg in steps of 1 deg, with the excess of M* and M regular over Peirce in percent.
3. The inclinations at which M* and M regular have the value of Peirce: brackets from a scan in steps of 0.25 deg, closed
   by Brent's method; the crossings between 50 and 70 deg against occupancy_weak_inclinations_check.log; the ranges in
   which each is below and above Peirce on the scan, and those in which both are.
4. The fleet fleet_2026-12-07.json: the three values at the effective inclination min(i, 180 deg - i) of each orbit.
5. The two-ring family of configuration-theory.md, section 3, cone points at latitudes +phi, -phi, +phi, -phi on
   meridians 90 deg apart: F_mean and F_max of the fleet for phi from 0 to 75 deg in steps of 1 deg, at Lee edge-up,
   arctan(1 / sqrt 2) = 35.2644 deg, and at 59.73 deg; the minimum of F_mean next to the square and its maximum along
   the family; the values against occupancy_square_check.log, part 6, occupancy_kernel_check.log, part 7, whose Lee
   edge-up has its points at 35.264 deg, and occupancy_fleet_family_check.log.
Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/occupancy_inclination_range_check.py > numerics/conformal/checks/occupancy_inclination_range_check.log
"""
import json
import re

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from numerics import ROOT
from numerics.conformal.checks.occupancy_kernel import sigma, unit
from numerics.conformal.checks.occupancy_weak_inclinations_check import CFG, COLUMN, report, value

NAMES = ("M*", "M regular")
EDGE = float(np.rad2deg(np.arctan(1 / np.sqrt(2))))             # 35.2644 deg


def ranges(grid, sign, roots):
    """The maximal ranges of the scan on which sign is constant, ends at the crossings: [(first, last, sign)]."""
    ends = [grid[0], *roots, grid[-1]]
    return [(a, b, sign[np.searchsorted(grid, 0.5 * (a + b))]) for a, b in zip(ends[:-1], ends[1:])]


def show(parts):
    return ", ".join(f"{a:.2f} to {b:.2f}" for a, b in parts)


def main():
    ok = True
    print("1. against occupancy_kernel_check.log, part 7: Peirce, M*, M regular")
    text = (ROOT / "conformal/checks/occupancy_kernel_check.log").read_text().split("\n7. ")[1].split("fleet of 12")[0]
    rows = re.findall(r"^\s+i =\s+([\d.]+): (.*\(.*)$", text, re.M)
    for inc, line in rows:
        recorded = [line.split()[2 * COLUMN[n]] for n in CFG]
        here = [f"{value(n, float(inc)):.4f}" for n in CFG]
        ok &= report(here == recorded, f"i = {inc:>4s}: {' '.join(here)}, recorded {' '.join(recorded)}")
    ok &= report(len(rows) == 12, f"{len(rows)} inclinations")

    print("\n2. dispersion of ln k by inclination; in brackets the excess over Peirce")
    print("   i [deg]   Peirce    M*                 M regular")
    for inc in range(0, 91):
        p, a, b = (value(n, float(inc)) for n in CFG)
        note = "   both above Peirce" if min(a, b) > p else "   M* above Peirce" if a > p else "   M regular above Peirce" if b > p else ""
        print(f"   {inc:7d}   {p:.4f}    {a:.4f} ({100 * (a / p - 1):+5.1f} %)   {b:.4f} ({100 * (b / p - 1):+5.1f} %)" + note, flush=True)

    print("\n3. inclinations at which the value is that of Peirce, scan from 0 to 90 deg in steps of 0.25 deg")
    grid = np.arange(0.0, 90.01, 0.25)
    val = {n: np.array([value(n, i) for i in grid]) for n in CFG}
    cross, part = {}, {}
    for n in NAMES:
        d = val[n] - val["Peirce"]
        cross[n] = [brentq(lambda i, n=n: value(n, i) - value("Peirce", i), grid[j], grid[j + 1], xtol=1e-8)
                    for j in range(len(grid) - 1) if d[j] * d[j + 1] < 0]
        part[n] = ranges(grid, np.sign(d), cross[n])
        print(f"   {n:10s} below Peirce: {show([p[:2] for p in part[n] if p[2] < 0])} deg")
        print(f"   {n:10s} above Peirce: {show([p[:2] for p in part[n] if p[2] > 0])} deg")
        ok &= report((d != 0).all() and all((np.sign(d[(grid > a) & (grid < b)]) == s).all() for a, b, s in part[n]),
                     f"{n:10s} one sign on each range of the scan")
    log = (ROOT / "conformal/checks/occupancy_weak_inclinations_check.log").read_text()
    for n in NAMES:
        old = list(re.search(re.escape(f"PASS  {n:10s} above Peirce between ") + r"([\d.]+) and ([\d.]+) deg", log).groups())
        here = [f"{x:.2f}" for x in cross[n] if 50 < x < 70]
        ok &= report(here == old, f"{n:10s} crossings between 50 and 70 deg {' '.join(here)}, in occupancy_weak_inclinations_check.log {' '.join(old)}")
    for word, s in (("below", -1), ("above", 1)):
        both = [(max(a[0], b[0]), min(a[1], b[1])) for a in part["M*"] for b in part["M regular"] if a[2] == b[2] == s and max(a[0], b[0]) < min(a[1], b[1])]
        print(f"   both {word} Peirce: {show(both)} deg")
    for n in ("M*", "M regular"):
        d = 100 * (val[n] / val["Peirce"] - 1)
        for a, b, s in part[n]:
            if s > 0:
                i = np.where((grid > a) & (grid < b))[0]; k = i[np.argmax(d[i])]
                print(f"   {n:10s} largest excess over Peirce between {a:.2f} and {b:.2f} deg: {d[k]:.1f} % at {grid[k]:.2f} deg")

    print("\n4. the fleet: effective inclination, Peirce, M*, M regular")
    with open(ROOT / "conformal/fleet_2026-12-07.json") as file:
        inc = np.array([float(s["INCLINATION"]) for s in json.load(file)])
    iota = np.sort(np.minimum(inc, 180 - inc))
    v = np.array([[value(n, i) for n in CFG] for i in iota])
    for i, r in zip(iota, v):
        print(f"   {i:6.2f}   {r[0]:.4f}   {r[1]:.4f} ({100 * (r[1] / r[0] - 1):+5.1f} %)   {r[2]:.4f} ({100 * (r[2] / r[0] - 1):+5.1f} %)")
    ok &= report((v[:, 1] < v[:, 0]).all() and (v[:, 2] < v[:, 0]).all(), f"M* and M regular are below Peirce at each of the {len(iota)} orbits")

    print("\n5. two-ring family for the fleet: latitude of the rings, F_mean, F_max")

    def fleet(phi):
        A = np.array([unit(phi, 0), unit(-phi, 90), unit(phi, 180), unit(-phi, 270)])
        s = [sigma(A, [0.5] * 4, inc_deg=i) for i in iota]
        return np.mean(s), np.max(s)

    lats = sorted([float(p) for p in range(0, 76)] + [EDGE, 59.73])
    table = {p: fleet(p) for p in lats}
    for p in lats:
        print(f"   {p:6.2f}   {table[p][0]:.5f}   {table[p][1]:.5f}")
    log = (ROOT / "conformal/checks/occupancy_square_check.log").read_text()
    old = [(float(a), b, c) for a, b, c in re.findall(r"rings at \+-\s*([\d.]+) deg: mean ([\d.]+), max ([\d.]+)", log)]
    far = [a for a, b, c in old if (f"{table[EDGE if a == 35.2644 else a][0]:.6f}", f"{table[EDGE if a == 35.2644 else a][1]:.6f}") != (b, c)]
    ok &= report(len(old) == 11 and not far, f"the {len(old)} rows of occupancy_square_check.log, part 6, to six decimals, among them "
                 f"{table[0.0][0]:.6f} at the square, {table[10.0][0]:.6f} at 10 deg and {table[EDGE][0]:.6f} at Lee edge-up")
    log = (ROOT / "conformal/checks/occupancy_kernel_check.log").read_text().split("fleet of 12")[1]
    for name, phi in (("Peirce", 0.0), ("Lee edge-up", 35.264)):
        a, = re.findall(rf"^\s+{name}\s+mean ([\d.]+) ", log, re.M)
        ok &= report(f"{fleet(phi)[0]:.5f}" == a, f"F_mean at {phi:g} deg: {fleet(phi)[0]:.5f}, in occupancy_kernel_check.log, {name}, {a}")
    log = (ROOT / "conformal/checks/occupancy_fleet_family_check.log").read_text().split("fleet_2026-12-07.json")[1].split("minimizing F_max")[0]
    a, = re.findall(r"two-ring family\s+F_mean ([\d.]+)\s+F_max [\d.]+\s+latitude 59\.73", log)
    ok &= report(f"{table[59.73][0]:.5f}" == a, f"F_mean at 59.73 deg: {table[59.73][0]:.5f}, in occupancy_fleet_family_check.log {a}")
    low = minimize_scalar(lambda p: fleet(p)[0], bounds=(5, 12), method="bounded", options={"xatol": 1e-4})
    top = minimize_scalar(lambda p: -fleet(p)[0], bounds=(35, 40), method="bounded", options={"xatol": 1e-4})
    print(f"   smallest F_mean between 5 and 12 deg: {low.fun:.5f} at {low.x:.2f} deg")
    print(f"   largest F_mean between 35 and 40 deg: {-top.fun:.5f} at {top.x:.2f} deg")
    step = [(a, b, table[b][0] - table[a][0]) for a, b in zip(lats[:-1], lats[1:])]
    turns = [b for (a, b, x), (_, _, y) in zip(step[:-1], step[1:]) if x * y < 0]
    print("   F_mean along the table changes direction at " + ", ".join(f"{p:.2f}" for p in turns) + " deg")

    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
