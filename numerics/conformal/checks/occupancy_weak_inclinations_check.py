"""Floating point: the dispersion of ln k under the occupancy measure of one circular orbit, for Peirce's square, M* and
M regular at inclinations between 50 and 70 deg, where the table by inclination of report.md, section 7.2, has the columns
55 and 65 deg alone.

M(alpha, beta) has the cone points (+alpha, 0), (-alpha, 0), (0, 180 - beta), (0, 180 + beta) in (latitude, longitude);
M* = M(58.6, 56.6), M regular = M(arctan sqrt 2, arctan sqrt 2), the regular tetrahedron.  The values are those of the
kernel of report.md, section 5.1, by occupancy_kernel.sigma.

1. The values recorded at 55 and 65 deg in occupancy_kernel_check.log, part 7, reproduced to the digits given there.
2. The table from 50 to 70 deg in steps of 1 deg, with the excess of M* and M regular over Peirce in percent.
3. At 60 deg, the same three values by the 720 x 2880 quadrature of the table of report.md.
4. The inclinations between 50 and 70 deg at which M* and M regular have the value of Peirce: brackets from a scan in
   steps of 0.25 deg, closed by Brent's method; and the interval in which both are above Peirce.
5. The effective inclinations min(i, 180 deg - i) of the fleet fleet_2026-12-07.json against that interval.
Each comparison prints PASS or FAIL.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_weak_inclinations_check.py.

    uv run --locked python conformal/checks/occupancy_weak_inclinations_check.py > conformal/checks/occupancy_weak_inclinations_check.log
"""
import json

import numpy as np
from scipy.optimize import brentq

from numerics import ROOT
from numerics.conformal.checks.occupancy_kernel import sigma, unit
from numerics.conformal.opt4 import lnk, occupancy_points, wstd

TET = float(np.rad2deg(np.arctan(np.sqrt(2))))                  # 54.7356 deg


def family(alpha, beta):
    return np.array([unit(alpha, 0), unit(-alpha, 0), unit(0, 180 - beta), unit(0, 180 + beta)])


CFG = {"Peirce": np.array([unit(0, 0), unit(0, 90), unit(0, 180), unit(0, 270)]),
       "M*": family(58.6, 56.6), "M regular": family(TET, TET)}
COLUMN = {"Peirce": 0, "M*": 3, "M regular": 4}                 # order of the configurations in occupancy_kernel_check.log


def value(name, inc):
    return sigma(CFG[name], [0.5] * 4, inc_deg=inc)


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return ok


def main():
    ok = True
    print("1. against occupancy_kernel_check.log, part 7: Peirce, M*, M regular")
    lines = (ROOT / "conformal/checks/occupancy_kernel_check.log").read_text().splitlines()
    for inc in (55.0, 65.0):
        row, = [line for line in lines if line.strip().startswith(f"i =  {inc}: 0.") and "(" in line]
        recorded = [row.split(":")[1].split()[2 * COLUMN[n]] for n in CFG]
        here = [f"{value(n, inc):.4f}" for n in CFG]
        ok &= report(here == recorded, f"i = {inc}: {' '.join(here)}, recorded {' '.join(recorded)}")

    print("\n2. dispersion of ln k by inclination; in brackets the excess over Peirce")
    print("   i [deg]   Peirce    M*                 M regular")
    for inc in range(50, 71):
        p, a, b = (value(n, float(inc)) for n in CFG)
        print(f"   {inc:7d}   {p:.4f}    {a:.4f} ({100 * (a / p - 1):+5.1f} %)   {b:.4f} ({100 * (b / p - 1):+5.1f} %)"
              + ("   both above Peirce" if min(a, b) > p else ""), flush=True)

    print("\n3. at 60 deg: kernel, quadrature 720 x 2880")
    points = occupancy_points(60.0, 720, 2880)
    for n, A in CFG.items():
        k, q = value(n, 60.0), wstd(lnk(points, A))
        ok &= report(abs(k - q) < 5e-4, f"{n:10s} {k:.4f} {q:.4f}")

    print("\n4. inclinations at which the value is that of Peirce, 50 to 70 deg")
    grid = np.arange(50.0, 70.01, 0.25)
    peirce = np.array([value("Peirce", i) for i in grid])
    above = {}
    for n in ("M*", "M regular"):
        d = np.array([value(n, i) for i in grid]) - peirce
        roots = [brentq(lambda i, n=n: value(n, i) - value("Peirce", i), grid[j], grid[j + 1], xtol=1e-8)
                 for j in range(len(grid) - 1) if d[j] * d[j + 1] < 0]
        ok &= report(len(roots) == 2 and d[0] < 0 and d[-1] < 0, f"{n:10s} above Peirce between " + " and ".join(f"{r:.2f}" for r in roots) + " deg, below it on the rest of the scan")
        above[n] = roots
    low, high = max(r[0] for r in above.values()), min(r[1] for r in above.values())
    ok &= report(low < high, f"both above Peirce between {low:.2f} and {high:.2f} deg")

    print("\n5. effective inclinations of the fleet, deg")
    with open(ROOT / "conformal/fleet_2026-12-07.json") as file:
        inc = np.array([float(s["INCLINATION"]) for s in json.load(file)])
    iota = np.sort(np.minimum(inc, 180 - inc))
    print("   " + " ".join(f"{x:.2f}" for x in iota))
    first, last = min(r[0] for r in above.values()), max(r[1] for r in above.values())
    ok &= report(not ((iota > first) & (iota < last)).any(),
                 f"none of the {len(iota)} lies between {first:.2f} and {last:.2f} deg, where M* or M regular is above Peirce")

    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
