"""Floating point: the middle of the distribution behind the ranges of oblique_lee_start_scan_check.log, and Peirce's map at
other rotations about the Earth's axis over the same starts (report.md, sections 7.2, 9.2 and 9.3).

The windows, the maps and the function that gives the fleet mean and maximum of sigma_ls are those of
oblique_lee_start_scan_check.py: 25 starts common to the fleet, every 3 h from its newest epoch to 72 h after it, and the
oblique Lee map with its meridian pair at seven longitudes from 40 W to 30 W.  Peirce's map has its cone points turned by
c = 0, 15, 30, 45, 60 and 75 deg about the axis, as in guyou_adams_fleet_check.py, part 5; c = 0 is the rotation of the scan.

1. The reduction against Peirce's map at c = 0, in percent: smallest value, median, largest value, for the meridian pair at
   35 W over the 25 starts and for the seven longitudes over all 175 cases.  The rows at 35 W are compared with the log of
   the scan.
2. Peirce's map at the six rotations: smallest and largest fleet mean and maximum over the 25 starts, for each rotation and
   for all.
3. The oblique Lee map against the lowest of the six rotations of Peirce's map, start by start.
Reductions are computed from unrounded values.  Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/oblique_lee_start_median_check.py > numerics/conformal/checks/oblique_lee_start_median_check.log
"""
import re

import numpy as np

from numerics import ROOT
from numerics.conformal.checks.oblique_lee_start_scan_check import FLEET, HOURS, J35, LONS, fleet, report
from numerics.conformal.cone4 import scale, unit
from numerics.conformal.oblique_lee import ObliqueLee
from numerics.conformal.reeval import omm_sats

TURNS = (0, 15, 30, 45, 60, 75)


def main():
    sats = omm_sats(FLEET)
    points = [unit([0, 0, 0, 0], [c, c + 90, c + 180, c + 270]) for c in TURNS]
    maps = [lambda M, A=A: scale(M, A) for A in points] + [ObliqueLee(-float(w)).scale_vec for w in LONS]
    t0 = max(s.epoch.tt for s in sats)
    v = np.array([fleet(sats, maps, t0 + h / 24) for h in HOURS])          # start, map, mean and maximum
    peirce, lee = v[:, :len(TURNS)], v[:, len(TURNS):]
    red = 100 * (1 - lee / peirce[:, :1])
    ok = True

    print("1. reduction against Peirce's map at c = 0, percent: smallest, median, largest")
    for label, q in (("35 W, 25 starts", red[:, J35]), ("seven longitudes, 175 cases", red.reshape(-1, 2))):
        for c, what in ((0, "mean"), (1, "maximum")):
            x = np.sort(q[:, c])
            print(f"   {label:28s} fleet {what:8s}{x[0]:.4f}  {np.median(x):.4f}  {x[-1]:.4f}   ({len(x)} values, the median is the middle one)")
            ok &= len(x) % 2 == 1
    log = (ROOT / "conformal/checks/oblique_lee_start_scan_check.log").read_text(encoding="utf-8")
    rows = re.findall(r"^ +(\d+) +([\d.]+) +([\d.]+) +([\d.]+) +([\d.]+) +([\d.]+) +([\d.]+)$", log.split("\n2. ")[1].split("\n3. ")[0], re.M)
    own = [(str(h), *(f"{x:.4f}" for x in (*p[0], *l[J35])), *(f"{x:.2f}" for x in r[J35])) for h, p, l, r in zip(HOURS, peirce, lee, red)]
    ok &= report(rows == own, f"the {len(rows)} rows of oblique_lee_start_scan_check.log at 35 W")

    print("\n2. Peirce's map turned by c about the axis, over the 25 starts: fleet mean of sigma_ls, smallest and largest | fleet maximum, smallest and largest")
    for j, c in enumerate(TURNS):
        print(f"   c = {c:2d}: {peirce[:, j, 0].min():.4f} {peirce[:, j, 0].max():.4f} | {peirce[:, j, 1].min():.4f} {peirce[:, j, 1].max():.4f}")
    print(f"   all   : {peirce[..., 0].min():.4f} {peirce[..., 0].max():.4f} | {peirce[..., 1].min():.4f} {peirce[..., 1].max():.4f}")

    print("\n3. reduction against the lowest of the six rotations at the same start, percent: smallest over the starts and the seven longitudes")
    least = 100 * (1 - lee / peirce.min(1)[:, None])
    print(f"   fleet mean {least[..., 0].min():.4f}, fleet maximum {least[..., 1].min():.4f}")
    ok &= report(least.min() > 0, "at every start the oblique Lee map at each of the seven longitudes is below Peirce's map at each of the six rotations, in the mean and in the maximum")
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
