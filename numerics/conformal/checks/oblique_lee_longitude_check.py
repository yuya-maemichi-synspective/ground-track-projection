"""Floating point: the fleet mean and maximum of sigma_ls on the oblique Lee map with its meridian pair at every 10 deg of
longitude round the full circle, and their reductions against Peirce's map (report.md, section 7.2).

The maps, the 24 h windows and the function that gives the fleet mean and maximum of sigma_ls are those of
oblique_lee_start_scan_check.py: the closed forms of the scale at the midpoint of each 10 s step times its ground arc.
Peirce's map has a cone point at longitude 0.  The longitudes of the meridian pair are 180 W to 170 E in steps of 10 deg,
and 35 W.

1. The comparisons with the records at 35 W, 40 W and 30 W: oblique_lee_window_check.log and oblique_lee_start_scan_check.log.
2. The period in longitude of the four cone points: for turns about the axis of 1 to 359 deg in steps of 1 deg, the largest
   distance of a turned cone point from the nearest cone point of the map.  A turn that brings the four points onto
   themselves would have 0.
3. Window from each satellite's own epoch: for each longitude the fleet mean and maximum of sigma_ls and the reductions.
4. The same for the window from the newest epoch of the fleet, common to all satellites.
5. For each window the smallest and the largest reduction over the 36 longitudes of the circle, with the longitude, and
   whether the oblique Lee map is below Peirce's map at every longitude.
Reductions are computed from unrounded values, in percent.  Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/oblique_lee_longitude_check.py > numerics/conformal/checks/oblique_lee_longitude_check.log
"""
import re

import numpy as np

from numerics import ROOT
from numerics.conformal.checks.oblique_lee_start_scan_check import FLEET, fleet, report
from numerics.conformal.cone4 import PEIRCE, scale
from numerics.conformal.oblique_lee import ObliqueLee
from numerics.conformal.reeval import omm_sats

CIRCLE = list(range(-180, 180, 10))                              # degrees east
LONS = sorted(CIRCLE + [-35])
name = lambda w: "0" if w == 0 else f"{abs(w)} {'W' if w < 0 else 'E'}"


def main():
    sats = omm_sats(FLEET)
    maps = [lambda M: scale(M, PEIRCE)] + [ObliqueLee(float(w)).scale_vec for w in LONS]
    windows = (("each satellite's own epoch", None), ("the newest epoch of the fleet", max(s.epoch.tt for s in sats)))
    values = [fleet(sats, maps, start) for _, start in windows]          # per window: map, mean and maximum
    reductions = [100 * (1 - v[1:] / v[0]) for v in values]
    at = lambda j, w: values[j][1 + LONS.index(w)]
    four = lambda v: tuple(f"{x:.4f}" for x in v)
    ok = True

    print(f"{len(sats)} satellites, 24 h, step 10 s; meridian pair at {len(CIRCLE)} longitudes, every 10 deg, and at 35 W")
    print("\n1. comparisons with the records")
    checks = ROOT / "conformal/checks"
    window = (checks / "oblique_lee_window_check.log").read_text(encoding="utf-8")
    parts = re.split(r"^\d\. ", window, flags=re.M)[1:3]
    percent = re.findall(r"^   (?:own epochs|common start) +([\d.]+) %  ([\d.]+) %$", window, re.M)
    for j, (label, _) in enumerate(windows):
        recorded = {m[0].strip(): m[1:] for m in re.findall(r"^   (Peirce|oblique Lee, \d\d W)\s+([\d.]+) ([\d.]+) ", parts[j], re.M)}
        ok &= report(four(values[j][0]) == recorded["Peirce"] and four(at(j, -35)) == recorded["oblique Lee, 35 W"],
                     f"window from {label}: Peirce {' '.join(recorded['Peirce'])} and oblique Lee at 35 W {' '.join(recorded['oblique Lee, 35 W'])}, as in oblique_lee_window_check.log")
        ok &= report(tuple(f"{x:.1f}" for x in reductions[j][LONS.index(-35)]) == percent[j],
                     f"window from {label}: the reductions at 35 W, {percent[j][0]} % and {percent[j][1]} %, as in oblique_lee_window_check.log")
    scan = (checks / "oblique_lee_start_scan_check.log").read_text(encoding="utf-8").split("\n2. ")[0]
    for w in (-40, -30):
        row, = re.findall(rf"^   oblique Lee, {-w} W  ([\d.]+) ([\d.]+) +([\d.]+) +([\d.]+)$", scan, re.M)
        own = (*four(at(0, w)), *(f"{x:.2f}" for x in reductions[0][LONS.index(w)]))
        ok &= report(own == row, f"window from each satellite's own epoch: the row at {-w} W of oblique_lee_start_scan_check.log, {' '.join(row)}")
    if not ok:
        print("\nFAIL")
        raise SystemExit(1)

    print("\n2. turns of the cone points about the axis")
    V, far = ObliqueLee(0.0).V, []
    for turn in range(1, 360):
        far.append(np.degrees(np.arccos(np.clip(ObliqueLee(float(turn)).V @ V.T, -1, 1))).min(1).max())
    j = int(np.argmin(far))
    print(f"   smallest over the turns: {far[j]:.4f} deg, at a turn of {j + 1} deg")
    ok &= report(min(far) > 0.5, "no turn of 1 to 359 deg brings the four points onto themselves: the period in longitude is the full circle, and every longitude is computed")

    for j, (label, _) in enumerate(windows):
        print(f"\n{3 + j}. window from {label}: sigma_ls mean, maximum; reduction against Peirce in percent, mean, maximum")
        print(f"   Peirce             {values[j][0][0]:.6f} {values[j][0][1]:.6f}")
        for w, v, q in zip(LONS, values[j][1:], reductions[j]):
            print(f"   oblique Lee, {name(w):5s} {v[0]:.6f} {v[1]:.6f}   {q[0]:8.4f} {q[1]:8.4f}")

    print(f"\n5. over the {len(CIRCLE)} longitudes of the circle")
    sel = [LONS.index(w) for w in CIRCLE]
    for j, (label, _) in enumerate(windows):
        for c, what in ((0, "mean"), (1, "maximum")):
            q = reductions[j][sel, c]
            a, b = int(np.argmin(q)), int(np.argmax(q))
            print(f"   window from {label}: reduction of the {what} from {q[a]:.4f} ({name(CIRCLE[a])}) to {q[b]:.4f} ({name(CIRCLE[b])})")
    for j, (label, _) in enumerate(windows):
        for c, what in ((0, "mean"), (1, "maximum")):
            ok &= report(reductions[j][:, c].min() > 0, f"window from {label}: the oblique Lee map is below Peirce's map in the {what} at every longitude")
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
