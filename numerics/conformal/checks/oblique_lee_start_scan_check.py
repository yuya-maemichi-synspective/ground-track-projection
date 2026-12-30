"""Floating point: the reduction of the fleet mean and maximum of sigma_ls on the oblique Lee map against Peirce's map as
the start of the 24 h window moves (report.md, sections 7.2 and 9.2).

The protocol is that of oblique_lee_window_check.py: fleet_2026-12-07.json, SGP4, 24 h in steps of 10 s, the scale by the
closed forms (cone4.scale for Peirce, ObliqueLee.scale_vec for the oblique Lee map) at the midpoint of each step times its
ground arc.  The starts are common to the fleet: its newest epoch plus 0 h, 3 h, ..., 72 h.  The longitudes of the meridian
pair are the seven of oblique_lee_variations.py from 40 W to 30 W.

1. Window from each satellite's own epoch, against oblique_lee_window_check.log and oblique_lee_variations.log.
2. The meridian pair at 35 W: for each start, Peirce mean and maximum, oblique Lee mean and maximum, the reductions.
3. The seven longitudes: for each start, the smallest and the largest reduction of the mean and of the maximum.
4. The extremes over the scan, with the start and the longitude at which each occurs.
5. The comparisons, each PASS or FAIL.
Reductions are computed from unrounded values.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/oblique_lee_start_scan_check.py > numerics/conformal/checks/oblique_lee_start_scan_check.log
"""
import re

import numpy as np
from skyfield.api import wgs84

from numerics import ROOT
from numerics.conformal.cone4 import PEIRCE, scale
from numerics.conformal.oblique_lee import ObliqueLee
from numerics.conformal.reeval import midpoints, omm_sats
from numerics.tracks import TS

FLEET = str(ROOT / "conformal/fleet_2026-12-07.json")
LONS = [40, 38, 36, 35, 34, 32, 30]                             # degrees west
HOURS = range(0, 73, 3)
J35 = LONS.index(35)


def fleet(sats, maps, start):
    """Rows (mean, maximum) of sigma_ls over the fleet, one for each map; start None is each satellite's own epoch."""
    sig = []
    for sat in sats:
        t0 = sat.epoch.tt if start is None else start
        sp = wgs84.subpoint(sat.at(TS.tt_jd(t0 + np.arange(0.0, 24 * 3600, 10.0) / 86400.0)))
        _, mid, arc = midpoints(sp.latitude.degrees, sp.longitude.degrees)
        sig.append([np.std(np.log(k(mid) * arc)) for k in maps])
    sig = np.array(sig)
    return np.stack([sig.mean(0), sig.max(0)], 1)


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return ok


def main():
    sats = omm_sats(FLEET)
    maps = [lambda M: scale(M, PEIRCE)] + [ObliqueLee(-float(w)).scale_vec for w in LONS]
    ok = True
    window = (ROOT / "conformal/checks/oblique_lee_window_check.log").read_text()
    recorded = {j: {m[0].strip(): m[1:] for m in re.findall(r"^   (Peirce|oblique Lee, \d\d W)\s+([\d.]+) ([\d.]+) ", part, re.M)}
                for j, part in enumerate(re.split(r"^\d\. ", window, flags=re.M)[1:3], 1)}
    listed = (ROOT / "conformal/oblique_lee_variations.log").read_text().split("2. lon0 |")[1].split("3. Tokyo")[0]
    listed = {float(l.split("|")[0]): [float(x) for x in l.split("|")[2].split()[:2]] for l in listed.splitlines()[1:] if l.strip()}

    def same(v, j):
        return all((f"{v[i][0]:.4f}", f"{v[i][1]:.4f}") == recorded[j][n]
                   for i, n in ((0, "Peirce"), (1 + J35, "oblique Lee, 35 W"), (1 + LONS.index(32), "oblique Lee, 32 W")))

    print(f"{len(sats)} satellites, 24 h, step 10 s; meridian pair at " + ", ".join(f"{w} W" for w in LONS))
    own = fleet(sats, maps, None)
    red = lambda v: 100 * (1 - v[1:] / v[0])
    print("\n1. window from each satellite's own epoch: sigma_ls mean, maximum; reduction against Peirce in percent, mean, maximum")
    print(f"   Peirce             {own[0][0]:.4f} {own[0][1]:.4f}")
    for w, v, q in zip(LONS, own[1:], red(own)):
        print(f"   oblique Lee, {w} W  {v[0]:.4f} {v[1]:.4f}   {q[0]:5.2f} {q[1]:5.2f}")
    ok &= report(same(own, 1), "the values of oblique_lee_window_check.log for this window, Peirce, 35 W and 32 W")
    far = max(abs(own[1 + i] - np.array(listed[-float(w)])).max() for i, w in enumerate(LONS))
    ok &= report(far < 5e-4, f"the seven rows of oblique_lee_variations.log, which are from the step lengths in the plane, within 0.0005: largest difference {far:.5f}")

    t0 = max(s.epoch.tt for s in sats)
    values = np.array([fleet(sats, maps, t0 + h / 24) for h in HOURS])   # (start, map, mean and maximum)
    r = np.array([red(v) for v in values])                              # (start, longitude, mean and maximum)
    print("\n2. window from the newest epoch of the fleet plus h hours, meridian pair at 35 W")
    print("     h    Peirce mean  max      oblique Lee mean  max      reduction in percent, mean  max")
    for h, v, q in zip(HOURS, values, r):
        print(f"   {h:3d}    {v[0][0]:.4f}  {v[0][1]:.4f}           {v[1 + J35][0]:.4f}  {v[1 + J35][1]:.4f}           {q[J35][0]:5.2f}  {q[J35][1]:5.2f}")
    print("\n3. the same windows, seven longitudes: smallest and largest reduction in percent, of the mean, of the maximum")
    for h, q in zip(HOURS, r):
        print(f"   {h:3d}    {q[:, 0].min():5.2f} {q[:, 0].max():5.2f}    {q[:, 1].min():5.2f} {q[:, 1].max():5.2f}")

    print(f"\n4. extremes over the {len(values)} starts")
    for label, sel in (("35 W", [J35]), ("seven longitudes", list(range(len(LONS))))):
        for c, what in ((0, "mean"), (1, "maximum")):
            q = r[:, sel, c]
            ends = [np.unravel_index(f(q), q.shape) for f in (np.argmin, np.argmax)]
            print(f"   {label:16s}  reduction of the {what:7s} from " + " to ".join(f"{q[e]:.2f} % (+{HOURS[e[0]]} h, {LONS[sel[e[1]]]} W)" for e in ends))
            s = values[:, [1 + i for i in sel], c]
            print(f"   {'':16s}  sigma_ls, {what:7s}, oblique Lee {s.min():.4f} to {s.max():.4f}; Peirce {values[:, 0, c].min():.4f} to {values[:, 0, c].max():.4f}")

    print("\n5. comparisons")
    ok &= report(same(values[0], 2), "+0 h: the values of oblique_lee_window_check.log for the common start, Peirce, 35 W and 32 W")
    a, = re.findall(r"common start\s+([\d.]+) %\s+([\d.]+) %", window)
    ok &= report((f"{r[0][J35][0]:.1f}", f"{r[0][J35][1]:.1f}") == a, f"+0 h: the row common start of oblique_lee_window_check.log, {a[0]} % and {a[1]} %")
    for c, what in ((0, "mean"), (1, "maximum")):
        bad = [(HOURS[i], LONS[j]) for i, j in np.argwhere(r[:, :, c] <= 0)]
        ok &= report(not bad, f"{what}: oblique Lee below Peirce at every start and every longitude" + "".join(f"; not at +{h} h, {w} W" for h, w in bad))
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
