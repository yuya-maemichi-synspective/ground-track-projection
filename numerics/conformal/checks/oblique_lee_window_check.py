"""Floating point: the fleet metrics on the oblique Lee map with the meridian pair at 35 W and at 32 W, and on Peirce's
map, for two starts of the 24 h window (report.md, section 7.2).

The scale factors are the closed forms: cone4.scale for Peirce, ObliqueLee.scale_vec for the oblique Lee map.
sigma_ls and CV_eps (eps = 1 deg) are those of reeval.py: from the scale at the midpoint of each 10 s step times its
ground arc.

1. Window from each satellite's own epoch, the protocol of the tables of report.md, sections 7.1 and 7.2.
2. Window from the newest epoch of the fleet, common to all satellites.
3. The reduction against Peirce of the fleet mean and maximum of sigma_ls at 35 W, for both starts.
Each comparison with a table of report.md prints PASS or FAIL.
"""
from numerics import ROOT
import numpy as np
from skyfield.api import wgs84
from numerics.conformal.cone4 import PEIRCE, scale
from numerics.conformal.oblique_lee import ObliqueLee
from numerics.conformal.reeval import EPS_DEG, midpoints, omm_sats
from numerics.tracks import TS

FLEET = str(ROOT / "conformal/fleet_2026-12-07.json")
sats = omm_sats(FLEET)


def track(sat, t0):
    t = TS.tt_jd(t0 + np.arange(0.0, 24 * 3600, 10.0) / 86400.0)
    sp = wgs84.subpoint(sat.at(t))
    return sp.latitude.degrees, sp.longitude.degrees


def stats(kfun, sing, lat, lon):
    P, M, arc = midpoints(lat, lon)
    s = kfun(M) * arc
    d = np.rad2deg(np.arccos(np.clip((M @ sing.T).max(1), -1, 1)))
    sk = s[d > EPS_DEG]
    return np.std(np.log(s)), sk.std() / sk.mean()


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text)
    return ok


maps = {"Peirce": (lambda M: scale(M, PEIRCE), PEIRCE)}
for lon0 in (-35.0, -32.0):
    m = ObliqueLee(lon0)
    maps[f"oblique Lee, {-lon0:.0f} W"] = (m.scale_vec, m.V)
newest = max(s.epoch.tt for s in sats)
oldest = min(s.epoch.tt for s in sats)
print(f"{len(sats)} satellites, 24 h, step 10 s; the epochs span {newest - oldest:.2f} days")
rows = {}
for j, (label, start) in enumerate((("each satellite's own epoch", None), ("the newest epoch of the fleet", newest)), 1):
    print(f"\n{j}. window from {label}: fleet mean and maximum of sigma_ls, then of CV_eps")
    for name, (kfun, sing) in maps.items():
        r = np.array([stats(kfun, sing, *track(s, s.epoch.tt if start is None else start)) for s in sats])
        rows[j, name] = v = (r[:, 0].mean(), r[:, 0].max(), r[:, 1].mean(), r[:, 1].max())
        print(f"   {name:18s} {v[0]:.4f} {v[1]:.4f}   {v[2]:.4f} {v[3]:.4f}")
ok = report(np.round(rows[1, "Peirce"], 3).tolist() == [0.211, 0.234, 0.279, 0.314], "own epochs, Peirce: the row of report.md, section 7.2, 0.211 0.234 0.279 0.314")
ok &= report(np.round(rows[1, "oblique Lee, 32 W"], 3).tolist() == [0.176, 0.197, 0.235, 0.272], "own epochs, oblique Lee at 32 W: the row of M regular in report.md, section 7.2, 0.176 0.197 0.235 0.272")
ok &= report(np.round(rows[1, "oblique Lee, 35 W"][:2], 3).tolist() == [0.175, 0.196], "own epochs, oblique Lee at 35 W: sigma_ls 0.175 0.196 as in report.md, section 7.2")
print("\n3. reduction of sigma_ls against Peirce, oblique Lee at 35 W: mean, maximum")
for j, label in ((1, "own epochs"), (2, "common start")):
    a, b = rows[j, "Peirce"], rows[j, "oblique Lee, 35 W"]
    print(f"   {label:13s} {100 * (1 - b[0] / a[0]):.1f} %  {100 * (1 - b[1] / a[1]):.1f} %")
print("\nPASS" if ok else "\nFAIL")
raise SystemExit(0 if ok else 1)
