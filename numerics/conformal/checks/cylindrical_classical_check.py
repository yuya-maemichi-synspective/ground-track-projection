"""Floating point: the three classical cylindrical maps x = lam, y = f(phi) of report.md, section 8.1, on the 24 h
tracks of the fleet of section 7: plate carree (f' = 1), Lambert's cylindrical equal-area map with the equator as
standard parallel (f' = cos phi) and Mercator (f' = sec phi).  sigma_ls and the plain CV by group, with the track
pipeline and the functions of cylindrical_fleet_check.py, and the largest axis ratio of Tissot's indicatrix on the
band of 85 degrees, sec(85 deg) and sec^2(85 deg) for the first two.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/cylindrical_classical_check.py > numerics/conformal/checks/cylindrical_classical_check.log
"""
import json

import numpy as np
from numerics.conformal.checks.cylindrical_fleet_check import FLEET, on_map, ordinate, stats
from numerics.conformal.reeval import omm_sats

from numerics.tracks import sample_track

MAPS = (
    ("plate carree", lambda p: np.ones_like(p), lambda p: 1 / np.cos(p)),
    ("Lambert cylindrical equal-area", np.cos, lambda p: 1 / np.cos(p) ** 2),
    ("Mercator", lambda p: 1 / np.cos(p), lambda p: np.ones_like(p)),
)

if __name__ == "__main__":
    with open(FLEET) as file:
        sso = np.array([r["INCLINATION"] for r in json.load(file)]) > 90
    tracks = [sample_track(s, 24 * 3600, 10.0) for s in omm_sats(str(FLEET))]
    geo = [(np.radians(tr.lat_deg), np.radians(tr.lon_deg), tr.t_sec) for tr in tracks]
    print(f"{len(tracks)} tracks, highest latitude {max(np.abs(tr.lat_deg).max() for tr in tracks):.2f} deg")
    for name, root_g, ratio in MAPS:
        sp = [on_map(*g, ordinate(root_g)) for g in geo]
        print(f"{name}: axis ratio at 85 deg {float(ratio(np.radians(85.0))):.1f}")
        print("      sigma_ls  " + stats([np.std(np.log(s)) for s in sp], sso))
        print("      CV        " + stats([s.std() / s.mean() for s in sp], sso))
