"""sigma_ls and the excluded coefficient of variation CV_eps of the two optimized cylindrical maps of
fleet_cylindrical.py (results/fleet_cylindrical.json), on 24 h SGP4 tracks, in the layout of the table of
report.md 5.1.  The singular points of a cylindrical map are the poles; no track of this fleet comes within
1 degree of them, so CV_eps is the plain std/mean of the map speed.  Mercator is evaluated the same way as a check
against the values of that table.  Usage: fleet_cylindrical_cv.py <omm.json> <fleet_cylindrical.json>"""
import json, math, sys
import numpy as np
from numerics.cylindrical.scripts.orbit_model import load_fleet, sgp4_subpoints

def scores(fleet, nodes, g):
    fine = np.linspace(0, nodes[-1], 20001)
    yp = np.exp(0.5 * np.interp(fine, nodes, g))
    ycum = np.concatenate([[0], np.cumsum((yp[1:] + yp[:-1]) / 2 * np.diff(fine))])
    sig, cv, closest = [], [], 90.0
    for name, inc, n, rec in fleet:
        t, phi, lam = sgp4_subpoints(rec)
        closest = min(closest, 90 - math.degrees(np.abs(phi).max()))
        y = np.sign(phi) * np.interp(np.abs(phi), fine, ycum)
        s = np.hypot(np.diff(lam), np.diff(y)) / np.diff(t)
        sig.append(np.std(np.log(s))); cv.append(np.std(s) / np.mean(s))
    return np.array(sig), np.array(cv), closest

if __name__ == "__main__":
    fleet = load_fleet(sys.argv[1]); res = json.load(open(sys.argv[2]))
    sso = np.array([f[1] for f in fleet]) > 90
    nodes = np.radians(res["mean"]["nodes_deg"])
    rows = (("Mercator", np.log(1 / np.cos(nodes) ** 2)), ("cylindrical, free y, minimum of the mean", np.array(res["mean"]["lnG"])),
            ("cylindrical, free y, minimum of the maximum", np.array(res["max"]["lnG"])))
    for lab, g in rows:
        sig, cv, closest = scores(fleet, nodes, g)
        print(lab)
        for nm, v in (("sigma_ls", sig), ("CV", cv)):
            print(f"   {nm:9s} mean {v.mean():.3f}   SSO group {v[sso].mean():.3f}   38-50 group {v[~sso].mean():.3f}   max {v.max():.3f}")
    print(f"smallest distance of a track from a pole: {closest:.2f} deg")
