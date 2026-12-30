"""Floating point: the plain coefficient of variation of the apparent speed on Peirce's map against the closest
approach of a step of the track to a cone point (report.md, section 2.3).

A circular orbit at 500 km and 97.4 deg is propagated with SGP4 for 24 h at 10 s steps, as in reeval.py.  The node
and the mean anomaly at the epoch are moved until the midpoint of one step lies on a cone point of Peirce's map
(Nelder-Mead on the smallest distance, from the node 64.9425 deg).  The mean anomaly is then moved away from that
value, which moves the closest midpoint off the cone point, and for each window the program prints the smallest
distance of a midpoint to a cone point, the plain CV of the apparent speed, sigma_ls and CV_eps with eps = 1 deg.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/plain_cv_close_pass_check.py.

    uv run --locked python conformal/checks/plain_cv_close_pass_check.py > conformal/checks/plain_cv_close_pass_check.log
"""
import numpy as np
from scipy.optimize import minimize
from sgp4.api import WGS72, Satrec
from skyfield.api import EarthSatellite

from numerics.conformal.cone4 import PEIRCE, scale
from numerics.conformal.reeval import metrics, midpoints
from numerics.tracks import MU, R_EARTH, TS, sample_track

DT = 10.0


def satellite(node_deg, anomaly_deg, inc_deg=97.4, alt_km=500.0, epoch_jd=2461000.5):
    n = np.sqrt(MU / (R_EARTH + alt_km) ** 3) * 60.0
    rec = Satrec()
    rec.sgp4init(WGS72, "i", 0, epoch_jd - 2433281.5, 0.0, 0.0, 0.0, 0.0, 0.0, np.deg2rad(inc_deg), np.deg2rad(anomaly_deg), n, np.deg2rad(node_deg))
    return EarthSatellite.from_satrec(rec, TS)


def window(node_deg, anomaly_deg):
    tr = sample_track(satellite(node_deg, anomaly_deg), 24 * 3600, DT)
    _, mid, arc = midpoints(tr.lat_deg, tr.lon_deg)
    s = scale(mid, PEIRCE) * arc / DT
    closest = np.rad2deg(np.arccos(np.clip((mid[:, None, :] * PEIRCE).sum(-1).max(-1), -1, 1))).min()
    sigma_ls, cv_eps, _ = metrics("Peirce", tr.lat_deg, tr.lon_deg, DT)
    return closest, s.std() / s.mean(), sigma_ls, cv_eps


def main():
    res = minimize(lambda x: window(x[0], x[1])[0], [64.9425, 0.0], method="Nelder-Mead",
                   options={"xatol": 1e-7, "fatol": 1e-7, "initial_simplex": [[64.9425, 0.0], [64.96, 0.0], [64.9425, 0.3]]})
    node, anomaly = res.x
    print(f"midpoint on a cone point: node {node:.6f} deg, mean anomaly {anomaly:.6f} deg, smallest distance {res.fun:.1e} deg")
    print("shift of the mean anomaly [deg] | closest midpoint [deg] | plain CV | sigma_ls | CV_eps")
    rows = []
    for shift in (45.0, 5.0, 0.3, 0.1, 0.05, 0.02, 0.01, 0.006, 0.005, 0.002):
        c, cv, sig, cve = window(node, anomaly + shift)
        rows.append((c, cv, sig, cve))
        print(f"{shift:8.3f} | {c:8.5f} | {cv:6.3f} | {sig:.4f} | {cve:.3f}")
    far = [r for r in rows if r[0] > 0.3]
    near = [r for r in rows if r[0] <= 0.3]
    print(f"closest midpoint farther than 0.3 deg: plain CV {min(r[1] for r in far):.3f} to {max(r[1] for r in far):.3f}")
    print(f"all windows: sigma_ls {min(r[2] for r in rows):.4f} to {max(r[2] for r in rows):.4f}, CV_eps {min(r[3] for r in rows):.3f} to {max(r[3] for r in rows):.3f}")
    assert all(a[1] < b[1] for a, b in zip(near, near[1:])), "the plain CV grows as the closest midpoint approaches the cone point"
    assert max(r[2] for r in rows) - min(r[2] for r in rows) < 0.01


if __name__ == "__main__":
    main()
