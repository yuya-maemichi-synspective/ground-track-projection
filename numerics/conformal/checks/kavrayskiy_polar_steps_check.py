"""Floating point: the speed of a track on Kavrayskiy VII and the steps over a pole (report.md, section 6.3), for circular
orbits at 500 km propagated with SGP4 for 24 h at 10 s steps at six nodes, as in the sweep of reeval.py.

The speed of a step is taken in three ways:
    program       speed_kavrayskiy of reeval.py;
    definition    report.md, section 2.1, from the forward map x = 1.5 lam sqrt(1/3 - (phi/pi)^2), y = phi alone: the linear
                  scale along the great circle of the step at its midpoint, as the length on the map over the length on the
                  sphere of an arc about the midpoint that is short against the distance from the pole, times the arc
                  length of the step;
    differences   the Jacobian at the middle of the two latitudes and of the two longitudes, applied to the differences of
                  latitude and longitude over the step, the latter reduced to between -180 and 180 deg.  In a step over a
                  pole the longitude changes by 180 deg, and this takes the step as a motion along the line that is the
                  image of the pole.

1. The mean over the six nodes of sigma_ls and CV_eps at the thirteen inclinations of the sweep: by the program, against
   the definition step by step and against reeval_sweep.md; and by the differences.
2. The orbit at 90 deg, node by node: the steps in which the longitude changes by more than 90 deg, their number per
   orbit, the smallest change, the largest distance of their midpoints from a pole, the smallest of their speeds by the
   differences over the median speed, and sigma_ls by the program, by the differences, and by the differences without them.
Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/kavrayskiy_polar_steps_check.py > numerics/conformal/checks/kavrayskiy_polar_steps_check.log
"""
import re

import numpy as np

from numerics import ROOT
from numerics.conformal.reeval import EPS_DEG, midpoints, speed_kavrayskiy
from numerics.tracks import sample_track, satellite_from_elements

DT, DAY = 10.0, 24 * 3600
INCS, NODES = (0, 2, 5, 15, 30, 45, 55, 65, 75, 82.6, 87, 90, 97.4), range(0, 360, 60)


def report(ok, text):
    print(f"   {'PASS' if ok else 'FAIL'}  {text}")
    return ok


def speed_definition(lat, lon, dt):
    P, M, arc = midpoints(lat, lon)
    t = P[1:] - P[:-1]
    t /= np.linalg.norm(t, axis=1, keepdims=True)                # the tangent of the great circle at the midpoint
    h = 1e-4 * np.hypot(M[:, 0], M[:, 1])                        # half the length of the short arc
    ends = [np.cos(h)[:, None] * M + e * np.sin(h)[:, None] * t for e in (-1, 1)]
    phi = [np.arctan2(p[:, 2], np.hypot(p[:, 0], p[:, 1])) for p in ends]
    first = np.arctan2(M[:, 1], M[:, 0])
    lam = [first + (np.arctan2(p[:, 1], p[:, 0]) - first + np.pi) % (2 * np.pi) - np.pi for p in ends]    # one copy of the map
    x = [1.5 * a * np.sqrt(1 / 3 - (b / np.pi) ** 2) for a, b in zip(lam, phi)]
    return np.hypot(x[1] - x[0], phi[1] - phi[0]) / (2 * h) * arc / dt


def speed_differences(lat, lon, dt):
    phi, lam = np.deg2rad(lat), np.deg2rad((lon + 180) % 360 - 180)
    dphi, dlam = np.diff(phi), (np.diff(lam) + np.pi) % (2 * np.pi) - np.pi
    pm, lm = phi[:-1] + dphi / 2, (lam[:-1] + dlam / 2 + np.pi) % (2 * np.pi) - np.pi
    g = np.sqrt(1 / 3 - (pm / np.pi) ** 2)
    dg = -(pm / np.pi ** 2) / g
    return np.hypot(1.5 * (g * dlam + lm * dg * dphi), dphi) / dt


def measures(s, far):
    return float(np.std(np.log(s))), float(s[far].std() / s[far].mean())


def main():
    sweep = (ROOT / "conformal" / "reeval_sweep.md").read_text(encoding="utf-8")
    head = [c.strip() for c in sweep.split("\n")[0].strip("|").split("|")]
    record = {float(c[0]): c[head.index("Kavrayskiy VII")].replace(" ", "")
              for c in ([x.strip() for x in l.strip("|").split("|")] for l in re.findall(r"^\| [\d.]+ \|.*$", sweep, re.M))}
    print("1. mean over six nodes: inclination | sigma_ls, CV_eps by reeval.py | sigma_ls, CV_eps by the differences")
    polar, low, far_off, recorded, turns = [], [], [], True, False
    for inc in INCS:
        a, b = [], []
        for node in NODES:
            sat = satellite_from_elements("s", 500, inc, node)
            tr = sample_track(sat, DAY, DT)
            dist = 90 - np.rad2deg(np.abs(np.arcsin(np.clip(midpoints(tr.lat_deg, tr.lon_deg)[1][:, 2], -1, 1))))
            s, u, d = (f(tr.lat_deg, tr.lon_deg, DT) for f in (speed_kavrayskiy, speed_definition, speed_differences))
            far_off.append(np.abs(s / u - 1).max())
            a.append(measures(s, dist > EPS_DEG)); b.append(measures(d, dist > EPS_DEG))
            turn = np.abs((np.diff(tr.lon_deg) + 180) % 360 - 180)
            big = turn > 90
            if inc == 90:
                polar.append((node, int(big.sum()), big.sum() * 2 * np.pi / sat.model.no_kozai * 60 / DAY, turn[big].min(),
                              dist[big].max(), d[big].min() / np.median(d), np.std(np.log(s)), np.std(np.log(d)), np.std(np.log(d[~big]))))
            else:
                turns |= bool(big.any())
        (sa, ca), (sb, cb) = np.mean(a, 0), np.mean(b, 0)
        print(f"   i = {inc:5}: {sa:.6f} {ca:.6f} | {sb:.6f} {cb:.6f}")
        recorded &= f"{sa:.3f}/{ca:.3f}" == record[float(inc)]
        if inc != 90:
            low.append(max(abs(sa - sb), abs(ca - cb)))
    ok = report(max(far_off) < 1e-5, "the speed of reeval.py is that of the definition within a relative 1e-5 in every step of every track")
    ok &= report(recorded, "the first two columns are those of reeval_sweep.md in its three decimals")
    ok &= report(not turns, "away from 90 deg no step turns by more than 90 deg")
    print(f"   largest difference between the two pairs of columns away from 90 deg, in either measure: {max(low):.4f}")
    print("2. i = 90: node | steps that turn by more than 90 deg | per orbit | smallest turn, deg | farthest midpoint from a pole, deg | "
          "smallest speed by the differences over the median | sigma_ls by reeval.py | by the differences | by the differences without these steps")
    for p in polar:
        print(f"   {p[0]:3d} | {p[1]} | {p[2]:.2f} | {p[3]:.1f} | {p[4]:.3f} | {p[5]:.1f} | {p[6]:.4f} | {p[7]:.4f} | {p[8]:.4f}")
    ok &= report(max(p[4] for p in polar) < EPS_DEG, "every one of these steps is among those that CV_eps leaves out")
    print("PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()
