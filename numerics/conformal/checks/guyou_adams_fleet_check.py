"""Floating point: the fleet metrics along the tracks, as in reeval.py, for the configurations of Guyou's map and of
Adams's hemisphere-in-a-square (report.md, section 6).

Cone points, in degrees (latitude, longitude from the central meridian c), as in guyou_adams_rotation_check.py:
  Guyou   (45, 90), (-45, 90), (45, -90), (-45, -90)
  Adams   (90, 0), (-90, 0), (0, 90), (0, -90)
The scale factor is the closed form of report.md, section 3.3, cone4.scale.

1. Per satellite of fleet_2026-12-07.json, 24 h at 10 s steps: sigma_ls and CV_eps with eps = 1 deg, for c = 0.
2. Mean, maximum and the means of the two groups of the fleet.  The rows of Peirce and Mercator are those of the
   tables of report.md, section 7.1.
3. The largest share of the steps left out of CV_eps.
4. The fleet mean and maximum for other central meridians.
5. The same for Peirce's cone points turned about the axis.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/guyou_adams_fleet_check.py.  Needs numpy, pyproj, sgp4 and skyfield.

    uv run --locked python conformal/checks/guyou_adams_fleet_check.py > conformal/checks/guyou_adams_fleet_check.log
"""
from numerics import ROOT
import numpy as np

from numerics.conformal import reeval
from numerics.conformal.cone4 import scale, unit

DT = 10.0


def guyou(c):
    return unit([45, -45, 45, -45], [c + 90, c + 90, c - 90, c - 90])


def adams(c):
    return unit([90, -90, 0, 0], [0, 0, c + 90, c - 90])


def add(name, A):
    reeval.PROJS[name] = reeval.conformal(lambda M, A=A: scale(M, A), A)


tracks = []
for s in reeval.omm_sats(str(ROOT / "conformal/fleet_2026-12-07.json")):
    tr = reeval.sample_track(s, 24 * 3600, DT)
    tracks.append((s.name, tr.inclination_deg, tr.lat_deg, tr.lon_deg))
tracks.sort(key=lambda r: -r[1])


def fleet(name):
    return [reeval.metrics(name, lat, lon, DT) for _, _, lat, lon in tracks]


def groups(rows, j):
    v = np.array([r[j] for r in rows])
    inc = np.array([t[1] for t in tracks])
    return v.mean(), v.max(), v[inc > 90].mean(), v[inc < 90].mean()


add("Guyou", guyou(0.0))
add("Adams", adams(0.0))
names = ["Peirce", "Guyou", "Adams", "Mercator"]
res = {n: fleet(n) for n in names}
print(f"{len(tracks)} satellites, 24 h, step {DT:.0f} s; SSO group {sum(t[1] > 90 for t in tracks)}, group below 90 deg {sum(t[1] < 90 for t in tracks)}")
print("\n1. per satellite, sigma_ls / CV_eps (eps = 1 deg), central meridian 0 for Guyou and Adams")
print("| satellite | i [deg] | " + " | ".join(names) + " |")
print("|---|---|" + "---|" * len(names))
for k, (nm, inc, _, _) in enumerate(tracks):
    print(f"| {nm} | {inc:.1f} | " + " | ".join(f"{res[n][k][0]:.3f} / {res[n][k][1]:.3f}" for n in names) + " |")
for j, label in ((0, "sigma_ls"), (1, "CV_eps")):
    print(f"\n2. {label}: mean, max, mean of the SSO group, mean of the group below 90 deg")
    for n in names:
        print(f"   {n:9s} " + "  ".join(f"{x:.3f}" for x in groups(res[n], j)))
print("\n3. share of the steps left out of CV_eps, largest over the fleet: " + ", ".join(f"{n} {100 * max(r[2] for r in res[n]):.2f}%" for n in names))
print("\n4. central meridian c: fleet mean and maximum of sigma_ls, then of CV_eps")
for fam, f in (("Guyou", guyou), ("Adams", adams)):
    for c in (0, 15, 30, 45, 60, 75, 90, 120, 150):
        add("x", f(float(c)))
        r = fleet("x")
        a, b = groups(r, 0), groups(r, 1)
        print(f"   {fam} c = {c:3d}: {a[0]:.3f} {a[1]:.3f}   {b[0]:.3f} {b[1]:.3f}")
print("\n5. Peirce with its cone points turned by c about the axis: fleet mean and maximum of sigma_ls, then of CV_eps")
for c in (0, 15, 30, 45, 60, 75):
    add("x", unit([0, 0, 0, 0], [c, c + 90, c + 180, c + 270]))
    r = fleet("x")
    a, b = groups(r, 0), groups(r, 1)
    print(f"   Peirce c = {c:3d}: {a[0]:.3f} {a[1]:.3f}   {b[0]:.3f} {b[1]:.3f}")
