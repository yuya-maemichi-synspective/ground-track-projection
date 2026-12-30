"""Floating point: the distances to land of the configurations of opt4_round2.log with more digits (report.md, section 7.2).

landdist.LandDistance gives the distance from a point to the nearest of a set of samples of the coast, 0.25 deg apart or
closer, so its value is not below the distance to the coast itself.  Beside it stands the distance to the edges of the
same polygons (Natural Earth 110m, straight in longitude and latitude): samples 0.001 deg apart over the edges with a
sample within 1 deg of the nearest one.  Kilometres are the angle times 6371.0088 km, the mean radius of the Earth.

1. M(58.6, 56.6) of report.md with the meridian pair at 32 W, and the oblique Lee map with the meridian pair at 35 W, at
   each cone point.
2. The configurations of opt4_round2.py with their distances to land, from a run of that program inside this one, which
   must print opt4_round2.log: M*, Peirce's map rotated, the four remote points and the end points of the two searches
   away from land, with F_mean on the quadrature of the search.
Run from the top of the archive as follows; the run of opt4_round2.py takes most of the time.

    uv run --locked python numerics/conformal/checks/cone_point_land_distance_check.py > numerics/conformal/checks/cone_point_land_distance_check.log
"""
import contextlib
import io
import json
import re
import runpy

import numpy as np
from shapely.geometry import shape

from numerics import ROOT
from numerics.conformal.landdist import LandDistance
from numerics.conformal.opt4 import unit

KM = 6371.0088 * np.pi / 180


def edges():
    """the edges of the exterior rings, as in landdist.py: arrays (lon, lat) of their two ends"""
    a, b = [], []
    for f in json.loads((ROOT / "ne_110m_land.geojson").read_text(encoding="utf-8"))["features"]:
        g = shape(f["geometry"])
        for poly in g.geoms if g.geom_type == "MultiPolygon" else [g]:
            c = np.asarray(poly.exterior.coords)
            a.append(c[:-1])
            b.append(c[1:])
    return np.concatenate(a), np.concatenate(b)


def angle(p, q):
    return np.rad2deg(2 * np.arcsin(np.clip(np.linalg.norm(q - p, axis=-1) / 2, 0, 1)))


def to_edges(p, a, b):
    """distance in degrees from the unit vector p to the edges from a to b, and the nearest point (lat, lon)"""
    n = np.maximum(2, np.ceil(np.hypot(*(b - a).T) / 0.25).astype(int) + 1)
    coarse = np.array([angle(p, unit(*(x + (y - x) * np.linspace(0, 1, k)[:, None]).T[::-1])).min() for x, y, k in zip(a, b, n)])
    best = (np.inf, None)
    for j in np.flatnonzero(coarse < coarse.min() + 1):
        pts = a[j] + (b[j] - a[j]) * np.linspace(0, 1, int(np.hypot(*(b[j] - a[j])) / 0.001) + 2)[:, None]
        d = angle(p, unit(pts[:, 1], pts[:, 0]))
        if d.min() < best[0]:
            best = (float(d.min()), tuple(pts[d.argmin()][::-1]))
    return best


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return bool(ok)


def main():
    land, (a, b) = LandDistance(), edges()
    ok, worst = True, 0.0

    def both(A):
        s, e = land(A), [to_edges(p, a, b) for p in A]
        return s, np.array([x[0] for x in e]), [x[1] for x in e]

    print("1. cone point | distance to land, deg, by landdist.py | to the edges | km | nearest point of the coast (latitude, longitude)")
    tet = np.rad2deg(np.arctan(np.sqrt(2)))
    for name, al, be, west in (("M(58.6, 56.6), meridian pair at 32 W", 58.6, 56.6, 32), ("oblique Lee, meridian pair at 35 W", tet, tet, 35)):
        lat, lon = np.array([al, -al, 0, 0]), (np.array([0, 0, 180 - be, 180 + be]) - west + 180) % 360 - 180
        s, e, where = both(unit(lat, lon))
        print(f"   {name}")
        for q in range(4):
            print(f"      ({lat[q]:.2f}, {lon[q]:.2f}) | {s[q]:.4f} | {e[q]:.4f} | {e[q] * KM:.1f} | ({where[q][0]:.2f}, {where[q][1]:.2f})")
        print(f"      smallest: {s.min():.4f} | {e.min():.4f} | {e.min() * KM:.1f}")
        worst = max(worst, (s - e).max())
        ok &= report((s >= e - 1e-9).all(), "the samples of landdist.py are not nearer than the edges")

    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        r2 = runpy.run_path(str(ROOT / "conformal/opt4_round2.py"), run_name="__main__")
    record = (ROOT / "conformal/opt4_round2.log").read_text(encoding="utf-8")
    print("\n2. configurations of opt4_round2.py")
    ok &= report(out.getvalue() == record, "the run prints opt4_round2.log")
    print("   configuration | smallest distance to land, deg, by landdist.py | to the edges | km | F_mean on the 96 by 96 quadrature")
    turn = {t: float(x) for t, x in re.findall(r"^(M\*|Peirce), rotated (\d+)°", record, re.M)}
    rows = [(f"M*, alpha {r2['a_s']:.3f}, beta {r2['b_s']:.3f}, rotated {turn['M*']:.0f} deg", r2["rotz"](r2["Mstar"], turn["M*"])),
            (f"Peirce, rotated {turn['Peirce']:.0f} deg", r2["rotz"](r2["REF"]["Peirce"], turn["Peirce"])), ("remote-4", r2["Arem"])]
    rows += [(f"d0 = {d0:.0f} deg, end point {j + 1}", A) for d0, v in r2["res"].items() for j, (_, A) in enumerate(v[:2])]
    got = []
    for name, A in rows:
        s, e, _ = both(A)
        worst = max(worst, (s - e).max())
        ok &= (s >= e - 1e-9).all()
        got.append(f"{s.min():.1f}")
        print(f"   {name} | {s.min():.4f} | {e.min():.4f} | {e.min() * KM:.1f} | {r2['pb'].occ_each(A).mean():.4f}")
    logged = dict(re.findall(r"^(M\*, rotated|Peirce, rotated|remote-4|d0=\d+° #\d).*?land_min= *([\d.]+)°", record, re.M))
    ok &= report(got == list(logged.values()), "the distances by landdist.py round to those of opt4_round2.log: " + ", ".join(logged.values()))
    ok &= report(worst < 0.05, f"the samples of landdist.py are farther than the edges by at most 0.05 deg: largest difference {worst:.4f}")
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
