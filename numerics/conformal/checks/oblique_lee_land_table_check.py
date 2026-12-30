"""Floating point: the oblique Lee map with its meridian pair at 35 W on the footing of the table of the distances to land
(report.md, section 7.2): F_mean and F_max under the occupancy measures on the quadrature of the search, 96 arguments of
latitude by 96 longitudes, and the smallest distance of a cone point from land by landdist.py, with the functions of
opt4_round2.py.  A rotation about the Earth's axis moves the cone points relative to the longitudes of this quadrature and
changes the third decimal of the values, so the map is evaluated at the longitude at which it stands in the table.

1. Rows of the table that need no search, against opt4_round2.log: the member of the family M(alpha, beta) at which the
   search within the family ends, turned by 328 deg; Peirce's map turned by 163 deg; the four remote points.  The search
   within the family is repeated.  The row with every point at least 12 deg from land is the end of a search away from land
   and is not repeated here.
2. M regular with the meridian pair at 32 W against occupancy_search_end_points_check.log, part 4.
3. The oblique Lee map with the meridian pair at 35 W: the values of the row, against the range over rotations of
   occupancy_search_end_points_check.log, part 5, and the distance of cone_point_land_distance_check.log, part 1.
Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/oblique_lee_land_table_check.py > numerics/conformal/checks/oblique_lee_land_table_check.log
"""
import re

import numpy as np
from scipy.optimize import minimize

from numerics import ROOT
from numerics.conformal.landdist import LandDistance
from numerics.conformal.oblique_lee import ObliqueLee
from numerics.conformal.opt4 import REF, Problem, unit

HERE = ROOT / "conformal"
read = lambda n: (HERE / n).read_text(encoding="utf-8")


def turn(A, deg):
    c, s = np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg))
    return A @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return bool(ok)


def main():
    pb, land, ok = Problem(str(HERE / "fleet_2026-12-07.json"), with_tracks=False), LandDistance(), True

    def row(A):
        v = pb.occ_each(A)
        return v.mean(), v.max(), land(A).min()

    member = lambda x: unit(np.array([x[0], -x[0], 0., 0.]), np.array([0., 0., 180. - x[1], 180. + x[1]]))
    end = minimize(lambda x: pb.occ_each(member(x)).mean(), [55, 55], method="Nelder-Mead", options={"xatol": 0.05, "fatol": 1e-6}).x
    log = read("opt4_round2.log")
    print("1. rows of the table against opt4_round2.log: F_mean, F_max, smallest distance to land in degrees")
    remote = unit(np.array([32., 26., -22., -24.]), np.array([158., -42., 80., -128.]))
    for label, start, A in ((f"M({end[0]:.1f}, {end[1]:.1f}), meridian pair at 32 W", "M*, rotated 328°", turn(member(end), 328)),
                            ("Peirce, turned by 163 deg", "Peirce, rotated 163°", turn(REF["Peirce"], 163)), ("remote-4", "remote-4", remote)):
        rec = re.search(rf"^{re.escape(start)} .*?occ_mean=([\d.]+) occ_max=([\d.]+).*?land_min= *([\d.]+)°", log, re.M).groups()
        a, b, d = row(A)
        ok &= report((f"{a:.3f}", f"{b:.3f}", f"{d:.1f}") == rec, f"{label}: {a:.6f} {b:.6f} {d:.4f}, recorded {' '.join(rec)}")

    print("\n2. M regular, meridian pair at 32 W, against occupancy_search_end_points_check.log, part 4")
    ends = read("checks/occupancy_search_end_points_check.log")
    rec = re.search(r"^   M regular +([\d.]+) / ([\d.]+) ", ends.split("\n4. ")[1], re.M).groups()
    a, b, _ = row(ObliqueLee(-32.0).V)
    ok &= report((f"{a:.5f}", f"{b:.5f}") == rec, f"{a:.6f} {b:.6f}, recorded {' '.join(rec)}")

    print("\n3. the oblique Lee map, meridian pair at 35 W: F_mean, F_max, smallest distance to land in degrees")
    A = ObliqueLee(-35.0).V
    a, b, d = row(A)
    print(f"   {a:.6f} {b:.6f} {d:.4f}")
    lat, lon = np.rad2deg(np.arcsin(np.clip(A[:, 2], -1, 1))), np.rad2deg(np.arctan2(A[:, 1], A[:, 0]))
    print("   cone points (latitude, longitude): " + " ".join(f"({x + 0.0:.2f}, {y:.2f})" for x, y in zip(np.where(np.abs(lat) < 1e-9, 0.0, lat), lon)))
    m0, m1, x0, x1 = map(float, re.search(r"^   M regular +F_mean ([\d.]+) to ([\d.]+) +F_max ([\d.]+) to ([\d.]+)$", ends, re.M).groups())
    ok &= report(m0 - 5e-6 <= a <= m1 + 5e-6 and x0 - 5e-6 <= b <= x1 + 5e-6, f"within the ranges over fifteen rotations, F_mean {m0:.5f} to {m1:.5f} and F_max {x0:.5f} to {x1:.5f}")
    rec = re.findall(r"^      smallest: ([\d.]+) \|", read("checks/cone_point_land_distance_check.log").split("oblique Lee, meridian pair at 35 W")[1], re.M)[0]
    ok &= report(f"{d:.4f}" == rec, f"the distance of cone_point_land_distance_check.log, {rec}")
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
