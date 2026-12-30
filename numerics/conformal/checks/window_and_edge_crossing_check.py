"""Floating point, on Peirce's map, for circular orbits at 500 km propagated with SGP4 at 10 s steps as in reeval.py:

1. sigma_ls of the eight 3 h windows of one day against sigma_ls of the day and of the day at six nodes
   (report.md, section 2.2).
2. The number of times per orbit that a track crosses an edge of Peirce's square, counted in two ways: as the steps
   south of the equator that cross one of the four meridians through the cone points of cone4.PEIRCE, and as
   the jumps of the track on PROJ's peirce_q square, whose cone points lie on other meridians; and the crossings
   of one meridian (report.md, section 3.2).  The orbits of a day are 86400 s over the period.  The polar orbit is
   left out: its track passes through the south pole, a corner of the square.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/window_and_edge_crossing_check.py.

    uv run --locked python conformal/checks/window_and_edge_crossing_check.py > conformal/checks/window_and_edge_crossing_check.log
"""
import numpy as np
import pyproj

from numerics.conformal.reeval import metrics
from numerics.tracks import sample_track, satellite_from_elements

DT = 10.0
DAY = 24 * 3600


def track(inc, node):
    sat = satellite_from_elements("s", 500, inc, node)
    return sample_track(sat, DAY, DT), 2 * np.pi / sat.model.no_kozai * 60


def crossings(lon, m):
    a = lon[:-1] % 360
    b = a + (np.diff(lon) + 180) % 360 - 180
    return np.floor((a - m) / 360) != np.floor((b - m) / 360)


def main():
    print("1. sigma_ls on Peirce's map: the day at node 0 | its eight 3 h windows, smallest to largest, standard deviation | the day at six nodes, smallest to largest, standard deviation")
    lo, hi, day = [], [], []
    for inc in (30, 45, 65, 82.6, 97.4):
        tr, _ = track(inc, 0)
        n = len(tr.lat_deg) // 8
        full = metrics("Peirce", tr.lat_deg, tr.lon_deg, DT)[0]
        w = [metrics("Peirce", tr.lat_deg[j * n:(j + 1) * n + 1], tr.lon_deg[j * n:(j + 1) * n + 1], DT)[0] for j in range(8)]
        nodes = []
        for node in range(0, 360, 60):
            t, _ = track(inc, node)
            nodes.append(metrics("Peirce", t.lat_deg, t.lon_deg, DT)[0])
        lo.append(min(w)); hi.append(max(w)); day += nodes
        print(f"   i = {inc:5}: {full:.3f} | {min(w):.3f} to {max(w):.3f}, {np.std(w):.4f} | {min(nodes):.3f} to {max(nodes):.3f}, {np.std(nodes):.4f}")
    print(f"   3 h windows: {min(lo):.3f} to {max(hi):.3f}; days: {min(day):.3f} to {max(day):.3f}")

    print("2. crossings per orbit, mean over six nodes: edges by meridians | edges by jumps on PROJ's square | one meridian")
    square = pyproj.Proj("+proj=peirce_q +shape=square +R=1")
    for inc in (15, 30, 45, 65, 82.6, 97.4):
        e, j, c = [], [], []
        for node in range(0, 360, 60):
            tr, period = track(inc, node)
            orbits = DAY / period
            south = (tr.lat_deg[:-1] + tr.lat_deg[1:]) / 2 < 0
            e.append(sum(int(np.sum(crossings(tr.lon_deg, m) & south)) for m in (0, 90, 180, 270)) / orbits)
            x, y = square(tr.lon_deg, tr.lat_deg)
            j.append(int(np.sum(np.hypot(np.diff(x), np.diff(y)) > 0.5)) / orbits)
            c.append(int(np.sum(crossings(tr.lon_deg, 180))) / orbits)
        print(f"   i = {inc:5}: {np.mean(e):.2f} | {np.mean(j):.2f} | {np.mean(c):.2f}   (period {period / 60:.2f} min)")
        assert abs(np.mean(e) - np.mean(j)) < 0.15


if __name__ == "__main__":
    main()
