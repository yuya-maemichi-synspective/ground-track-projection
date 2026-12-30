"""Floating-point checks of the neighbourhood of the minimizer of the equatorial-pair family across the attainment
gap (identification.md), from the general evaluation of the variance and the
family minimum of occupancy_equatorial_pair_check.py. For slabs of formalization/attainment-gap/anchors.csv: the
distance of the minimizer from the anchor; the gradient within the family at the anchor; at random points of the
box and at its corners, the smallest eigenvalue of the Hessian in the seven coordinates by central differences and
the growth of the variance above the family minimum. No enclosure is computed.

    uv run --locked python occupancy_gap_neighbourhood_check.py > occupancy_gap_neighbourhood_check.log
"""
import csv, pathlib, numpy as np
from numerics.conformal.checks import occupancy_collision_check as oc
from numerics.conformal.checks import occupancy_equatorial_pair_check as eq

R, r, m = 3 / 1024, 3 / 2048, 1 / 1024
def V(s, y):
    t1, t2, t3, t4, th, l3, l4 = y
    return oc.variance(s, [(np.tanh(t1), th), (np.tanh(t2), -th), (np.tanh(t3), l3), (np.tanh(t4), l4)])
def Y(t, h): return np.array([0, 0, t, -t, h, np.pi, np.pi])
def hess(s, y, h=2e-4):
    H = np.zeros((7, 7)); f0 = V(s, y); E = np.eye(7) * h
    for i in range(7):
        H[i, i] = (V(s, y + E[i]) - 2 * f0 + V(s, y - E[i])) / h**2
        for j in range(i + 1, 7):
            H[i, j] = H[j, i] = (V(s, y + E[i] + E[j]) - V(s, y + E[i] - E[j]) - V(s, y - E[i] + E[j]) + V(s, y - E[i] - E[j])) / (4 * h * h)
    return H

if __name__ == "__main__":
    rng = np.random.default_rng(20261208)
    rows = list(csv.DictReader((pathlib.Path(__file__).parents[3] / "formalization/attainment-gap/anchors.csv").open()))
    worst_d = 0.0
    for row in rows:
        s = (int(row["lower_millionths"]) + int(row["upper_millionths"])) / 2e6
        for se in (int(row["lower_millionths"]) / 1e6, int(row["upper_millionths"]) / 1e6):
            rho, c, _ = eq.minimum(se); worst_d = max(worst_d, abs(-np.log(rho) - int(row["t_times_2pow32"]) / 2**32), abs(np.arccos(c) - int(row["theta_times_2pow32"]) / 2**32))
    print(f"1. {len(rows)} slabs; largest distance of the family minimizer at a slab end from the anchor {worst_d:.6f}; r = {r:.6f}")
    print("2. per slab: s, gradient within the family at the anchor, smallest eigenvalue over 6 points and 4 corners, smallest (V - min_Ce V_s) / |y - y_e|^2 over the same points; m = 1/1024, m/2 = 1/2048 = 0.000488")
    low_e, low_g = 9.0, 9.0
    for k in (0, 64, 128, 192, 256, 320, 384, 448, 512, 515):
        row = rows[k]; t, h = int(row["t_times_2pow32"]) / 2**32, int(row["theta_times_2pow32"]) / 2**32
        for s in (int(row["lower_millionths"]) / 1e6, int(row["upper_millionths"]) / 1e6):
            rho, c, v_pair_min = eq.minimum(s); ye = Y(-np.log(rho), np.arccos(c)); y0 = Y(t, h); d = 1e-5
            g = [(V(s, Y(t + d, h)) - V(s, Y(t - d, h))) / (2 * d), (V(s, Y(t, h + d)) - V(s, Y(t, h - d))) / (2 * d)]
            pts = [y0 + R * rng.uniform(-1, 1, 7) for _ in range(6)] + [y0 + R * rng.choice([-1, 1], 7) for _ in range(4)]
            ev = min(np.linalg.eigvalsh(hess(s, y)).min() for y in pts)
            gr = min((V(s, y) - v_pair_min) / np.sum((y - ye) ** 2) for y in pts)
            low_e, low_g = min(low_e, ev), min(low_g, gr)
            print(f"   {s:.6f}  gradient {g[0]:+.2e} {g[1]:+.2e}  eigenvalue {ev:.6f}  growth {gr:.6f}  V(y_e) - min_Ce V_s {V(s, ye) - v_pair_min:+.1e}")
    print(f"   smallest eigenvalue {low_e:.6f}, smallest growth ratio {low_g:.6f}")
