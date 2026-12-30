"""Floating point: how far from the minimizer of the equatorial-pair family the Hessian of the variance stays positive
definite, in the seven coordinates of identification.md, section 2. For three inclinations around s_e: the
eigenvalues at the minimizer and the softest direction; then, at 14 random points with every coordinate between half
and the whole of a half-width R from the minimizer, the smallest eigenvalue by central differences and the smallest
ratio of the growth of the variance to the squared distance. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_neighbourhood_radius_check.py.

    uv run --locked python conformal/checks/occupancy_gap_neighbourhood_radius_check.py > conformal/checks/occupancy_gap_neighbourhood_radius_check.log
"""
import numpy as np
from numerics.conformal.checks import occupancy_equatorial_pair_check as eq
from numerics.conformal.checks.occupancy_gap_neighbourhood_check import V, Y, hess

if __name__ == "__main__":
    rng = np.random.default_rng(20261210)
    for s in (0.7775, 0.778818, 0.779):
        rho, c, v_pair_min = eq.minimum(s); ye = Y(-np.log(rho), np.arccos(c)); ev, vec = np.linalg.eigh(hess(s, ye))
        print(f"s = {s}: y_e = {np.round(ye, 4)}")
        print(f"   eigenvalues at y_e {np.round(ev, 5)}; softest direction {np.round(vec[:, 0], 3)}")
        for R in (0.003, 0.01, 0.02, 0.04, 0.06, 0.08, 0.1, 0.15):
            evs, growth = [], []
            for _ in range(14):
                y = ye + R * rng.choice([-1, 1], 7) * rng.uniform(0.5, 1, 7); evs.append(np.linalg.eigvalsh(hess(s, y)).min()); growth.append((V(s, y) - v_pair_min) / np.sum((y - ye) ** 2))
            print(f"   R = {R}: smallest eigenvalue {min(evs):+.5f}, median {np.median(evs):+.5f}; smallest growth ratio {min(growth):.5f}", flush=True)
