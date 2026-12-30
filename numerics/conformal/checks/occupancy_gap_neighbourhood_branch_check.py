"""Floating point: the variance near the minimizer of the equatorial-pair family, with the cap points eliminated. In
the seven coordinates of identification.md, section 2, the band coordinates are (t1, t2, theta) and the cap
coordinates (t3, t4, lambda3, lambda4). For band coordinates at random within a half-width R of the minimizer: the cap
coordinates that minimize the variance, by descent from those of the family; the distance they move; the smallest
eigenvalue of the Hessian in the cap coordinates there, and at cap coordinates up to 0.05 away; the smallest eigenvalue
of the Schur complement of that block, which is the Hessian of the minimum over the cap points as a function of the
band coordinates; and the ratio of the growth of that minimum above min_Ce V_s to the squared distance of the band
coordinates. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_neighbourhood_branch_check.py.

    uv run --locked python conformal/checks/occupancy_gap_neighbourhood_branch_check.py > conformal/checks/occupancy_gap_neighbourhood_branch_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_equatorial_pair_check as eq
from numerics.conformal.checks.occupancy_gap_neighbourhood_check import V, Y, hess

BAND, CAP = [0, 1, 4], [2, 3, 5, 6]

def branch(s, y):
    """the cap coordinates that minimize the variance at the band coordinates of y, by descent from those of y"""
    def cost(z):
        v = y.copy(); v[CAP] = z; return V(s, v)
    r = minimize(cost, y[CAP], method="BFGS", options=dict(gtol=1e-10)); out = y.copy(); out[CAP] = r.x; return out

if __name__ == "__main__":
    rng = np.random.default_rng(20261210)
    for s in (0.7775, 0.778818, 0.779):
        rho, c, v_pair_min = eq.minimum(s); ye = Y(-np.log(rho), np.arccos(c)); H = hess(s, ye)
        zz = H[np.ix_(CAP, CAP)]; S = H[np.ix_(BAND, BAND)] - H[np.ix_(BAND, CAP)] @ np.linalg.solve(zz, H[np.ix_(CAP, BAND)])
        print(f"s = {s}: at y_e the cap block has eigenvalues {np.round(np.linalg.eigvalsh(zz), 4)}, its Schur complement {np.round(np.linalg.eigvalsh(S), 4)}")
        for R in (0.01, 0.03, 0.06, 0.1, 0.15, 0.2):
            schur, block, wide, move, growth = [], [], [], [], []
            for _ in range(10):
                y = ye.copy(); y[BAND] += R * rng.choice([-1, 1], 3) * rng.uniform(0.5, 1, 3); y = branch(s, y); H = hess(s, y)
                zz = H[np.ix_(CAP, CAP)]; S = H[np.ix_(BAND, BAND)] - H[np.ix_(BAND, CAP)] @ np.linalg.solve(zz, H[np.ix_(CAP, BAND)])
                schur.append(np.linalg.eigvalsh(S).min()); block.append(np.linalg.eigvalsh(zz).min()); move.append(np.abs(y[CAP] - ye[CAP]).max())
                growth.append((V(s, y) - v_pair_min) / np.sum((y[BAND] - ye[BAND]) ** 2))
                v = y.copy(); v[CAP] += 0.05 * rng.choice([-1, 1], 4); wide.append(np.linalg.eigvalsh(hess(s, v)[np.ix_(CAP, CAP)]).min())
            print(f"   R = {R}: Schur complement at least {min(schur):+.5f}; cap block at least {min(block):.5f}, at cap coordinates 0.05 away {min(wide):+.5f}; the cap coordinates move by up to {max(move):.4f}; growth ratio at least {min(growth):.5f}", flush=True)
