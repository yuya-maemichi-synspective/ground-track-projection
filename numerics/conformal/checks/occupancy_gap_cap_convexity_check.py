"""Floating point: the convexity of the variance in the cap coefficients (identification.md, section 2), for two
cone points in the band and one in each cap. For band points of the set H of the note and beyond it, and cap
coefficients sampled in the closed unit disk, three in ten on the unit circle: the smallest eigenvalue of the Hessian
of sum_{n<=12} d_n^* G_n d_n / (8 n^2) in (Re Z_N, Im Z_N, Re Z_S, Im Z_S), with the Gram matrices G_n and the
coefficients of the projection from a quadrature. The lemma of the note has the lower bound 0.006 on H. No enclosure
is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_cap_convexity_check.py.

    uv run --locked python conformal/checks/occupancy_gap_cap_convexity_check.py > conformal/checks/occupancy_gap_cap_convexity_check.log
"""
import numpy as np
from numerics.conformal.checks.occupancy_gap_two_cap_gram_check import parts

def hessian(Zh, Gs, z):
    H = np.zeros((4, 4))
    for n in range(len(Zh)):
        m = n + 1; d = np.array([z[0] ** m - Zh[n][0], z[1] ** m - Zh[n][1]]); J = np.array([m * z[0] ** (m - 1), m * z[1] ** (m - 1)]); Gd = Gs[n] @ d
        for a in range(2):
            for b in range(2):
                c = np.conj(J[a]) * Gs[n][a, b] * J[b]
                for p, ua in enumerate((1, 1j)):
                    for q, ub in enumerate((1, 1j)): H[2 * a + p, 2 * b + q] += 2 * (np.conj(ua) * c * ub).real
            if m >= 2:
                k = np.conj(Gd[a]) * m * (m - 1) * z[a] ** (m - 2)
                for p, ua in enumerate((1, 1j)):
                    for q, ub in enumerate((1, 1j)): H[2 * a + p, 2 * a + q] += 2 * (k * ua * ub).real
    return H

if __name__ == "__main__":
    rng = np.random.default_rng(20261210)
    for label, tmax, lo, hi in (("H: |t| <= 0.08, lam_bc in [21 pi/32, 24 pi/32]", 0.08, 21, 24), ("|t| <= 0.155, lam_bc in [20 pi/32, 25 pi/32]", 0.155, 20, 25), ("|t| <= 0.3, lam_bc in [18 pi/32, 27 pi/32]", 0.3, 18, 27)):
        for s in (0.7775, 0.779):
            worst = 9.0
            for _ in range(40):
                tb, tc = rng.uniform(-tmax, tmax, 2); lam_bc = rng.uniform(lo, hi) * np.pi / 32; _, Zh, Gs = parts(s, np.tanh(tb) / s, np.tanh(tc) / s, lam_bc, 12)
                for _ in range(150):
                    z = [(1.0 if rng.uniform() < 0.3 else np.sqrt(rng.uniform())) * np.exp(2j * np.pi * rng.uniform()) for _ in range(2)]
                    worst = min(worst, np.linalg.eigvalsh(hessian(Zh, Gs, z)).min())
            print(f"{label}; s = {s}: smallest eigenvalue on 40 band points and 150 pairs of cap coefficients each {worst:.5f}", flush=True)
