"""Floating point: for two cone points in the band and one in each cap, at the band points of the minimizer of the
equatorial-pair family, the projection bound of mode-bounds.md, section 4, with 40 modes plus the term that
couples the cap coefficients of the first M modes, in two forms: with the smallest eigenvalue q_n of the Gram matrix
of the two cap functions, as in the lemma on three modes, and with the Gram matrix itself, which couples the two caps.
Both are minimized over the two cap coefficients in the unit disk by descents. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_two_cap_gram_check.py.

    uv run --locked python conformal/checks/occupancy_gap_two_cap_gram_check.py > conformal/checks/occupancy_gap_two_cap_gram_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_equatorial_pair_check as ep
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks.occupancy_gap_three_band_check import phase

def parts(s, xb, xc, lam_bc, M, N=40):
    """projection bound with N modes; for n <= M the coefficients the projection chooses and the Gram matrix over 8 n^2"""
    ts = np.arctanh(s * np.clip(np.array([xb, xc]), -1, 1) * (1 - 1e-13)); T, w = phase(s, ts); beta = np.arctanh(s)
    f = np.abs(T - ts[0]) / 4 + np.abs(T - ts[1]) / 4 - np.log(np.cosh(T)); total = w @ f**2 - (w @ f) ** 2; Z = []; Gs = []
    for n in range(1, N + 1):
        K = np.stack([np.exp(n * (T - beta)), np.exp(-n * (T + beta))], axis=1)
        B = np.exp(-n * np.abs(T - ts[0])) + np.exp(1j * n * lam_bc) * np.exp(-n * np.abs(T - ts[1]))
        G = (K * w[:, None]).T @ K; coef = np.linalg.solve(G, (K * w[:, None]).T @ B); total += (w @ np.abs(B - K @ coef) ** 2) / (8 * n * n)
        if n <= M: Z.append(-coef); Gs.append(G / (8 * n * n))
    return total, Z, Gs

def coupled(Z, Gs, rng, gram):
    """smallest value over the two cap coefficients of the unit disk of the coupling term, by 41 descents"""
    def cost(v):
        z = [complex(v[0], v[1]), complex(v[2], v[3])]; z = [x / max(1, abs(x)) for x in z]; total = 0.0
        for n in range(len(Z)):
            d = np.array([z[0] ** (n + 1) - Z[n][0], z[1] ** (n + 1) - Z[n][1]])
            total += (d.conj() @ Gs[n] @ d).real if gram else np.linalg.eigvalsh(Gs[n])[0] * (abs(d) ** 2).sum()
        return total
    starts = [[Z[0][0].real, Z[0][0].imag, Z[0][1].real, Z[0][1].imag]] + [rng.uniform(-0.8, 0.8, 4) for _ in range(40)]
    return min(minimize(cost, x0, method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-16, maxiter=4000)).fun for x0 in starts)

if __name__ == "__main__":
    rng = np.random.default_rng(20261210)
    print("s; coupled modes M; projection bound less V_s(A_M); with the coupling by q_n; with the coupling by the Gram matrix; min_Ce V_s - V_s(A_M)")
    for s in (0.7775, 0.778, 0.7785, 0.779):
        v_mercator = pt.mercator(s); rho, c, v_pair_min = ep.minimum(s); lam_bc = 2 * np.arccos(c)
        for M in (3, 4, 6):
            total, Z, Gs = parts(s, 0.0, 0.0, lam_bc, M)
            print(f"   {s}; {M}; {total - v_mercator:+.6f}; {total + coupled(Z, Gs, rng, False) - v_mercator:+.6f}; {total + coupled(Z, Gs, rng, True) - v_mercator:+.6f}; {v_pair_min - v_mercator:+.6f}", flush=True)
