"""Placements minimizing the area dispersion sigma_mu_area(k_A) for each tiling signature.

sigma_mu_area^2 = 1 - pi^2/6 + (pi^2/24) Q + (1/2) sum_{j<l} alpha_j alpha_l Li2((1 + A_j.A_l)/2),
alpha_j = 1 - 1/e_j, Q = sum_j alpha_j^2.

1. Multistart minimization over unit vectors. With equal weights (p2, p3) the minimizer follows from Jensen's
   inequality: all pair products equal -1/(n - 1).
2. Cross-signature lower bound sigma_mu_area^2 >= 3/2 - pi^2/6 + (pi^2/24 - 1/4) Q against the p2 minimum.
3. p4 and p6 as convex problems over Gram matrices B (B >= 0, B_jj = 1): an independent solve in the three
   off-diagonal entries, the rank and distinctness of the optimum, and the KKT residual.
   With F(t) = Li2((1 + t)/2) + const, F'(t) = -ln((1 - t)/2) / (1 + t), and D_jl = alpha_j alpha_l F'(B_jl) / 2,
   the dual matrix is S = D + diag(lambda) with S >= 0 and S B = 0.  For a rank-two B, S = v v^T with
   v_j = sqrt(D_jl D_jm / D_lm) > 0, which is positive semidefinite by construction, and S B = 0 reduces to
   sum_j v_j A_j = 0.  The residual printed is |sum_j v_j A_j| / |v|: floating-point evidence, not an exact certificate.
4. Weighted Jensen bound sigma_mu_area^2 >= 1 - pi^2/6 + pi^2 Q/24 + ((4 - Q)/4) Li2((2 - Q)/(4 - Q)), and its excess for
   p4 and p6 over the p3 minimum in exact rational arithmetic.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import spence

PI = np.pi
Li2 = lambda x: spence(1.0 - np.asarray(x, float))

def sigma(A, e):
    al = 1 - 1 / np.array(e, float); n = len(e)
    pair = sum(al[j] * al[l] * float(Li2((1 + np.clip(A[j] @ A[l], -1, 1)) / 2)) for j in range(n) for l in range(j + 1, n))
    return np.sqrt(1 - PI**2 / 6 + PI**2 / 24 * (al**2).sum() + 0.5 * pair)

def to_A(x, n):
    z = np.tanh(x[:n]); r = np.sqrt(1 - z**2); return np.stack([r * np.cos(x[n:]), r * np.sin(x[n:]), z], -1)

def search(e, starts=60, seed=0):
    n = len(e); rng = np.random.default_rng(seed); res = []
    for _ in range(starts):
        v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1, keepdims=True)
        x0 = np.concatenate([np.arctanh(np.clip(v[:, 2], -0.999, 0.999)), np.arctan2(v[:, 1], v[:, 0])])
        r = minimize(lambda x: sigma(to_A(x, n), e) ** 2, x0, method="Nelder-Mead", options={"maxiter": 6000, "xatol": 1e-10, "fatol": 1e-14})
        res.append((np.sqrt(r.fun), to_A(r.x, n)))
    res.sort(key=lambda t: t[0]); return res

def describe(A):
    ang = np.rad2deg(np.arccos(np.clip(A @ A.T, -1, 1))); n = len(A)
    s = "separations " + ", ".join(f"{j + 1}-{l + 1}: {ang[j, l]:.2f}" for j in range(n) for l in range(j + 1, n))
    if n == 3: s += f"; triple product {abs(np.linalg.det(A)):.1e} (0 = on one great circle)"
    return s

if __name__ == "__main__":
    for name, e, ref in (("p2 (2,2,2,2)", [2, 2, 2, 2], np.sqrt(1 - PI**2 / 8 + 0.75 * float(Li2(1 / 3)))),
                         ("p3 (3,3,3)", [3, 3, 3], np.sqrt(1 - PI**2 / 9 + 2 / 3 * float(Li2(0.25)))),
                         ("p4 (4,4,2)", [4, 4, 2], None), ("p6 (6,3,2)", [6, 3, 2], None)):
        res = search(e); vals = np.array([r[0] for r in res])
        print(f"{name}: best of 60 starts {vals[0]:.8f}; starts within 1e-7 of the best: {(vals < vals[0] + 1e-7).sum()}; worst start {vals[-1]:.6f}")
        if ref is not None: print(f"   Jensen minimum {ref:.8f}")
        print("   " + describe(res[0][1]) + f"   (orders {e})", flush=True)


def Fp(t): return -np.log((1 - t) / 2) / (1 + t)
def pair_obj(b, al): return al[0] * al[1] * float(Li2((1 + b[0]) / 2)) + al[0] * al[2] * float(Li2((1 + b[1]) / 2)) + al[1] * al[2] * float(Li2((1 + b[2]) / 2))
def gram(b): return np.array([[1, b[0], b[1]], [b[0], 1, b[2]], [b[1], b[2], 1]])

if __name__ == "__main__":
    print("\n2. cross-signature lower bound")
    s_star = np.sqrt(1 - PI**2 / 8 + 0.75 * float(Li2(1 / 3)))
    print(f"   p2 minimum {s_star:.6f};  Li2(1/3) = {float(Li2(1 / 3)):.6f} <= 3/8, so sigma*^2 <= 41/32 - pi^2/8 = {41 / 32 - PI**2 / 8:.6f}")
    for name, e in (("p3", [3, 3, 3]), ("p4", [4, 4, 2]), ("p6", [6, 3, 2])):
        Q = ((1 - 1 / np.array(e, float)) ** 2).sum(); lb2 = 1.5 - PI**2 / 6 + (PI**2 / 24 - 0.25) * Q
        print(f"   {name}: Q = {Q:.6f}, bound on sigma^2 {lb2:.6f}, on sigma {np.sqrt(lb2):.6f}")
    print(f"   41/32 - pi^2/8 < 7/6 - pi^2/9  is  11/96 = {11 / 96:.6f} < pi^2/72 = {PI**2 / 72:.6f}")

    print("\n3. Gram-matrix formulation for p4 and p6")
    for name, e in (("p4 (4,4,2)", [4, 4, 2]), ("p6 (6,3,2)", [6, 3, 2])):
        al = 1 - 1 / np.array(e, float); const = 1 - PI**2 / 6 + PI**2 / 24 * (al**2).sum()
        # (a) planar refinement: angles (0, x0, x1) on a great circle, tight tolerance
        best = None
        for x0 in np.deg2rad([100, 120, 140]):
            for x1 in np.deg2rad([220, 240, 260]):
                r = minimize(lambda x: pair_obj([np.cos(x[0]), np.cos(x[1]), np.cos(x[1] - x[0])], al), [x0, x1], method="BFGS", options={"gtol": 1e-13})
                if best is None or r.fun < best.fun: best = r
        th = np.array([0.0, best.x[0], best.x[1]]); A = np.stack([np.cos(th), np.sin(th), 0 * th], -1); B = A @ A.T
        b = [B[0, 1], B[0, 2], B[1, 2]]; val = pair_obj(b, al)
        print(f"   {name}: sigma_mu_area = {np.sqrt(const + 0.5 * val):.8f}; separations 1-2 {np.rad2deg(np.arccos(b[0])):.4f}, 1-3 {np.rad2deg(np.arccos(b[1])):.4f}, 2-3 {np.rad2deg(np.arccos(b[2])):.4f} deg")
        # (b) independent convex solve in the off-diagonal entries with det B >= 0
        outs = []
        for seed in range(8):
            b0 = np.random.default_rng(seed).uniform(-0.4, 0.1, 3)
            r = minimize(lambda x: pair_obj(x, al), b0, method="SLSQP", bounds=[(-1, 1)] * 3, options={"ftol": 1e-15, "maxiter": 500},
                         constraints=[{"type": "ineq", "fun": lambda x: np.linalg.det(gram(x))}, {"type": "ineq", "fun": lambda x: 1 - x**2}])
            if np.linalg.eigvalsh(gram(r.x)).min() > -1e-7: outs.append(r)
        r = min(outs, key=lambda q: q.fun)
        print(f"      elliptope solve (SLSQP, {len(outs)} feasible of 8 starts): objective {r.fun:.10f} against {val:.10f}; largest entry difference {np.abs(np.array(r.x) - np.array(b)).max():.1e}; spread of objective over starts {max(q.fun for q in outs) - r.fun:.1e}")
        ev = np.linalg.eigvalsh(B); print(f"      eigenvalues of B: {ev[0]:.1e}, {ev[1]:.6f}, {ev[2]:.6f}  (rank two); largest off-diagonal entry {max(b):.6f} (points distinct)")
        coll = min(al[j] * al[l] * (PI**2 / 6) + (al[j] + al[l]) * al[m] * 0.0 for j, l, m in ((0, 1, 2), (0, 2, 1), (1, 2, 0)))
        print(f"      pair objective {val:.6f}; smallest value with two points coincident (third antipodal) {coll:.6f}")
        D = {(j, l): al[j] * al[l] * Fp(B[j, l]) / 2 for j in range(3) for l in range(j + 1, 3)}
        v = np.array([np.sqrt(D[0, 1] * D[0, 2] / D[1, 2]), np.sqrt(D[0, 1] * D[1, 2] / D[0, 2]), np.sqrt(D[0, 2] * D[1, 2] / D[0, 1])])
        S = np.outer(v, v); lam = v**2
        print(f"      KKT: v = {np.round(v, 6)}, lambda = v^2; |sum v_j A_j| / |v| = {np.linalg.norm(v @ A) / np.linalg.norm(v):.1e}; |S B| = {np.abs(S @ B).max():.1e}; smallest eigenvalue of S {np.linalg.eigvalsh(S).min():.1e}")

if __name__ == "__main__":
    print("\n4. weighted Jensen bound sigma_mu_area^2 >= 1 - pi^2/6 + pi^2 Q/24 + ((4 - Q)/4) Li2((2 - Q)/(4 - Q))")
    from fractions import Fraction as Fr
    def enclose(x, n=12):
        """Rational enclosure of Li2(x), 0 < x < 1: partial sum, and partial sum plus the geometric tail bound"""
        lo = sum(x**m / m**2 for m in range(1, n + 1)); return lo, lo + x ** (n + 1) / ((n + 1) ** 2 * (1 - x))
    Qs = {"p2": Fr(1), "p3": Fr(4, 3), "p4": Fr(11, 8), "p6": Fr(25, 18)}
    for name, Q in Qs.items():
        q = float(Q); print(f"   {name}: Q = {Q}, argument {(2 - Q) / (4 - Q)}, bound on sigma {np.sqrt(1 - PI**2 / 6 + PI**2 * q / 24 + (4 - q) / 4 * float(Li2((2 - q) / (4 - q)))):.6f}")
    PI2_LO = Fr(98696, 10000); assert float(PI2_LO) < PI**2
    lo3, hi3 = enclose(Fr(1, 4))
    for name in ("p4", "p6"):
        Q = Qs[name]; lo, hi = enclose((2 - Q) / (4 - Q))
        gap = PI2_LO * (Q - Qs["p3"]) / 24 + (4 - Q) / 4 * lo - (4 - Qs["p3"]) / 4 * hi3
        print(f"   {name} bound minus p3 minimum, in sigma^2, exact rational lower bound with pi^2 > {float(PI2_LO)}: {float(gap):.6f} > 0: {gap > 0}")
