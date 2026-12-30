"""Checks behind the stability of the branch of minima of the two-ring family in all eight coordinates.

1. The integrals over the phase for P_s and P_c against the expectations of occupancy_tworing.py; C = P_c - 2 p tanh 2t + p^2
   and its lower bound (1 - 2p) tanh 2t + p^2.
2. At minima of the family: 4 l = p G'(w) / t'(w) against the difference quotient of F_s' used in occupancy_tworing.py.
3. Along the branch of minima: the eigenvalues, the determinant D = (4 l + C - S)(a + b) - Q^2, and the smaller tilt
   eigenvalue against the certified lower bound.
4. Floating values of (4 l + C - S, a + b, Q) inside the enclosures of formalization/crossing/check_transverse.py.
5. The polar orbit: the block formulas against central differences of the kernel quadrature in the eight coordinates.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_tworing_stability_check.py.
"""
import pathlib
import sys
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from numerics.conformal.checks import occupancy_tworing as tw
from numerics.conformal.checks import occupancy_tworing_phase as ph
from numerics.conformal.checks.occupancy_square import variance

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / "formalization" / "crossing"))
import check_transverse as ct

PI = np.pi
S_PLUS = 0.6943850481663
SQ = [0.0, PI / 2, PI, 3 * PI / 2]


def phase_integrals(s, w):
    """(P_s, P_c) from the integrals over [0, 1]"""
    y, p, rest = s * np.sin(w), 2 * w / PI, PI / 2 - w; q = lambda f: quad(f, 0, 1, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
    inside = q(lambda x: y * (1 - (s * np.sin(w * x)) ** 2) / (1 - (s * np.sin(w * x) * y) ** 2))
    outside = q(lambda x: s * np.sin(w + rest * x) * (1 - y * y) / (1 - (s * np.sin(w + rest * x) * y) ** 2))
    across = q(lambda x: 2 * s * np.sin(w + rest * x) / (1 + (s * np.sin(w + rest * x)) ** 2))
    return p * inside + (1 - p) * outside, p * 2 * y / (1 + y * y) + (1 - p) * across


def w_min(s): return brentq(lambda w: ph.normalized_slope(s, w), 1e-3, 0.75, xtol=1e-14)


if __name__ == "__main__":
    print("1. P_s and P_c: integrals over the phase against the expectations; C against P_c - 2 p tanh 2t + p^2 and its lower bound")
    worst = [0.0, 0.0, 0.0]; low = np.inf
    for s in (0.3, 0.7, 0.9, 0.999, 1.0):
        for w in (0.1, 0.4, 0.75, 1.2):
            t = ph.t_of(s, w); h = tw.hessian_parts(s, t); ps, pc = phase_integrals(s, w); p, k = 2 * w / PI, np.tanh(2 * t)
            worst = [max(worst[0], abs(ps - (1 - h["b"]))), max(worst[1], abs(pc - (1 - h["a"]))), max(worst[2], abs(h["C"] - (pc - 2 * p * k + p * p)))]
            if w <= 0.75: low = min(low, h["C"] - ((1 - 2 * p) * k + p * p))
    print(f"   5 values of s up to 1, 4 phases: |P_s difference| <= {worst[0]:.1e}, |P_c difference| <= {worst[1]:.1e}, |C difference| <= {worst[2]:.1e}; smallest C - [(1 - 2p) tanh 2t + p^2] on w <= 3/4: {low:+.4f}")

    print("\n2. 4 l = p G'(w) / t'(w) at the minimum against the difference quotient of F_s'")
    for s in (0.7, 0.8, 0.9, 0.99):
        w = w_min(s); t = ph.t_of(s, w); tp = s * np.cos(w) / (1 - (s * np.sin(w)) ** 2)
        print(f"   s = {s}: {2 * w / PI * ph.normalized_slope_derivative(s, w).sum() / tp:.8f} against {4 * tw.hessian_parts(s, t)['ell']:.8f}")

    print("\n3. along the branch of minima")
    smallest = np.inf
    for s in (0.6944, 0.695, 0.7, 0.72, 0.75, 0.8, 0.829, 0.85, 0.9, 0.95, 0.99, 0.999, 1.0):
        w = w_min(s) if s < 1 else np.arcsin(np.tanh(tw.stationary_points(1.0, n=100)[0])); t = ph.t_of(s, w); h = tw.hessian_parts(s, t)
        D = (4 * h["ell"] + h["C"] - h["S"]) * (h["a"] + h["b"]) - h["Q"] ** 2; smallest = min(smallest, h["tilt"][0])
        print(f"   s = {s} ({np.degrees(np.arcsin(s)):.3f} deg): phase {w:.5f}, rings at {tw.latitude(t):.4f} deg; l = {h['ell']:.6f}, l + C/2 = {h['common shift']:.5f}, a/2 = {h['twist']:.5f}, "
              f"tilt {h['tilt'][0]:.6f} and {h['tilt'][1]:.5f}; D = {D:.6f}; positive eigenvalues {int(sum(v > 0 for v in h['eigenvalues']))} of 8")
    print(f"   smallest tilt eigenvalue on these members {smallest:.6f}; certified lower bound on the whole branch 2.0776e-04")

    print("\n4. floating values inside the enclosures of the checker, rectangles of width 1e-9 at minima, 512 panels")
    ok = True
    for sq in (Fr(7, 10), Fr(4, 5), Fr(9, 10), Fr(1)):
        s = float(sq); w = w_min(s) if s < 1 else np.arcsin(np.tanh(tw.stationary_points(1.0, n=100)[0])); wq = Fr(w).limit_denominator(10**9); t = ph.t_of(s, float(wq)); h = tw.hessian_parts(s, t)
        lo = sq - Fr(1, 10**9) if sq == 1 else sq
        A, B, Q = ct.tilt(lo, lo + Fr(1, 10**9), wq, wq + Fr(1, 10**9), 512)
        vals = (4 * h["ell"] + h["C"] - h["S"], h["a"] + h["b"], h["Q"]); tol = (2e-6, 0, 0)       # 4 l is exact only at the stationary phase; the float l is a difference quotient
        ok = ok and all(float(e.a) - d <= v <= float(e.b) + d for e, v, d in zip((A, B, Q), vals, tol))
    print(f"   s = 7/10, 4/5, 9/10, 1: (4 l + C - S, a + b, Q) inside: {ok}")

    print("\n5. the polar orbit: block formulas against central differences of the kernel quadrature (h = 2e-3)")
    t = tw.stationary_points(1.0, n=100)[0]; h = tw.hessian_parts(1.0, t); step = 2e-3
    x0 = np.array([t, -t, t, -t] + SQ); f = lambda x: variance(x[:4], x[4:], 90.0); f0 = f(x0); H = np.zeros((8, 8)); E = np.eye(8) * step
    for i in range(8):
        for j in range(i, 8):
            H[i, j] = H[j, i] = (f(x0 + E[i] + E[j]) - f(x0 + E[i] - E[j]) - f(x0 - E[i] + E[j]) + f(x0 - E[i] - E[j])) / (4 * step * step) if i != j else (f(x0 + E[i]) - 2 * f0 + f(x0 - E[i])) / (step * step)
    ev = np.sort(np.linalg.eigvalsh(H))
    print(f"   rings at {tw.latitude(t):.4f} deg; eigenvalues by differences: " + ", ".join(f"{v:+.6f}" for v in ev))
    print("   eigenvalues from the formulas:  " + ", ".join(f"{v:+.6f}" for v in h["eigenvalues"]) + f"; largest difference {np.abs(ev - h['eigenvalues']).max():.1e}")
