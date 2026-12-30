"""Floating-point checks behind fleet-optimum.md, from the general evaluation of the variance: at the two
configurations of the theorems for the fleet of fleet_2026-12-07.json, the gradient and the Hessian of F_mean by
central differences in the eight coordinates; the two orbits that attain F_max, the weight that annihilates the
gradient on the family, and the second derivatives of the two variances along the straight line and along the curve
of the theorem; F_max on that curve. No enclosure is computed.

    uv run --locked python occupancy_fleet_optimum_check.py > occupancy_fleet_optimum_check.log
"""
import json, pathlib, numpy as np
from numerics.conformal.checks import occupancy_collision_check as oc

sats = json.loads((pathlib.Path(__file__).parents[1] / "fleet_2026-12-07.json").read_text())
NAMES = [x["OBJECT_NAME"] for x in sats]; S = np.sin(np.radians([float(x["INCLINATION"]) for x in sats]))
def q_of(alpha, beta): c = np.arctanh(np.sin(np.radians(alpha))); h = np.radians(beta); return np.array([0, 0, c, -c, h, -h, np.pi, np.pi])
def variances(q): return np.array([oc.variance(s, [(np.tanh(q[j]), q[4 + j]) for j in range(4)]) for s in S])
def fmean(q): return np.sqrt(variances(q)).mean()
def grad(f, q, h):
    return np.array([(f(q + h * e) - f(q - h * e)) / (2 * h) for e in np.eye(8)])
def hess(f, q, h):
    H = np.zeros((8, 8)); f0 = f(q)
    for i in range(8):
        for j in range(i, 8):
            ei, ej = np.eye(8)[i] * h, np.eye(8)[j] * h
            H[i, j] = H[j, i] = ((f(q + ei + ej) - f(q + ei - ej) - f(q - ei + ej) + f(q - ei - ej)) / (4 * h * h) if i != j
                                 else (f(q + ei) - 2 * f0 + f(q - ei)) / (h * h))
    return H

if __name__ == "__main__":
    np.set_printoptions(linewidth=200, precision=6, suppress=True)
    print("1. F_mean at alpha 58.46544, beta 57.60720")
    q = q_of(58.46544, 57.60720)
    print("   F_mean", f"{fmean(q):.8f}", " standard deviations", dict(zip(NAMES, np.round(np.sqrt(variances(q)), 6))))
    print("   gradient, eight coordinates", grad(fmean, q, 1e-4))
    H = hess(fmean, q, 2e-3); w = np.linalg.eigvalsh(H); w7 = np.linalg.eigvalsh(H[:7, :7])
    print("   eigenvalues of the Hessian", w); print("   with the last longitude fixed", w7)
    print("2. F_max at alpha 54.61413, beta 52.31149")
    q = q_of(54.61413, 52.31149); v = variances(q); sd = np.sqrt(v); order = np.argsort(-sd)
    print("   standard deviations, descending", [(NAMES[k], round(float(sd[k]), 8)) for k in order[:4]])
    ia, ib = NAMES.index("STRIX-6"), NAMES.index("STRIX-3")
    ga = grad(lambda x: variances(x)[ia], q, 1e-4); gb = grad(lambda x: variances(x)[ib], q, 1e-4)
    P = np.array([[0, 0, 1, -1, 0, 0, 0, 0], [0, 0, 0, 0, 1, -1, 0, 0]], float)
    pa, pb = P @ ga, P @ gb; wt = [-pb[k] / (pa[k] - pb[k]) for k in range(2)]
    print("   gradients on the family", pa, pb, " weight from each component", wt)
    print("   weighted gradient, eight coordinates", wt[0] * ga + (1 - wt[0]) * gb)
    p = np.array([.6, -.6, 0, 0, 0, 0, 1, -1]); d = np.array([0, 0, .2, -.2, 0, 0, 0, 0]); z = 2e-3
    for k, g in ((ia, ga), (ib, gb)):
        line = (variances(q + z * p)[k] - 2 * v[k] + variances(q - z * p)[k]) / z**2
        curve = (variances(q + z * p + z * z * d / 2)[k] - 2 * v[k] + variances(q - z * p + z * z * d / 2)[k]) / z**2
        first = (variances(q + z * p)[k] - variances(q - z * p)[k]) / (2 * z)
        print(f"   {NAMES[k]}: first derivative along p {first:.2e}; second derivative on the line {line:.6f}, on the curve {curve:.6f}, line + g.d {line + g @ d:.6f}")
    HA = hess(lambda x: wt[0] * variances(x)[ia] + (1 - wt[0]) * variances(x)[ib], q, 2e-3)
    print("   weighted Hessian on the family, eigenvalues", np.linalg.eigvalsh(P @ HA @ P.T), " in eight coordinates", np.linalg.eigvalsh(HA))
    for zz in (0.02, 0.01, -0.01, 0.005):
        print(f"   z = {zz:+.3f}: F_max changes by {np.sqrt(variances(q + zz * p + zz * zz * d / 2).max()) - sd.max():+.3e}")
