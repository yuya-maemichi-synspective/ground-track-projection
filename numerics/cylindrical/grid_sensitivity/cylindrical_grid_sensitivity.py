"""Do the cylindrical fleet optima move with the latitude grid of ln h^2?
For grid steps 0.25, 0.125 and 0.0625 deg: the optimum without a cap (ln h^2 bounded to [-14, 14]) and under the
cap A = 2 on the ratio of the principal scales, for the fleet mean and the fleet maximum; values on circular-model
orbits and on 24 h SGP4 tracks; ln h^2 at the last three nodes; the lowest latitude with ln h^2 below -9.
Usage, from the top of the archive:
    uv run --locked python numerics/cylindrical/grid_sensitivity/cylindrical_grid_sensitivity.py <omm.json>"""
import math, sys
import numpy as np
from scipy.optimize import minimize
from numerics.cylindrical.scripts.orbit_model import load_fleet
from numerics.cylindrical.scripts import fleet_cylindrical as F

fleet = load_fleet(sys.argv[1])
print("step | cap | objective | model mean / max | SGP4 mean / max | ln h^2 at the last three nodes | lowest latitude with ln h^2 < -9")
for step in (0.25, 0.125, 0.0625):
    F.DPHI = math.radians(step); nodes, orbits = F.setup(fleet); wn = 1 / np.cos(nodes) ** 2
    for A in (None, 2.0):
        lo = np.full(len(nodes), -14.0) if A is None else np.log(wn / A ** 2)
        hi = np.full(len(nodes), 14.0) if A is None else np.log(wn * A ** 2)
        for mode in ("mean", "max"):
            P = 60.0
            def fun(g):
                sig, gr = F.sigmas_and_grads(g, orbits)
                if mode == "mean": return sig.mean(), np.mean(gr, axis=0)
                wts = sig ** (P - 1); nrm = (sig ** P).sum() ** (1 / P)
                return nrm, sum(wt * gg for wt, gg in zip(wts, gr)) / nrm ** (P - 1)
            best = None
            for st in (np.log(wn + 1.7), np.log(wn + 11.0)):
                x = minimize(fun, np.clip(st, lo, hi), jac=True, method="L-BFGS-B", bounds=list(zip(lo, hi)),
                             options=dict(maxiter=40000, maxfun=80000, ftol=1e-15, gtol=1e-10)).x
                s, _ = F.sigmas_and_grads(x, orbits, False); key = s.mean() if mode == "mean" else s.max()
                if best is None or key < best[0]: best = (key, x, s)
            _, g, s = best; t = F.sgp4_scores(fleet, nodes, g)
            low = np.degrees(nodes[g < -9]); lowtxt = f"{low.min():.4f}" if len(low) else "none"
            print(f"{step:6.4f} | {'none' if A is None else A} | {mode:4s} | {s.mean():.4f} / {s.max():.4f} | {t.mean():.4f} / {t.max():.4f} | "
                  + " ".join(f"{v:+.2f}" for v in g[-3:]) + f" | {lowtxt}", flush=True)
