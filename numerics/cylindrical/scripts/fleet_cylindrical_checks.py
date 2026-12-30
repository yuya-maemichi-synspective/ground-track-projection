"""(a) Profile of the optimized h near the turning latitude of the SSO group.
(b) Restarts of the free-h optimization from other members of the family.
(c) Cost of a floor on the meridian scale:  h >= r * sec(phi)  (parallel scale is sec(phi)).
(d) Dropping flatness: for a metric E(phi) dlam^2 + G(phi) dphi^2 the squared speed is
    E (a w - q)^2 + G (1 - a^2 w).  E = cos^2 phi, G = 1 - q^2 cos^2 phi makes it (1 - q a)^2 for every
    inclination at once, so the relaxation has the value zero and gives no lower bound for flat maps."""
from numerics import ROOT
import math, sys, json
import numpy as np
from scipy.optimize import minimize
from numerics.cylindrical.scripts.orbit_model import load_fleet
from numerics.cylindrical.scripts import fleet_cylindrical as A

fleet = load_fleet(sys.argv[1]); nodes, orbits = A.setup(fleet)
incs = np.array([o["inc"] for o in orbits]); sso = incs > 90
wn = 1 / np.cos(nodes) ** 2
res = json.load(open(str(ROOT / "cylindrical/results/fleet_cylindrical.json")))

print("(a) h/sec(phi) of the free-h optima at high latitude")
for mode in ("mean", "max"):
    g = np.array(res[mode]["lnG"])
    print(f"  {mode}: " + " ".join(f"{d}:{math.exp(0.5*np.interp(math.radians(d), nodes, g))*math.cos(math.radians(d)):.3f}" for d in (50, 55, 60, 65, 70, 72, 74, 76, 78, 80, 82)))
    first = np.degrees(nodes[np.argmax(g < -13.9)]) if (g < -13.9).any() else None
    print(f"     lowest latitude at which ln h^2 is at its lower bound: {first}")

print("(b) restarts")
for mode in ("mean", "max"):
    vals = []
    for k0 in (0.5, 2.0, 6.0, 15.0, 40.0):
        g = A.optimize(orbits, nodes, np.log(wn + k0), mode); s, _ = A.sigmas_and_grads(g, orbits, False)
        vals.append((s.mean(), s.max()))
    print(f"  {mode}: " + "  ".join(f"{m:.4f}/{x:.4f}" for m, x in vals))

def optimize_floor(mode, r, g0):
    lo = np.log(r * r * wn)
    P = 60.0
    def fun(g):
        sig, gr = A.sigmas_and_grads(g, orbits)
        if mode == "mean": return sig.mean(), np.mean(gr, axis=0)
        wts = sig ** (P - 1); nrm = (sig ** P).sum() ** (1 / P)
        return nrm, sum(wt * gg for wt, gg in zip(wts, gr)) / nrm ** (P - 1)
    x = minimize(fun, np.maximum(g0, lo), jac=True, method="L-BFGS-B", bounds=list(zip(lo, [14] * len(lo))),
                 options=dict(maxiter=20000, maxfun=40000, ftol=1e-15, gtol=1e-10)).x
    s, _ = A.sigmas_and_grads(x, orbits, False); return s
print("(c) floor h >= r sec(phi): mean / max / SSO / mid")
for mode in ("mean", "max"):
    g0 = np.array(res[mode]["lnG"])
    for r in (0.25, 0.5, 1.0):
        s = optimize_floor(mode, r, g0)
        print(f"  minimize {mode}, r={r}: {s.mean():.4f} / {s.max():.4f} / {s[sso].mean():.4f} / {s[~sso].mean():.4f}")

print("(d) the metric  cos^2(phi) dlam^2 + (1 - q^2 cos^2 phi) dphi^2  (an oblate spheroid of axis ratio sqrt(1 - q^2)):")
print("    speed of a circular orbit of inclination i is 1 - q cos i at every point; min and max of the speed over one orbit")
q = 0.0677
for inc in (20.0, 45.0, 82.0, 97.5, 140.0):
    a = math.cos(math.radians(inc)); u = np.linspace(0, 2 * math.pi, 20001)
    c2 = 1 - (1 - a * a) * np.sin(u) ** 2; w = 1 / c2
    s2 = c2 * (a * w - q) ** 2 + (1 - q * q * c2) * (1 - a * a * w)
    print(f"    i={inc:6.1f}: [{math.sqrt(s2.min()):.12f}, {math.sqrt(s2.max()):.12f}]   1 - q cos i = {1 - q * a:.12f}")
