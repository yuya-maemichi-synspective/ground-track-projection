"""Round 2: symmetric families, and configurations kept away from land."""
from numerics import ROOT
import numpy as np, json
from scipy.optimize import minimize
from numerics.conformal.opt4 import Problem, REF, describe, search, unit, to_A, from_A
from numerics.conformal.landdist import LandDistance
pb = Problem(str(ROOT / "conformal/fleet_2026-12-07.json")); ld = LandDistance()
def rotz(A, L): c, s = np.cos(np.deg2rad(L)), np.sin(np.deg2rad(L)); return A @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
def line(tag, A):
    r = pb.all(A); d = ld(A)
    return f"{tag:34s} " + " ".join(f"{k}={v:.3f}" for k, v in r.items()) + f"  land_min={d.min():4.1f}°  " + describe(A)

print("== two-ring family, rings at the latitudes +-phi0: (phi0,0) (phi0,180) (-phi0,90) (-phi0,270)   [0 = Peirce, 35.26 = Lee edge-up]")
two_ring = lambda p: unit(np.array([p, p, -p, -p]), np.array([0., 180., 90., 270.]))
print("  phi0   area  occ_mean occ_max")
for p in [0, 5, 10, 15, 20, 25, 30, 35.26, 45, 55, 65, 75]:
    A = two_ring(p); o = pb.occ_each(A); print(f"  {p:5.1f}  {pb.area(A):.3f}  {o.mean():.3f}    {o.max():.3f}", flush=True)

print("== family M(alpha,beta): (+alpha,0) (-alpha,0) (0,180-beta) (0,180+beta)   [54.74, 54.74 = regular tetrahedron]")
M = lambda a, b: unit(np.array([a, -a, 0., 0.]), np.array([0., 0., 180.-b, 180.+b]))
best = {}
for name in ["occ_mean", "occ_max"]:
    f = pb.objective(name); r = minimize(lambda x: f(M(x[0], x[1])), [55, 55], method="Nelder-Mead", options={"xatol": 0.05, "fatol": 1e-6})
    best[name] = r.x; print(f"  argmin {name}: alpha={r.x[0]:.1f} beta={r.x[1]:.1f}  value={r.fun:.3f}")
print("  alpha\\beta " + " ".join(f"{b:>6}" for b in [40, 50, 55, 60, 70, 90]) + "    (occ_mean)")
for a in [40, 50, 54.74, 60, 65, 70]:
    print(f"  {a:9.2f} " + " ".join(f"{pb.occ_each(M(a, b)).mean():6.3f}" for b in [40, 50, 55, 60, 70, 90]), flush=True)
a_s, b_s = best["occ_mean"]; Mstar = M(a_s, b_s)
print(line("M* (occ_mean optimum)", Mstar)); print(line("M regular tetrahedron", M(54.74, 54.74)))

print("== rotate about the Earth's axis to keep the four points away from land (occupancy objectives are unchanged)")
r1 = {k: [(e["value"], np.array(e["points"])) for e in v] for k, v in json.load(open(str(ROOT / "conformal/opt4_round1.json"))).items()}
for tag, A0 in [("M*", Mstar), ("free optimum occ_mean #1", r1["occ_mean"][0][1]), ("free optimum occ_max #1", r1["occ_max"][0][1]), ("Peirce", REF["Peirce"])]:
    Ls = np.arange(0, 360, 1.0); dmin = np.array([ld(rotz(A0, L)).min() for L in Ls]); j = dmin.argmax()
    print(line(f"{tag}, rotated {Ls[j]:.0f}°", rotz(A0, Ls[j])), flush=True)

print("== pure remoteness: four ocean points with the largest distance to land, pairwise separation >= 90°")
lat = np.arange(-88, 89, 2.0); lon = np.arange(-180, 180, 2.0); LAT, LON = np.meshgrid(lat, lon, indexing="ij"); G = unit(LAT, LON).reshape(-1, 3); dG = ld(G)
order = np.argsort(-dG); chosen = []
for j in order:
    if all(np.degrees(np.arccos(np.clip(G[j] @ G[c], -1, 1))) >= 90 for c in chosen): chosen.append(j)
    if len(chosen) == 4: break
Arem = G[chosen]; print(line("remote-4", Arem), "  land distances " + " ".join(f"{d:.1f}" for d in ld(Arem)))

print("== minimize occ_mean with every point at least d0 from land (penalty), scattered starts")
res = {}
prev = []   # the results under the stronger requirement satisfy the weaker one and are starts for it
for d0 in [12.0, 8.0]:
    f = pb.objective("occ_mean"); g = lambda A: f(A) + 0.05 * np.sum(np.maximum(0, d0 - ld(A)) / d0)
    out = search(g, n_starts=40, seed=int(d0), maxiter=500, extra_starts=[rotz(Mstar, L) for L in (0, 90, 180, 270)] + [Arem] + prev)
    out = [(fv, A) for fv, A in out if ld(A).min() >= d0 - 0.5]; res[d0] = out
    prev = [A for fv, A in out[:3]]
    for j, (fv, A) in enumerate(out[:2]): print(line(f"d0={d0:.0f}° #{j+1}", A), flush=True)
