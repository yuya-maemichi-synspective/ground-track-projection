"""Fleet optimum among cylindrical maps  x = lam, y = int h(phi) dphi.

For a circular orbit (a = cos i, q) the squared map speed at latitude phi is
    s^2 = (a w - q)^2 + h(phi)^2 (1 - a^2 w),   w = sec^2 phi,
the same on ascending and descending passes.  The dispersion of orbit j is the standard deviation of
ln s over a uniform argument of latitude.  Minimized here:
  (a) over the one-parameter family h^2 = w + kappa (closed form of uniform_speed_cylindrical.py),
  (b) over a free h on a latitude grid, piecewise linear in ln h^2, even in phi,
for the mean and for the maximum over the fleet.  The optimized maps are then scored on SGP4 tracks."""
from numerics import ROOT
import math, sys, json
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from numerics.cylindrical.scripts.orbit_model import load_fleet, q_ratio, sgp4_subpoints
from numerics.cylindrical.scripts.uniform_speed_cylindrical import sigma_closed, kappa_exact

NU = 6000                       # midpoint nodes in u on (0, pi/2)
DPHI = math.radians(0.25)       # spacing of the latitude grid of ln h^2

def setup(fleet):
    phimax = max(min(i, 180 - i) for _, i, _, _ in fleet)
    nodes = np.arange(0.0, math.radians(phimax) + DPHI, DPHI)
    u = (np.arange(NU) + 0.5) * (math.pi / 2 / NU)
    orbits = []
    for name, inc, n, rec in fleet:
        q = q_ratio(inc, n, float(rec["ECCENTRICITY"])); a = math.cos(math.radians(inc))
        sphi = math.sqrt(1 - a * a) * np.sin(u); phi = np.arcsin(sphi); w = 1 / (1 - sphi ** 2)
        Lterm = (a * w - q) ** 2; Pterm = 1 - a * a * w
        idx = np.minimum((phi / DPHI).astype(int), len(nodes) - 2); frac = phi / DPHI - idx
        orbits.append(dict(name=name, inc=inc, q=q, a=a, w=w, L=Lterm, P=Pterm, idx=idx, frac=frac))
    return nodes, orbits

def sigmas_and_grads(g, orbits, want_grad=True):
    sig = np.empty(len(orbits)); grads = []
    for j, o in enumerate(orbits):
        lnG = g[o["idx"]] * (1 - o["frac"]) + g[o["idx"] + 1] * o["frac"]
        GP = np.exp(lnG) * o["P"]; s2 = o["L"] + GP
        f = 0.5 * np.log(s2); m = f.mean(); var = ((f - m) ** 2).mean(); sig[j] = math.sqrt(var)
        if want_grad:
            df = 0.5 * GP / s2 * 2 * (f - m) / len(f)          # d var / d ln h^2(u)
            gv = np.zeros_like(g)
            np.add.at(gv, o["idx"], df * (1 - o["frac"])); np.add.at(gv, o["idx"] + 1, df * o["frac"])
            grads.append(gv / (2 * sig[j]))
    return sig, grads

def optimize(orbits, nodes, g0, mode):
    if mode == "mean":
        def fun(g):
            sig, gr = sigmas_and_grads(g, orbits); return sig.mean(), np.mean(gr, axis=0)
    else:
        P = 60.0
        def fun(g):
            sig, gr = sigmas_and_grads(g, orbits); wts = sig ** (P - 1); nrm = (sig ** P).sum() ** (1 / P)
            return nrm, sum(wt * gg for wt, gg in zip(wts, gr)) / nrm ** (P - 1)
    res = minimize(fun, g0, jac=True, method="L-BFGS-B", bounds=[(-14, 14)] * len(g0),
                   options=dict(maxiter=20000, maxfun=40000, ftol=1e-15, gtol=1e-10))
    return res.x

def sgp4_scores(fleet, nodes, g):
    """sigma_ls of each SGP4 track on the cylindrical map with ln h^2 = g on the nodes."""
    fine = np.linspace(0, nodes[-1], 20001)
    yp = np.exp(0.5 * np.interp(fine, nodes, g))
    ycum = np.concatenate([[0], np.cumsum((yp[1:] + yp[:-1]) / 2 * np.diff(fine))])
    out = []
    for name, inc, n, rec in fleet:
        t, phi, lam = sgp4_subpoints(rec)
        y = np.sign(phi) * np.interp(np.abs(phi), fine, ycum)
        s = np.hypot(np.diff(lam), np.diff(y)) / np.diff(t)
        out.append(float(np.std(np.log(s))))
    return np.array(out)

if __name__ == "__main__":
    fleet = load_fleet(sys.argv[1]); nodes, orbits = setup(fleet)
    incs = np.array([o["inc"] for o in orbits]); sso = incs > 90
    w_nodes = 1 / np.cos(nodes) ** 2

    def fam(kappa):
        return np.array([sigma_closed(o["inc"], o["q"], kappa) for o in orbits])
    print("one-parameter family h^2 = sec^2 + kappa (closed form)")
    print("  kappa     mean     max      SSO mean  mid mean")
    for kap in (0.0, 1.0, 1.6, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 60.0):
        s = fam(kap); print(f"  {kap:6.2f}  {s.mean():.4f}  {s.max():.4f}   {s[sso].mean():.4f}   {s[~sso].mean():.4f}")
    r1 = minimize_scalar(lambda k: fam(k).mean(), bounds=(0, 80), method="bounded", options=dict(xatol=1e-10))
    r2 = minimize_scalar(lambda k: fam(k).max(), bounds=(0, 80), method="bounded", options=dict(xatol=1e-10))
    for lab, r in (("min mean", r1), ("min max ", r2)):
        s = fam(r.x); print(f"  {lab}: kappa={r.x:.4f}  mean={s.mean():.4f} max={s.max():.4f} SSO={s[sso].mean():.4f} mid={s[~sso].mean():.4f}")
    # consistency of the grid evaluation with the closed form
    chk, _ = sigmas_and_grads(np.log(w_nodes + r1.x), orbits, False)
    print(f"  grid evaluation vs closed form at the family optimum: max abs diff {np.abs(chk - fam(r1.x)).max():.1e}")

    results = {}
    for mode, k0 in (("mean", r1.x), ("max", r2.x)):
        g = optimize(orbits, nodes, np.log(w_nodes + k0), mode)
        s, _ = sigmas_and_grads(g, orbits, False)
        print(f"free h, minimizing the {mode}: mean={s.mean():.4f} max={s.max():.4f} SSO={s[sso].mean():.4f} mid={s[~sso].mean():.4f}")
        t = sgp4_scores(fleet, nodes, g)
        print(f"   on SGP4 tracks (24 h):        mean={t.mean():.4f} max={t.max():.4f} SSO={t[sso].mean():.4f} mid={t[~sso].mean():.4f}")
        results[mode] = dict(nodes_deg=np.degrees(nodes).tolist(), lnG=g.tolist(), sigma=s.tolist(), sigma_sgp4=t.tolist())
    for lab, kap in (("family min mean", r1.x), ("family min max", r2.x), ("Mercator", 0.0)):
        t = sgp4_scores(fleet, nodes, np.log(w_nodes + kap))
        print(f"SGP4, {lab} (kappa={kap:.3f}): mean={t.mean():.4f} max={t.max():.4f} SSO={t[sso].mean():.4f} mid={t[~sso].mean():.4f}")
    json.dump(results, open(str(ROOT / "cylindrical/results/fleet_cylindrical.json"), "w"))
    print("one map per inclination group, family h^2 = sec^2 + kappa, kappa minimizing the group mean:")
    for lab, sel in (("SSO group", sso), ("38-50 deg group", ~sso)):
        rg = minimize_scalar(lambda k: fam(k)[sel].mean(), bounds=(0, 80), method="bounded", options=dict(xatol=1e-10))
        t = sgp4_scores(fleet, nodes, np.log(w_nodes + rg.x))[sel]
        print(f"  {lab}: kappa={rg.x:.4f}  model mean={fam(rg.x)[sel].mean():.4f} max={fam(rg.x)[sel].max():.4f}  SGP4 mean={t.mean():.4f} max={t.max():.4f}"
              f"  meridian/parallel scale at the equator {math.sqrt(1 + rg.x):.2f}")
    # shape of the optimized maps
    for mode in ("mean", "max"):
        g = np.array(results[mode]["lnG"])
        print(f"free h ({mode}): h / sec(phi)  [meridian scale over parallel scale] at 0,10,...,80 deg:")
        print("   " + " ".join(f"{math.exp(0.5*np.interp(math.radians(d), nodes, g))*math.cos(math.radians(d)):.3f}" for d in range(0, 81, 10)))
