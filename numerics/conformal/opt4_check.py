"""Checks on the configurations found by the four-cone-point search (opt4_round1.py, opt4_round2.py).

1. Fleet metrics with the track pipeline of reeval.py (SGP4, 24 h, 10 s steps, arc-length speed).
2. Dispersion of ln k by inclination under the occupancy measure (720 x 2880 quadrature; 360000 longitudes at i = 0).
3. The regular member of family M is the Lee edge-up tetrahedron tilted 45 degrees about an equatorial
   two-fold axis, up to a rotation about the Earth's axis.
4. Distance from each cone point to the nearest land.
5. Ground-speed term: ln s = ln k + ln v along the SGP4 tracks.
6. Fleet aggregation under the track measure: mean and max of per-satellite dispersion, and the dispersion
   under the pooled (mixture) measure.
7. Closest approach of a track sample to a cone point.
8. Equatorial orbit on Peirce: closed form pi / (4 sqrt 3), quadrature convergence, and a sample placed exactly
   on a cone point.
9. Quadrature resolution of the fleet occupancy objectives (96 x 96 as used by the search, against 720 x 1440).

Family M(alpha, beta): cone points at (+alpha, 0), (-alpha, 0), (0, 180 - beta), (0, 180 + beta) in (lat, lon).
"""
from numerics import ROOT
import json, sys, numpy as np
sys.argv = [sys.argv[0], "none"]
from numerics.conformal.opt4 import REF, unit, lnk, wstd, occupancy_points
from numerics.conformal.reeval import omm_sats, midpoints, EPS_DEG
from numerics.conformal.cone4 import scale
from numerics.tracks import sample_track
from numerics.conformal.landdist import LandDistance

def rotz(A, L):
    c, s = np.cos(np.deg2rad(L)), np.sin(np.deg2rad(L)); return A @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
M = lambda a, b: unit(np.array([a, -a, 0., 0.]), np.array([0., 0., 180. - b, 180. + b]))
TET = float(np.rad2deg(np.arctan(np.sqrt(2))))            # 54.7356
ROT = 328.0                                                 # rotation about the Earth's axis that maximizes distance to land for M*
CFG = {"Peirce": REF["Peirce"], "Lee edge-up": REF["Lee edge-up"], "Lee vertex-up": REF["Lee vertex-up"],
       "M* = M(58.6, 56.6)": rotz(M(58.6, 56.6), ROT), "M regular = M(54.74, 54.74)": rotz(M(TET, TET), ROT)}
FLEET = str(ROOT / "conformal/fleet_2026-12-07.json")

sats = omm_sats(FLEET); trs = [sample_track(s, 24 * 3600, 10.0) for s in sats]
mids = [midpoints(tr.lat_deg, tr.lon_deg) for tr in trs]
lnv = [np.log(arc / 10.0) for _, _, arc in mids]
stat = {}
print("1. fleet, track pipeline: sigma_ls mean / max ; CV_eps mean / max")
for n, A in CFG.items():
    sig, sigk, cve, corr, near, pool = [], [], [], [], [], []
    for (P, Mid, arc), lv in zip(mids, lnv):
        lk = np.log(scale(Mid, A)); s = np.exp(lk + lv)
        d = np.rad2deg(np.arccos(np.clip((Mid[:, None, :] * A).sum(-1).max(-1), -1, 1)))
        sig.append(np.std(lk + lv)); sigk.append(lk.std()); corr.append(np.corrcoef(lk, lv)[0, 1]); near.append(d.min()); pool.append(lk)
        sk = s[d > EPS_DEG]; cve.append(sk.std() / sk.mean())
    stat[n] = dict(sig=np.array(sig), sigk=np.array(sigk), corr=np.array(corr), near=min(near), mix=np.concatenate(pool).std())
    grp = lambda v, f: np.mean([x for x, tr in zip(v, trs) if f(tr.inclination_deg)])
    print(f"   {n:28s} {np.mean(sig):.3f} / {np.max(sig):.3f} ; {np.mean(cve):.3f} / {np.max(cve):.3f}"
          f"   sigma_ls SSO group {grp(sig, lambda i: i > 90):.3f}, mid-inclination group {grp(sig, lambda i: i < 90):.3f}", flush=True)

def occ_sigma(inc, A):
    if inc == 0:
        lon = (np.arange(360000) + 0.5) * 0.001; return wstd(lnk(unit(np.zeros(lon.size), lon), A))
    return wstd(lnk(occupancy_points(inc, 720, 2880), A))
print("\n2. dispersion of ln k by inclination, occupancy measure")
print("   i [deg]  " + "  ".join(f"{n[:13]:>13}" for n in CFG))
for inc in [0, 5, 15, 30, 38, 45, 50, 55, 65, 75, 82.6, 90]:
    print(f"   {inc:7}  " + "  ".join(f"{occ_sigma(inc, A):13.3f}" for A in CFG.values()), flush=True)

print("\n3. tilted Lee edge-up against M regular")
A = REF["Lee edge-up"]
c, s = np.cos(np.deg2rad(-45)), np.sin(np.deg2rad(-45)); Rz = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
c, s = np.cos(np.deg2rad(45)), np.sin(np.deg2rad(45)); Rx = np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
B = rotz(A @ Rz.T @ Rx.T, 180.0)
d = np.rad2deg(np.arccos(np.clip(B @ M(TET, TET).T, -1, 1))).min(axis=1)
print(f"   largest distance from a tilted-Lee vertex to the nearest M-regular point: {d.max():.6f} deg")

print("\n4. distance to the nearest land (Natural Earth 110m), degrees")
ld = LandDistance()
for n, A in CFG.items(): print(f"   {n:28s} " + " ".join(f"{x:5.1f}" for x in ld(A)))

print("\n5. ground-speed term along the tracks: ln s = ln k + ln v")
sv = np.array([lv.std() for lv in lnv]); print(f"   std(ln v) per satellite: min {sv.min():.4f}  max {sv.max():.4f}")
for n, st in stat.items():
    dd = st["sig"] - st["sigk"]
    print(f"   {n:28s} sigma(ln s) - sigma(ln k): {dd.min():+.4f} .. {dd.max():+.4f}   corr(ln k, ln v): {st['corr'].min():+.2f} .. {st['corr'].max():+.2f}"
          f"   fleet mean {st['sigk'].mean():.4f} -> {st['sig'].mean():.4f}   fleet max {st['sigk'].max():.4f} -> {st['sig'].max():.4f}")

print("\n6. fleet aggregation, track measure, dispersion of ln k: mean of per-satellite values / max / pooled (mixture) measure")
for n, st in stat.items(): print(f"   {n:28s} {st['sigk'].mean():.4f} / {st['sigk'].max():.4f} / {st['mix']:.4f}")

print("\n7. closest approach of a track sample (step midpoint) to a cone point, degrees")
for n, st in stat.items(): print(f"   {n:28s} {st['near']:.4f}")

print("\n8. equatorial orbit on Peirce: ln k = -(1/2) ln|2 sin 2 lam|, dispersion pi / (4 sqrt 3) =", f"{np.pi / (4 * np.sqrt(3)):.4f}")
for m in [360, 3600, 36000, 360000]:
    lon = (np.arange(m) + 0.5) * 360 / m; print(f"   {m:6d} longitudes, none on a cone point: {wstd(lnk(unit(np.zeros(m), lon), REF['Peirce'])):.4f}")
lon = (np.arange(90) + 0.5) * 4.0; print(f"   90 longitudes, one at 90 deg exactly (argument of the logarithm floored at 1e-300): {wstd(lnk(unit(np.zeros(90), lon), REF['Peirce'])):.2f}")

print("\n9. fleet occupancy objectives, quadrature 96 x 96 -> 720 x 1440: mean ; max")
incs = [f["INCLINATION"] for f in json.load(open(FLEET))]
for n, A in CFG.items():
    c = [wstd(lnk(occupancy_points(i), A)) for i in incs]; f = [wstd(lnk(occupancy_points(i, 720, 1440), A)) for i in incs]
    print(f"   {n:28s} {np.mean(c):.4f} -> {np.mean(f):.4f} ; {np.max(c):.4f} -> {np.max(f):.4f}", flush=True)
