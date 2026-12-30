"""Re-evaluation with the log-speed dispersion as the main metric.

Main metric      sigma_ls = std(ln s_k), s_k = apparent speed of the drawn point over step k. No exclusion.
Secondary metric CV(s) over the steps whose midpoint lies farther than EPS from every singular point of the map.

Apparent speed is computed as  s_k = (local linear scale along the step) * (ground arc length of the step) / dt,
evaluated at the step's midpoint, so steps that cross a cut of the map need no special handling:
  conformal maps      scale = k(midpoint)                    (closed form or numerical Jacobian)
  Kavrayskiy VII      scale = |J . T|, T the unit tangent of the step's great circle at the midpoint,
                      from the analytic Jacobian J           (x = 1.5 lam g(phi), y = phi)
"""
import json, sys, numpy as np, pyproj
from sgp4.api import Satrec
from sgp4 import omm
from skyfield.api import EarthSatellite
from numerics.tracks import TS, satellite_from_elements, sample_track
from numerics.conformal.cone4 import unit, scale, PEIRCE, LEE_EDGE, LEE_VERTEX

EPS_DEG = 1.0
POLES = unit(np.array([90.0, -90.0]), np.array([0.0, 0.0]))

def midpoints(lat, lon):
    P = unit(lat, lon); M = P[:-1] + P[1:]; M /= np.linalg.norm(M, axis=1, keepdims=True)
    arc = 2 * np.arcsin(np.clip(np.linalg.norm(P[1:] - P[:-1], axis=1) / 2, 0, 1))
    return P, M, arc

def k_numeric(proj, M, h=1e-4):
    lat = np.rad2deg(np.arcsin(M[:, 2])); lon = np.rad2deg(np.arctan2(M[:, 1], M[:, 0]))
    lat = np.clip(lat, -89.9, 89.9 - h)
    x0, y0 = proj(lon, lat); x1, y1 = proj(lon, lat + h)
    return np.hypot(np.asarray(x1) - x0, np.asarray(y1) - y0) / np.deg2rad(h)

def speed_kavrayskiy(lat, lon, dt):
    P, M, arc = midpoints(lat, lon); T = P[1:] - P[:-1]; T /= np.linalg.norm(T, axis=1, keepdims=True)   # the chord has the direction of the tangent
    r = np.hypot(M[:, 0], M[:, 1]); pm = np.arctan2(M[:, 2], r); lm = np.arctan2(M[:, 1], M[:, 0])
    dlam = (M[:, 0] * T[:, 1] - M[:, 1] * T[:, 0]) / r ** 2; dphi = r * T[:, 2] - M[:, 2] * (M[:, 0] * T[:, 0] + M[:, 1] * T[:, 1]) / r
    g = np.sqrt(1 / 3 - (pm / np.pi) ** 2); gp = -(pm / np.pi ** 2) / g
    dx = 1.5 * (g * dlam + lm * gp * dphi); dy = dphi
    return np.hypot(dx, dy) * arc / dt

AUG = pyproj.Proj("+proj=august +R=1"); LAG = pyproj.Proj("+proj=lagrng +R=1")
# name -> (speed function, singular points or None)
def conformal(kfun, sing):
    def f(lat, lon, dt):
        P, M, arc = midpoints(lat, lon); return kfun(M) * arc / dt, M
    return f, sing
PROJS = {
    "Peirce":         conformal(lambda M: scale(M, PEIRCE), PEIRCE),
    "Lee edge-up":    conformal(lambda M: scale(M, LEE_EDGE), LEE_EDGE),
    "Lee vertex-up":  conformal(lambda M: scale(M, LEE_VERTEX), LEE_VERTEX),
    "Mercator":       conformal(lambda M: 1 / np.sqrt(np.maximum(1 - M[:, 2] ** 2, 1e-12)), POLES),
    "August":         conformal(lambda M: k_numeric(AUG, M), None),
    "Lagrange":       conformal(lambda M: k_numeric(LAG, M), POLES),
    "Kavrayskiy VII": ((lambda lat, lon, dt: (speed_kavrayskiy(lat, lon, dt), midpoints(lat, lon)[1])), POLES),   # the map draws each pole as a line, and its scale in the direction of a parallel is unbounded there
}

def metrics(name, lat, lon, dt):
    f, sing = PROJS[name]; s, M = f(lat, lon, dt); s = s[np.isfinite(s) & (s > 0)] if sing is None else s
    sig = float(np.std(np.log(s[np.isfinite(s) & (s > 0)])))
    if sing is not None:
        d = np.rad2deg(np.arccos(np.clip((M[:, None, :] * sing).sum(-1).max(-1), -1, 1))); keep = d > EPS_DEG
    else: keep = np.ones(len(s), bool)
    sk = s[keep]; sk = sk[np.isfinite(sk)]
    return sig, float(sk.std() / sk.mean()), float(1 - keep.mean())

def omm_sats(path):
    out = []
    for f in json.load(open(path)):
        rec = Satrec(); omm.initialize(rec, {k: str(v) for k, v in f.items()})
        es = EarthSatellite.from_satrec(rec, TS); es.name = f["OBJECT_NAME"]; out.append(es)
    return out

if __name__ == "__main__":
    mode = sys.argv[1]; names = list(PROJS); DT = 10.0
    if mode == "sweep":
        spread = []
        print("| i [°] | " + " | ".join(names) + " |"); print("|---|" + "---|" * len(names))
        for inc in [0, 2, 5, 15, 30, 45, 55, 65, 75, 82.6, 87, 90, 97.4]:
            res = {n: [] for n in names}
            for raan in range(0, 360, 60):
                tr = sample_track(satellite_from_elements("s", 500, inc, raan), 24 * 3600, DT)
                for n in names: res[n].append(metrics(n, tr.lat_deg, tr.lon_deg, DT)[:2])
            print(f"| {inc} | " + " | ".join(f"{np.mean([r[0] for r in res[n]]):.3f} / {np.mean([r[1] for r in res[n]]):.3f}" for n in names) + " |", flush=True)
            spread.append((inc, {n: (np.std([r[0] for r in res[n]]), np.std([r[1] for r in res[n]])) for n in names}))
        print("\nmax std over RAAN, per projection (sigma_ls / CV_eps), inclinations >= 15:")
        for n in names: print(f"  {n}: {max(sp[n][0] for i_, sp in spread if i_ >= 15):.4f} / {max(sp[n][1] for i_, sp in spread if i_ >= 15):.4f}")
    elif mode == "fleet":
        rows = []
        for s in omm_sats(sys.argv[2]):
            tr = sample_track(s, 24 * 3600, DT); rows.append((s.name, tr.inclination_deg, {n: metrics(n, tr.lat_deg, tr.lon_deg, DT) for n in names}))
        print("| satellite | i [°] | " + " | ".join(names) + " |"); print("|---|---|" + "---|" * len(names))
        for nm, inc, m in sorted(rows, key=lambda r: -r[1]): print(f"| {nm} | {inc:.1f} | " + " | ".join(f"{m[n][0]:.3f} / {m[n][1]:.3f}" for n in names) + " |")
        def agg(sel, label, fn=np.mean): print(f"| **{label}** | | " + " | ".join(f"**{fn([m[n][0] for _,_,m in sel]):.3f} / {fn([m[n][1] for _,_,m in sel]):.3f}**" for n in names) + " |")
        agg(rows, "mean, all"); agg([r for r in rows if r[1] > 90], "mean, SSO group"); agg([r for r in rows if r[1] < 90], "mean, mid-inclination group"); agg(rows, "max over fleet", np.max)
    elif mode == "stability":
        print("sampling-step dependence, i = 45 and 82.6 (RAAN 0): sigma_ls / CV_eps / raw CV")
        for inc in [45, 82.6]:
            for dt in [30.0, 10.0, 2.0, 1.0]:
                tr = sample_track(satellite_from_elements("s", 500, inc, 0), 24 * 3600, dt)
                f, _ = PROJS["Peirce"]; s, _ = f(tr.lat_deg, tr.lon_deg, dt); sig, cve, ex = metrics("Peirce", tr.lat_deg, tr.lon_deg, dt)
                print(f"  i={inc:5} dt={dt:4.0f}s  Peirce sigma_ls={sig:.3f}  CV_eps={cve:.3f} (excluded {100*ex:.2f}%)  raw CV={s.std()/s.mean():.3f}", flush=True)
