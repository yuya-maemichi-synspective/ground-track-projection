"""Global search over four-cone-point configurations with the log-speed dispersion as objective.

ln k(P) = -(1/4) sum_i ln(2 - 2 P.A_i) + const      (closed form, rotation invariant)

Objectives (all are standard deviations of ln k, differing in the weight):
  area        uniform over the sphere
  occ_mean    mean over satellites of the dispersion under each satellite's occupancy density
  occ_max     max over satellites of the same
  trk_mean    mean over satellites of the dispersion along 24 h of the actual track
  trk_max     max over satellites of the same
Occupancy density of a circular orbit of inclination i: argument of latitude u uniform in time,
lat = asin(sin i sin u), longitude uniform (the long-run limit of any non-repeating track).
"""
import json, sys, numpy as np
from scipy.optimize import minimize

def unit(lat_deg, lon_deg):
    la, lo = np.deg2rad(lat_deg), np.deg2rad(lon_deg)
    return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)

def lnk(P, A):
    return -0.25 * np.log(np.maximum(2.0 - 2.0 * (P @ A.T), 1e-300)).sum(-1)

def wstd(x, w=None):
    m = np.average(x, weights=w); return float(np.sqrt(np.average((x - m) ** 2, weights=w)))

# --- weights
def area_grid(n_lat=90, n_lon=180):
    lat = (np.arange(n_lat)+0.5)*180/n_lat-90; lon = (np.arange(n_lon)+0.5)*360/n_lon-180
    LAT, LON = np.meshgrid(lat, lon, indexing="ij"); return unit(LAT, LON).reshape(-1, 3), np.cos(np.deg2rad(LAT)).ravel()

def occupancy_points(inc_deg, n_u=96, n_lon=96):
    u = (np.arange(n_u)+0.5)*2*np.pi/n_u; i = np.deg2rad(min(inc_deg, 180-inc_deg))
    lat = np.rad2deg(np.arcsin(np.sin(i)*np.sin(u))); lon = (np.arange(n_lon)+0.5)*360/n_lon-180
    LAT, LON = np.meshgrid(lat, lon, indexing="ij"); return unit(LAT, LON).reshape(-1, 3)

class Problem:
    def __init__(self, omm_path, with_tracks=True):
        self.fleet = json.load(open(omm_path)); self.incs = [f["INCLINATION"] for f in self.fleet]
        self.G, self.W = area_grid()
        self.occ = [occupancy_points(i) for i in self.incs]
        self.trk = None
        if with_tracks:
            from numerics.conformal.cone4 import fleet_samples
            self.trk = [P for _, _, P in fleet_samples(omm_path, hours=24, dt=60)]
    def area(self, A): return wstd(lnk(self.G, A), self.W)
    def occ_each(self, A): return np.array([wstd(lnk(P, A)) for P in self.occ])
    def trk_each(self, A): return np.array([wstd(lnk(P, A)) for P in self.trk])
    def all(self, A):
        o = self.occ_each(A); r = {"area": self.area(A), "occ_mean": o.mean(), "occ_max": o.max()}
        if self.trk is not None: t = self.trk_each(A); r.update(trk_mean=t.mean(), trk_max=t.max())
        return r
    def objective(self, name):
        return {"area": self.area, "occ_mean": lambda A: self.occ_each(A).mean(), "occ_max": lambda A: self.occ_each(A).max(),
                "trk_mean": lambda A: self.trk_each(A).mean(), "trk_max": lambda A: self.trk_each(A).max()}[name]

# --- parameterization: x = (z_1..z_4, lon_1..lon_4), z = sin(lat)
def to_A(x): z = np.clip(x[:4], -1, 1); r = np.sqrt(1 - z**2); return np.stack([r*np.cos(x[4:]), r*np.sin(x[4:]), z], -1)
def from_A(A): return np.concatenate([A[:, 2], np.arctan2(A[:, 1], A[:, 0])])
def random_config(rng): v = rng.normal(size=(4, 3)); return v / np.linalg.norm(v, axis=1, keepdims=True)

def describe(A):
    lat = np.rad2deg(np.arcsin(np.clip(A[:, 2], -1, 1))); lon = np.rad2deg(np.arctan2(A[:, 1], A[:, 0]))
    o = np.argsort(-lat); ang = np.rad2deg(np.arccos(np.clip(A @ A.T, -1, 1)))[np.triu_indices(4, 1)]
    return "lat/lon " + " ".join(f"({lat[j]:+.0f},{lon[j]:+.0f})" for j in o) + " | seps " + " ".join(f"{s:.0f}" for s in sorted(ang))

REF = {"Peirce": unit(np.zeros(4), np.array([0., 90., 180., 270.])),
       "Lee edge-up": unit(np.array([35.264, 35.264, -35.264, -35.264]), np.array([0., 180., 90., 270.])),
       "Lee vertex-up": unit(np.array([90., -19.471, -19.471, -19.471]), np.array([0., 0., 120., 240.]))}

def search(f, n_starts, seed, maxiter=600, extra_starts=(), refine=6):
    """Nelder-Mead from the given starts and from n_starts random configurations, sorted by value.
    A run from a start stops after maxiter iterations, which is before convergence for most starts. The best `refine`
    results are therefore continued: Nelder-Mead is restarted from its own result until a restart lowers the value by
    less than 1e-9. Without this the best value returned depends on the seed in the third decimal."""
    rng = np.random.default_rng(seed); out = []
    for A0 in list(extra_starts) + [random_config(rng) for _ in range(n_starts)]:
        r = minimize(lambda x: f(to_A(x)), from_A(A0), method="Nelder-Mead", options={"maxiter": maxiter, "xatol": 1e-4, "fatol": 1e-6})
        out.append((r.fun, to_A(r.x)))
    out.sort(key=lambda t: t[0])
    for j in range(min(refine, len(out))):
        v, A = out[j]; x = from_A(A)
        for _ in range(12):
            r = minimize(lambda y: f(to_A(y)), x, method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-7, "fatol": 1e-10})
            gain = v - r.fun
            if r.fun < v: v, x = r.fun, r.x
            if gain < 1e-9: break
        out[j] = (v, to_A(x))
    out.sort(key=lambda t: t[0]); return out
