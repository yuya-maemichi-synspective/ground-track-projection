"""Floating point: cylindrical maps x = lam, y = int h(phi) dphi under a cap R on the axis ratio of Tissot's
indicatrix, for report.md, section 8.3.

The parallel scale is sec(phi) and the meridian scale h, so the axis ratio is exp(|c| / 2) with
c = ln h^2 - ln sec^2(phi), and the cap is |c| <= 2 ln R. Here c is piecewise linear on a 0.25 deg grid of latitude
up to 82.75 deg and constant from there to the edge of the displayed band at 85 deg, so the cap holds at every
latitude of the band. The maximal angular deformation is omega = 2 arcsin((R - 1) / (R + 1)).

On a circular orbit (a = cos i, node drifting at the rate q relative to the Earth, mean motion 1) the squared speed
on the map is (a w - q)^2 + h^2 (1 - a^2 w), w = sec^2(phi), and the dispersion is the standard deviation of the
logarithm of the speed over a uniform argument of latitude.

1. For R = 1, 1.5, 2, 3: the map that minimizes the fleet mean and the map that minimizes the fleet maximum on
   circular orbits with the fleet's inclinations and node rates (L-BFGS-B with the analytic gradient; for the
   maximum a p-norm with p = 80, started from three maps and from the map for the mean). Each map is then scored on
   the 24 h tracks of tracks.sample_track (SGP4 through skyfield, sub-satellite points on WGS84): sigma_ls and the
   plain CV, which is CV_eps here since no track comes within 1 deg of a pole.
2. For one circular orbit alone, q = 0.0677, at eleven inclinations: the smallest dispersion under each cap, and the
   largest inclination at which the map y' = sqrt(sec^2 phi + kappa), kappa = sec^2 i - 2 q sec i, of constant speed
   satisfies the cap, sqrt(1 + kappa) <= R.
3. The axis ratio of Kavrayskiy VII, x = (3 lam / 2 pi) sqrt(pi^2 / 3 - phi^2), y = phi, on bands of latitude.
The maps of part 1 are written to cylindrical_axis_ratio_maps.json as c on the nodes.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/cylindrical_axis_ratio_check.py > numerics/conformal/checks/cylindrical_axis_ratio_check.log
"""
import json
from pathlib import Path

import numpy as np
from numerics.conformal.reeval import omm_sats
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq, minimize
from scipy.sparse import csr_matrix
from numerics.tracks import sample_track

ROOT = Path(__file__).resolve().parents[2]
FLEET = ROOT / "conformal" / "fleet_2026-12-07.json"
MU, RE, J2, WE = 398600.4418, 6378.137, 1.08263e-3, 7.2921159e-5
STEP = np.radians(0.25)
NODES = np.arange(332) * STEP  # 0 to 82.75 deg
BAND = 85.0
FINE = np.radians(np.linspace(0.0, BAND, 340001))
CAPS = (1.0, 1.5, 2.0, 3.0)
SWEEP = (0.5, 5.0, 15.0, 30.0, 38.0, 45.0, 55.0, 65.0, 75.0, 82.6, 97.5)
Q_SWEEP = 0.0677


class Orbit:
    """A circular orbit sampled at midpoints of the argument of latitude on a quarter revolution."""

    def __init__(self, inc_deg, q, n=6000):
        a = np.cos(np.radians(inc_deg)); u = (np.arange(n) + 0.5) * (np.pi / 2 / n)
        s = np.sqrt(1 - a * a) * np.sin(u); phi = np.arcsin(s)
        self.w = 1 / (1 - s * s); self.east = (a * self.w - q) ** 2; self.north = self.w * (1 - a * a * self.w)
        k = np.minimum((phi / STEP).astype(int), len(NODES) - 2); f = np.clip(phi / STEP - k, 0.0, 1.0)
        rows = np.repeat(np.arange(n), 2); cols = np.stack([k, k + 1], axis=1).ravel()
        self.hat = csr_matrix((np.stack([1 - f, f], axis=1).ravel(), (rows, cols)), shape=(n, len(NODES)))

    def sigma(self, c, gradient=False):
        gp = np.exp(self.hat @ c) * self.north; s2 = self.east + gp
        f = 0.5 * np.log(s2); d = f - f.mean(); sig = np.sqrt(np.mean(d * d))
        if not gradient:
            return sig
        return sig, self.hat.T @ (d * 0.5 * gp / s2) / (len(f) * max(sig, 1e-300))


def objective(c, orbits, p):
    sg = [o.sigma(c, True) for o in orbits]; s = np.array([x[0] for x in sg]); g = np.array([x[1] for x in sg])
    if p is None:
        return s.mean(), g.mean(axis=0)
    top = s.max(); r = (s / top) ** p; norm = top * r.sum() ** (1 / p)
    return norm, (r / (s / top) * (r.sum() ** (1 / p - 1))) @ g


def best(orbits, cap, p, starts):
    bound = 2 * np.log(cap); found = None
    if bound == 0:
        return np.zeros(len(NODES))
    for start in starts:
        res = minimize(objective, np.clip(start, -bound, bound), args=(orbits, p), jac=True, method="L-BFGS-B",
                       bounds=[(-bound, bound)] * len(NODES), options={"maxiter": 20000, "maxfun": 40000, "ftol": 1e-15, "gtol": 1e-10})
        s = np.array([o.sigma(res.x) for o in orbits]); key = s.mean() if p is None else s.max()
        if found is None or key < found[0]:
            found = (key, res.x)
    return found[1]


def ordinate(c):
    """y on FINE for the map with the values c on NODES, c constant above the last node."""
    ln_g = np.interp(FINE, NODES, c) - 2 * np.log(np.cos(FINE))
    return cumulative_trapezoid(np.exp(0.5 * ln_g), FINE, initial=0.0), np.abs(np.interp(FINE, NODES, c)).max()


def speeds(lat, lon, t, y_fine):
    y = np.sign(lat) * np.interp(np.abs(lat), FINE, y_fine)
    return np.hypot(np.diff(np.unwrap(lon)), np.diff(y)) / np.diff(t)


def kappa_start(kappa):
    w = 1 / np.cos(NODES) ** 2
    return np.log((w + kappa) / w)


def row(values, sso):
    v = np.array(values)
    return f"{v.mean():.4f} / {v.max():.4f} / {v[sso].mean():.4f} / {v[~sso].mean():.4f}"


if __name__ == "__main__":
    with open(FLEET) as file:
        records = json.load(file)
    inc = np.array([r["INCLINATION"] for r in records]); sso = inc > 90
    n = np.array([r["MEAN_MOTION"] for r in records]) * 2 * np.pi / 86400
    q = (WE + 1.5 * J2 * (RE / (MU / n**2) ** (1 / 3)) ** 2 * n * np.cos(np.radians(inc))) / n
    orbits = [Orbit(i, x) for i, x in zip(inc, q)]
    tracks = [sample_track(s, 24 * 3600, 10.0) for s in omm_sats(str(FLEET))]
    geo = [(np.radians(tr.lat_deg), np.radians(tr.lon_deg), tr.t_sec) for tr in tracks]
    starts = [np.zeros(len(NODES)), kappa_start(1.7), kappa_start(11.0)]
    maps = {"nodes_deg": np.degrees(NODES).round(6).tolist(), "band_deg": BAND}

    print("1. fleet: mean / max / SSO group / 38-50 group")
    for cap in CAPS:
        omega = np.degrees(2 * np.arcsin((cap - 1) / (cap + 1)))
        c_mean = best(orbits, cap, None, starts); c_max = best(orbits, cap, 80.0, starts + [c_mean])
        for name, c in (("mean", c_mean), ("max ", c_max)):
            y, top = ordinate(c); sp = [speeds(*g, y) for g in geo]
            model = [o.sigma(c) for o in orbits]
            print(f"   axis ratio <= {cap:3.1f} (omega <= {omega:4.1f} deg), chosen for the {name}: attained {np.exp(top / 2):.3f},"
                  f" c at the equator {c[0]:+.3f}")
            print(f"      circular orbits  {row(model, sso)}")
            print(f"      tracks, sigma_ls {row([np.std(np.log(s)) for s in sp], sso)}")
            print(f"      tracks, CV       {row([s.std() / s.mean() for s in sp], sso)}", flush=True)
            maps[f"{cap}/{name.strip()}"] = c.tolist()
    with open(Path(__file__).with_name("cylindrical_axis_ratio_maps.json"), "w") as file:
        json.dump(maps, file)

    print(f"2. one circular orbit alone, q = {Q_SWEEP}; inclinations " + " ".join(str(i) for i in SWEEP))
    kappa = lambda i: 1 / np.cos(np.radians(i)) ** 2 - 2 * Q_SWEEP / np.cos(np.radians(i))
    for cap in CAPS:
        out = []
        for i in SWEEP:
            o = Orbit(i, Q_SWEEP)
            c = best([o], cap, None, [np.zeros(len(NODES)), kappa_start(min(kappa(i), cap * cap - 1)), kappa_start(cap * cap - 1)])
            out.append(o.sigma(c))
        print(f"   axis ratio <= {cap:3.1f}: " + " ".join(f"{v:.3f}" for v in out), flush=True)
    for cap in CAPS[1:]:
        print(f"   the map of constant speed satisfies the cap {cap} up to the inclination "
              f"{brentq(lambda i, cap=cap: np.sqrt(1 + kappa(i)) - cap, 1.0, 89.0):.2f} deg")

    print("3. Kavrayskiy VII, largest axis ratio on a band of latitude, all longitudes")
    for band in (60.0, 82.61, 85.0):
        p, lam = np.meshgrid(np.radians(np.linspace(0, band, 3401)), np.radians(np.linspace(0, 180, 721)), indexing="ij")
        r = np.sqrt(np.pi**2 / 3 - p * p); east = 1.5 / np.pi * r / np.cos(p); skew = -1.5 / np.pi * lam * p / r
        tr = east**2 + skew**2 + 1; det = east**2
        big = np.sqrt((tr + np.sqrt(tr * tr - 4 * det)) / 2)
        print(f"   up to {band} deg: {(big * big / np.sqrt(det)).max():.2f}; at the equator {(big * big / np.sqrt(det))[0, 0]:.3f}")
