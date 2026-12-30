"""Floating point: the cylindrical maps x = lam, y = int h(phi) dphi of report.md, sections 8.1 and 7.1, scored
with the track pipeline of the archive (tracks.sample_track: SGP4 through skyfield, sub-satellite points on WGS84),
which shares no code with numerics/cylindrical/.

1. Circular model, coded here: argument of latitude uniform, sin(phi) = sin(i) sin(u), node drifting at the rate q
   relative to the Earth. The track is stepped in time and its speed taken by differences on the map with
   y' = sqrt(sec^2 phi + kappa), kappa = sec^2 i - 2 q sec i, y by cumulative quadrature on a grid of 0.00025 deg.
2. One kappa for each inclination group, minimizing the mean dispersion on the circular model, and the same maps on
   the 24 h tracks of the fleet.
3. The two stored maps of numerics/cylindrical/results/fleet_cylindrical.json on the 24 h tracks: sigma_ls and the plain
   CV, by group; the ratio h / sec(phi) at the equator; the lowest node where ln h^2 is below -10, its largest value from
   there to the last node but one, and its value at the last node; the search has the lower bound -14.
4. Mercator on the same tracks, for comparison with the table of report.md, section 7.1.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/cylindrical_fleet_check.py > numerics/conformal/checks/cylindrical_fleet_check.log
"""
import json
from pathlib import Path

import numpy as np
from numerics.conformal.reeval import omm_sats
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import minimize_scalar

from numerics.tracks import sample_track

ROOT = Path(__file__).resolve().parents[2]
FLEET = ROOT / "conformal" / "fleet_2026-12-07.json"
MAPS = ROOT / "cylindrical" / "results" / "fleet_cylindrical.json"
MU, RE, J2, WE = 398600.4418, 6378.137, 1.08263e-3, 7.2921159e-5
FINE = np.radians(np.linspace(0.0, 89.0, 356001))


def ordinate(root_g):
    """y(phi) on FINE for y' = root_g(phi), odd in phi."""
    return cumulative_trapezoid(root_g(FINE), FINE, initial=0.0)


def on_map(lat, lon, t, y_fine):
    """speeds of a track on the map x = lon, y = y(lat)"""
    y = np.sign(lat) * np.interp(np.abs(lat), FINE, y_fine)
    return np.hypot(np.diff(np.unwrap(lon)), np.diff(y)) / np.diff(t)


def circular(inc, q, orbits=40, steps=4000):
    i = np.radians(inc); u = np.arange(orbits * steps + 1) * (2 * np.pi / steps)
    lat = np.arcsin(np.sin(i) * np.sin(u))
    lon = np.unwrap(np.arctan2(np.cos(i) * np.sin(u), np.cos(u))) - q * u
    return lat, lon, u


def kappa_map(kappa):
    return ordinate(lambda p: np.sqrt(1 / np.cos(p) ** 2 + kappa))


def stats(per_satellite, sso):
    v = np.array(per_satellite)
    return f"mean {v.mean():.4f}  SSO group {v[sso].mean():.4f}  38-50 group {v[~sso].mean():.4f}  max {v.max():.4f}"


if __name__ == "__main__":
    with open(FLEET) as file:
        records = json.load(file)
    inc = np.array([r["INCLINATION"] for r in records]); sso = inc > 90
    n = np.array([r["MEAN_MOTION"] for r in records]) * 2 * np.pi / 86400
    sma = (MU / n**2) ** (1 / 3)
    q = (WE + 1.5 * J2 * (RE / sma) ** 2 * n * np.cos(np.radians(inc))) / n
    exact = 1 / np.cos(np.radians(inc)) ** 2 - 2 * q / np.cos(np.radians(inc))
    tracks = [sample_track(s, 24 * 3600, 10.0) for s in omm_sats(str(FLEET))]
    geo = [(np.radians(tr.lat_deg), np.radians(tr.lon_deg), tr.t_sec) for tr in tracks]
    print(f"smallest distance of a track from a pole: {90 - max(np.abs(tr.lat_deg).max() for tr in tracks):.2f} deg")

    print("1. the map tuned to one orbit: sigma_ls on the circular model, stepped in time, and on the 24 h track")
    for j, r in enumerate(records):
        yk = kappa_map(exact[j])
        s = on_map(*circular(inc[j], q[j]), yk); target = abs(1 / np.cos(np.radians(inc[j])) - q[j])
        st = on_map(*geo[j], yk)
        print(f"   {r['OBJECT_NAME']:9s} i = {inc[j]:8.4f}  q = {q[j]:.5f}  kappa = {exact[j]:8.4f}  model {np.std(np.log(s)):.1e},"
              f" speed / |sec i - q| in [{s.min() / target:.6f}, {s.max() / target:.6f}];  track {np.std(np.log(st)):.4f}")

    print("2. one kappa for each group, minimizing the mean on the circular model")
    for name, g in (("38-50 group", ~sso), ("SSO group", sso)):
        model = lambda k, g=g: np.mean([np.std(np.log(on_map(*circular(inc[j], q[j], 4, 2000), kappa_map(k)))) for j in np.flatnonzero(g)])
        res = minimize_scalar(model, bounds=(0.5, 80.0), method="bounded", options={"xatol": 1e-4})
        yk = kappa_map(res.x); tr = [np.std(np.log(on_map(*geo[j], yk))) for j in np.flatnonzero(g)]
        print(f"   {name}: kappa = {res.x:.2f}  model mean {res.fun:.4f}  tracks mean {np.mean(tr):.4f} max {np.max(tr):.4f}"
              f"  meridian / parallel scale at the equator {np.sqrt(1 + res.x):.2f}")

    print("3. the two stored maps on the 24 h tracks")
    with open(MAPS) as file:
        maps = json.load(file)
    for key in ("mean", "max"):
        nodes = np.radians(maps[key]["nodes_deg"]); ln_g = np.array(maps[key]["lnG"])
        yk = ordinate(lambda p, nodes=nodes, ln_g=ln_g: np.exp(0.5 * np.interp(p, nodes, ln_g)))
        sp = [on_map(*g, yk) for g in geo]
        first = np.flatnonzero(ln_g < -10)[0]; low = np.degrees(nodes[first]); top = ln_g[first:-1].max()
        print(f"   chosen for the {key}: h / sec at the equator {np.exp(0.5 * ln_g[0]):.3f}; ln h^2 {ln_g[first - 1]:.2f} at {np.degrees(nodes[first - 1]):.2f} deg, below -10 at {low:.2f} deg, at most {top:.2f} from there to {np.degrees(nodes[-2]):.2f} deg, {ln_g[-1]:.2f} at the last node;"
              f" highest latitude of a track {max(np.abs(tr.lat_deg).max() for tr in tracks):.2f} deg, last node {np.degrees(nodes[-1]):.2f} deg")
        print("      sigma_ls  " + stats([np.std(np.log(s)) for s in sp], sso))
        print("      CV        " + stats([s.std() / s.mean() for s in sp], sso))
        print(f"      against the stored values on SGP4 tracks: largest difference {np.abs(np.array([np.std(np.log(s)) for s in sp]) - np.array(maps[key]['sigma_sgp4'])).max():.1e}")

    print("4. Mercator on the same tracks")
    sp = [on_map(*g, kappa_map(0.0)) for g in geo]
    print("      sigma_ls  " + stats([np.std(np.log(s)) for s in sp], sso))
    print("      CV        " + stats([s.std() / s.mean() for s in sp], sso))
