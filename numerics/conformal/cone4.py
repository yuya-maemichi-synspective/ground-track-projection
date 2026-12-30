"""Four-cone-point conformal tiling maps (the p2 family containing Peirce and Lee): closed-form scale
factor, reference configurations, and fleet track samples.

For a conformal map of the sphere with cone points A_1..A_4 of order 2, the scale factor is
    k(P) = C * prod_i d(P, A_i)^(-1/2),     d = chordal distance on the unit sphere.
(Derivation: in a stereographic coordinate zeta, w' = prod (zeta - a_i)^(-1/2); |zeta - a| is the chordal
distance times sqrt((1+|zeta|^2)(1+|a|^2))/2, and the stereographic factor (1+|zeta|^2)/2 cancels the
zeta-dependent part.)  The formula is rotation invariant and needs no integral.

Along a circular orbit |v| is constant, so CV(apparent speed) along a track = CV(k) over the track's samples.
"""
import json, numpy as np

def unit(lat_deg, lon_deg):
    la, lo = np.deg2rad(lat_deg), np.deg2rad(lon_deg)
    return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)

def scale(P, A):
    """P: (...,3) unit vectors; A: (4,3) cone points. Returns k up to a constant."""
    d2 = np.maximum(2.0 - 2.0 * (P[..., None, :] * A).sum(-1), 1e-12)   # chord^2 = 2 - 2 cos
    return np.prod(d2 ** -0.25, axis=-1)

def cv(k, w=None):
    m = np.average(k, weights=w); return float(np.sqrt(np.average((k - m) ** 2, weights=w)) / m)

# --- reference configurations
PEIRCE = unit([0, 0, 0, 0], [0, 90, 180, 270])
vl = np.rad2deg(np.arcsin(1 / np.sqrt(3)))
LEE_EDGE = unit([vl, vl, -vl, -vl], [0, 180, 90, 270])          # edge midpoints at the poles
LEE_VERTEX = unit([90, -19.47, -19.47, -19.47], [0, 0, 120, 240])                # one vertex at the north pole

# --- area grid
n_lat, n_lon = 120, 240
lat = (np.arange(n_lat)+0.5)*180/n_lat-90; lon = (np.arange(n_lon)+0.5)*360/n_lon-180
LAT, LON = np.meshgrid(lat, lon, indexing="ij"); GRID = unit(LAT, LON); W_AREA = np.cos(np.deg2rad(LAT))
def cv_area(A): return cv(scale(GRID, A), W_AREA)

# --- fleet samples (24 h, 60 s is enough for k statistics)
def fleet_samples(omm_path, hours=24, dt=60):
    from sgp4.api import Satrec; from sgp4 import omm
    from skyfield.api import EarthSatellite
    from numerics.tracks import TS, sample_track
    out = []
    for f in json.load(open(omm_path)):
        rec = Satrec(); omm.initialize(rec, {k: str(v) for k, v in f.items()})
        es = EarthSatellite.from_satrec(rec, TS); es.name = f["OBJECT_NAME"]
        tr = sample_track(es, hours*3600, dt); out.append((es.name, tr.inclination_deg, unit(tr.lat_deg, tr.lon_deg)))
    return out
