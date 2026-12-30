"""Shared helpers for the exploratory scripts: fleet elements, a circular-orbit model on a
rotating spherical Earth, and SGP4 sub-satellite points on WGS84.

Model.  u = argument of latitude (uniform in time, rate w), L = longitude of the ascending node
in the Earth-fixed frame (rate -W', W' = Earth rate minus nodal precession).
    sin(phi) = sin(i) sin(u),   lam = L + atan2(cos(i) sin(u), cos(u)).
With q = W'/w, a = cos(i), sec2 = 1/cos^2(phi), in units of w:
    lam_dot = a*sec2 - q,      phi_dot^2 = 1 - a^2*sec2.
"""
import json, math
import numpy as np

MU = 398600.4418          # km^3/s^2
RE = 6378.137             # km
J2 = 1.08262668e-3
W_EARTH = 7.2921158553e-5  # rad/s

def load_fleet(path):
    """[(name, inclination_deg, mean_motion_rev_per_day, omm_record)]"""
    return [(r["OBJECT_NAME"], float(r["INCLINATION"]), float(r["MEAN_MOTION"]), r)
            for r in json.load(open(path))]

def q_ratio(inc_deg, n_rev_day, ecc=0.0):
    """q = (Earth rate - J2 nodal precession) / mean motion."""
    n = n_rev_day * 2 * math.pi / 86400.0
    a = (MU / n ** 2) ** (1 / 3)
    p = a * (1 - ecc ** 2)
    raan_dot = -1.5 * J2 * (RE / p) ** 2 * n * math.cos(math.radians(inc_deg))
    return (W_EARTH - raan_dot) / n

def circular_track(inc_deg, q, n_orbits, steps_per_orbit, L0=0.0, u0=0.0):
    """Sub-satellite latitude and unwrapped longitude (rad) and time in units of 1/w."""
    i = math.radians(inc_deg)
    t = np.arange(int(n_orbits * steps_per_orbit) + 1) * (2 * math.pi / steps_per_orbit)
    u = u0 + t
    phi = np.arcsin(math.sin(i) * np.sin(u))
    # atan2 unwrapped along u so that longitude is continuous in time
    dl = np.unwrap(np.arctan2(math.cos(i) * np.sin(u), np.cos(u)))
    lam = L0 - q * t + dl
    return t, phi, lam

def sgp4_subpoints(rec, hours=24.0, dt=10.0):
    """Geodetic latitude and unwrapped longitude (rad) on WGS84 from an OMM record, by SGP4.
    Earth rotation by GMST only (polar motion and nutation ignored: below 0.01 deg)."""
    from sgp4.api import Satrec
    from sgp4 import omm
    from sgp4.propagation import gstime
    sat = Satrec(); omm.initialize(sat, rec)
    tsec = np.arange(0.0, hours * 3600.0 + dt / 2, dt)
    jd = np.full(tsec.shape, sat.jdsatepoch); fr = sat.jdsatepochF + tsec / 86400.0
    e, r, v = sat.sgp4_array(jd, fr)
    assert not e.any()
    g = np.array([gstime(a + b) for a, b in zip(jd, fr)])
    x = np.cos(g) * r[:, 0] + np.sin(g) * r[:, 1]
    y = -np.sin(g) * r[:, 0] + np.cos(g) * r[:, 1]
    z = r[:, 2]
    lam = np.unwrap(np.arctan2(y, x))
    f = 1 / 298.257223563; e2 = f * (2 - f); a = 6378.137
    rho = np.hypot(x, y); phi = np.arctan2(z, rho * (1 - e2))
    for _ in range(8):
        N = a / np.sqrt(1 - e2 * np.sin(phi) ** 2)
        phi = np.arctan2(z + e2 * N * np.sin(phi), rho)
    return tsec, phi, lam

def li2(x):
    """Real dilogarithm for x <= 1."""
    from scipy.special import spence
    return spence(1.0 - np.asarray(x, dtype=float))
