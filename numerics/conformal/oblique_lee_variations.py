"""Floating point: the oblique Lee map of oblique_lee.ObliqueLee as the longitude lon0 of its meridian pair and
the turn of the plane vary. Run from the top of the archive:

    uv run --locked python numerics/conformal/oblique_lee_variations.py > numerics/conformal/oblique_lee_variations.log

1. The smallest distance of a cone point from land (Natural Earth 110m) over lon0 in steps of 0.25 deg: its local
   maxima of 3 deg or more.
2. For a list of lon0: the distance of each cone point from land; the fleet sigma_ls of fleet_2026-12-07.json from
   the step lengths in the plane of unfolded 24 h tracks at 10 s (mean, max, SSO group, 38-50 group); the smallest
   distance of a track sample from a cone point.
3. Tokyo (35.68 N, 139.77 E): its distance from the four cone points and the scale there, over lon0.
4. Tokyo, lon0 = -35: the direction of north in the plane for three turns, and the copies nearest to the midpoint of
   the meridian edge. The direction takes two values 180 deg apart, one for each of the two classes of copies
   exchanged by the half-turns.
"""
from numerics import ROOT
import json

import numpy as np
from numerics.conformal.oblique_lee import ObliqueLee, unit
from numerics.conformal.landdist import LandDistance
from numerics.conformal.reeval import midpoints, omm_sats
from numerics.tracks import sample_track

FLEET = str(ROOT / "conformal/fleet_2026-12-07.json")
TOKYO = (35.68, 139.77)
angle = lambda P, V: np.degrees(np.arccos(np.clip(P @ V.T, -1, 1)))   # (..., 3) points against (4, 3) vertices

if __name__ == "__main__":
    land = LandDistance(); lons = np.arange(-180.0, 180.0, 0.25)
    dmin = np.array([land(ObliqueLee(l).V).min() for l in lons])
    peaks = [i for i in range(len(lons)) if dmin[i] >= dmin[i - 1] and dmin[i] >= dmin[(i + 1) % len(lons)] and dmin[i] >= 3.0]
    print("1. smallest distance of a cone point from land, lon0 in steps of 0.25 deg: local maxima of 3 deg or more")
    for i in peaks:
        print(f"   lon0 {lons[i]:+8.2f}: {dmin[i]:.2f} deg")

    with open(FLEET) as file:
        sso = np.array([r["INCLINATION"] for r in json.load(file)]) > 90
    tracks = [sample_track(s, 24 * 3600, 10.0) for s in omm_sats(FLEET)]
    chosen = sorted(set([-40.0, -38.0, -36.0, -35.0, -34.0, -32.0, -30.0] + [float(lons[i]) for i in peaks]))
    print("2. lon0 | distance from land of V0 V1 V2 V3, deg | sigma_ls mean, max, SSO group, 38-50 group | nearest sample to a cone point, deg")
    for lon0 in chosen:
        m = ObliqueLee(lon0); sig, near = [], []
        for tr in tracks:
            P = midpoints(tr.lat_deg, tr.lon_deg)[0]
            sig.append(np.std(np.log(np.abs(np.diff(m.unfold(m.forward_vec(P))[0]))))); near.append(angle(P, m.V).min())
        sig = np.array(sig)
        print(f"   {lon0:+8.2f} | {' '.join(f'{d:5.2f}' for d in land(m.V))} | {sig.mean():.4f} {sig.max():.4f} {sig[sso].mean():.4f} {sig[~sso].mean():.4f} | {min(near):.3f}")

    PT = unit(*TOKYO)
    print(f"3. Tokyo {TOKYO}: lon0 | distance from V0 V1 V2 V3, deg | nearest | scale k | smallest distance of a cone point from land")
    dist = np.array([angle(PT, ObliqueLee(l).V) for l in lons]); nearest = dist.min(1)
    k = np.array([float(ObliqueLee(l).scale_vec(PT)) for l in lons])
    for lon0 in sorted(set(chosen) | {float(lons[nearest.argmax()]), float(lons[nearest.argmin()])}):
        i = int(np.argmin(np.abs(lons - lon0)))
        print(f"   {lon0:+8.2f} | {' '.join(f'{d:6.2f}' for d in dist[i])} | {nearest[i]:5.2f} | {k[i]:.3f} | {dmin[i]:.2f}")
    print(f"   largest nearest distance {nearest.max():.2f} deg at lon0 {lons[nearest.argmax()]:+.2f}; smallest {nearest.min():.2f} deg at {lons[nearest.argmin()]:+.2f};"
          f" a face centre is {np.degrees(np.arccos(1 / 3)):.2f} deg from its three vertices, with k = {float(ObliqueLee().scale_vec(-ObliqueLee().V[0])):.3f}")

    print("4. Tokyo, lon0 = -35: direction of north in the plane, deg from +x (+90 is up)")
    for rot in (-90.0, 0.0, 30.0):
        m = ObliqueLee(-35.0, rot)
        z = m.unfold(m.forward_vec(unit(np.array([TOKYO[0] - 0.05, TOKYO[0], TOKYO[0] + 0.05]), np.full(3, TOKYO[1]))))[0]
        north = np.degrees(np.angle(z[2] - z[0])); other = north - 180 if north > 0 else north + 180
        centre = 0.5 * (m.c[0] + m.c[1]); copies = []
        for s, a in ((1, north), (-1, other)):
            for i in range(-3, 4):
                for j in range(-3, 4):
                    q = s * z[1] + i * m.t1 + j * m.t2; copies.append((abs(q - centre), q, a))
        copies.sort(key=lambda c: c[0])
        print(f"   turn {rot:+.0f}: north at {north:+.1f} and {other:+.1f}; lattice basis ({m.t1.real:+.3f}, {m.t1.imag:+.3f}), ({m.t2.real:+.3f}, {m.t2.imag:+.3f});"
              f" midpoint of the meridian edge ({centre.real:+.3f}, {centre.imag:+.3f})")
        for _, q, a in copies[:4]:
            print(f"      copy at ({q.real:+.3f}, {q.imag:+.3f}): north at {a:+.1f}")
    m = ObliqueLee(-35.0, -90.0)
    z = m.unfold(m.forward_vec(unit(np.array([TOKYO[0] - 0.05, TOKYO[0] + 0.05]), np.full(2, TOKYO[1]))))[0]
    need = (90.0 - (np.degrees(np.angle(z[1] - z[0])) + 90.0)) % 180.0
    print(f"   north at Tokyo is exactly up or down for a turn of {need:.1f} deg modulo 180")
