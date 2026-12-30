"""Floating point: Peirce's quincuncial map in its three arrangements, Guyou's map and Adams's hemisphere-in-a-square,
all as PROJ evaluates them, against the closed form of the scale factor of a map with four cone points
(report.md, section 3.3):  ln k(p) = -(1/4) sum_j ln(2 - 2 p.A_j) + C.

1. peirce_q with shape square, diamond and horizontal: the scale factor k, by central differences along the parallel,
   is the same function on the sphere for the three (largest difference of ln k between two shapes).
2. For peirce_q, guyou and adams_hemi: ln k + (1/4) sum_j ln(2 - 2 p.A_j) is constant over the sample for the cone
   points A listed in POINTS, in degrees (latitude, longitude from the central meridian), and for no other of the
   three lists. guyou and adams_hemi are sampled on the hemisphere they cover, within 85 deg of the central meridian.
3. A rotation of the sphere takes the cone points of peirce_q to those of guyou, and another to those of
   adams_hemi; the scale factors agree after the rotation (standard deviation of the difference of ln k).

Sample: 4000 points, uniform in the sine of the latitude on [-0.95, 0.95] and in longitude, seed 0; points nearer
than 2 deg to a cone point are left out.  Needs numpy and pyproj.  Run: uv run --locked python guyou_adams_rotation_check.py"""
import numpy as np, pyproj

POINTS = {"equator, 45 deg off the central meridian": [(0, 45), (0, 135), (0, -135), (0, -45)],
          "latitudes +-45 deg on the meridians 90 deg off": [(45, 90), (-45, 90), (45, -90), (-45, -90)],
          "poles and the equator 90 deg off": [(90, 0), (-90, 0), (0, 90), (0, -90)]}
EXPECT = {"peirce_q +shape=square": "equator, 45 deg off the central meridian", "guyou": "latitudes +-45 deg on the meridians 90 deg off",
          "adams_hemi": "poles and the equator 90 deg off"}
H = 1e-5

def unit(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])

def scale(P, lat, lon):
    d = H / np.cos(np.radians(lat))
    x1, y1 = P(lon + d, lat); x0, y0 = P(lon - d, lat)
    return np.hypot(x1 - x0, y1 - y0) / (2 * np.radians(H))

def closed(lat, lon, pts):
    p = unit(lat, lon)
    return -0.25 * sum(np.log(2 - 2 * np.tensordot(unit(*a), p, 1)) for a in pts)

def far(lat, lon, deg=2.0):
    p = unit(lat, lon); ok = np.ones(lat.shape, bool)
    for pts in POINTS.values():
        for a in pts:
            ok &= np.tensordot(unit(*a), p, 1) < np.cos(np.radians(deg))
    return ok

def rotated(lat, lon, R):
    w = np.tensordot(R, unit(lat, lon), 1)
    return np.degrees(np.arcsin(np.clip(w[2], -1, 1))), np.degrees(np.arctan2(w[1], w[0]))

def main():
    print("pyproj", pyproj.__version__, "PROJ", pyproj.proj_version_str)
    rng = np.random.default_rng(0)
    lat = np.degrees(np.arcsin(rng.uniform(-0.95, 0.95, 4000))); lon_w = rng.uniform(-180, 180, 4000); lon_h = rng.uniform(-85, 85, 4000)
    proj = lambda s: pyproj.Proj(f"+proj={s} +R=1")

    print("1. peirce_q, the three shapes")
    ok = far(lat, lon_w); ks = {s: np.log(scale(proj(f"peirce_q +shape={s}"), lat[ok], lon_w[ok])) for s in ("square", "diamond", "horizontal")}
    for s in ("diamond", "horizontal"):
        d = np.abs(ks[s] - ks["square"]); print(f"   max |ln k({s}) - ln k(square)| = {d.max():.2e} over {d.size} points"); assert d.max() < 1e-5

    print("2. closed form with four cone points: standard deviation of ln k - closed form")
    for name, want in EXPECT.items():
        lon = lon_w if name.startswith("peirce_q") else lon_h; ok = far(lat, lon); lnk = np.log(scale(proj(name), lat[ok], lon[ok]))
        for label, pts in POINTS.items():
            sd = (lnk - closed(lat[ok], lon[ok], pts)).std(); print(f"   {name:24s} {label:48s} {sd:.2e}")
            assert (sd < 1e-5) == (label == want), (name, label, sd)

    print("3. rotations of the sphere")
    A = np.array([unit(*a) for a in POINTS[EXPECT["peirce_q +shape=square"]]])
    Ry = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0.]]); c = np.sqrt(0.5); Rz = np.array([[c, -c, 0], [c, c, 0], [0, 0, 1.]])
    for name, R, how in (("guyou", Ry, "90 deg about the equatorial axis through longitude 90 deg"),
                         ("adams_hemi", Rz @ Ry, "the same, then 45 deg about the polar axis")):
        B = np.array([unit(*a) for a in POINTS[EXPECT[name]]]); img = (R @ B.T).T
        gap = max(min(np.degrees(np.arccos(np.clip(img[i] @ A[j], -1, 1))) for j in range(4)) for i in range(4))
        ok = far(lat, lon_h); la2, lo2 = rotated(lat[ok], lon_h[ok], R); ok2 = far(la2, lo2)
        d = np.log(scale(proj("peirce_q +shape=square"), la2[ok2], lo2[ok2])) - np.log(scale(proj(name), lat[ok][ok2], lon_h[ok][ok2]))
        print(f"   {name}: rotation by {how}; cone points to those of peirce_q within {gap:.1e} deg;")
        print(f"      ln k(peirce_q after the rotation) - ln k({name}): mean {d.mean():+.2e}, standard deviation {d.std():.2e}, {d.size} points")
        assert gap < 1e-9 and d.std() < 1e-5

if __name__ == "__main__":
    main()
