"""Floating point: Adams's two world-in-a-square maps, as PROJ evaluates them, against the closed form of the scale
factor of a conformal map with cone points A_j of weights a_j (report.md, sections 3.1 and 3.3):
ln k(p) = -(1/2) sum_j a_j ln(2 - 2 p.A_j) + C.

1. Each map is conformal on the sample: ln k along the parallel and along the meridian agree.
2. adams_ws1: ln k minus the closed form is constant over the sample for four cone points of weight 1/2 at the poles
   and at latitudes +-arccos(1/3) = +-70.53 deg on the meridian opposite the central one, a p2 configuration; the
   standard deviation of the difference is given for that latitude and for latitudes 1 deg and 0.01 deg off.
3. adams_ws2: the same for two cone points of weight 3/4 at the poles and one of weight 1/2 on the equator opposite
   the central meridian, a configuration of the signature 442; for comparison the p2 configuration of 2 is tried on
   adams_ws2 and the 442 configuration on adams_ws1.

Sample: 20000 points, uniform in the sine of the latitude on [-0.99, 0.99] and in longitude on [-170, 170] deg, seed 0.
Needs numpy and pyproj.  Run: uv run --locked python adams_world_in_a_square_check.py"""
import numpy as np, pyproj

H = 1e-3
T = np.degrees(np.arccos(1 / 3))
P2 = lambda t: ([(90, 0), (-90, 0), (t, 180), (-t, 180)], [0.5, 0.5, 0.5, 0.5])
P4 = ([(90, 0), (-90, 0), (0, 180)], [0.75, 0.75, 0.5])

def unit(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la) * np.ones_like(lo)])

def scales(P, lat, lon):
    x1, y1 = P(lon, lat + H); x0, y0 = P(lon, lat - H); km = np.hypot(x1 - x0, y1 - y0) / np.radians(2 * H)
    d = H / np.cos(np.radians(lat)); x1, y1 = P(lon + d, lat); x0, y0 = P(lon - d, lat); kp = np.hypot(x1 - x0, y1 - y0) / np.radians(2 * H)
    return np.log(km), np.log(kp)

def closed(lat, lon, cfg):
    p = unit(lat, lon)
    return -0.5 * sum(a * np.log(2 - 2 * np.tensordot(unit(np.float64(la), np.float64(lo)), p, 1)) for (la, lo), a in zip(*cfg))

def main():
    print("pyproj", pyproj.__version__, "PROJ", pyproj.proj_version_str)
    rng = np.random.default_rng(0); n = 20000
    lat = np.degrees(np.arcsin(rng.uniform(-0.99, 0.99, n))); lon = rng.uniform(-170, 170, n)
    lnk = {}
    print("1. conformality: largest |ln k along the meridian - ln k along the parallel|")
    for name in ("adams_ws1", "adams_ws2"):
        km, kp = scales(pyproj.Proj(f"+proj={name} +R=1"), lat, lon); lnk[name] = km
        print(f"   {name}: {np.abs(km - kp).max():.2e} over {n} points"); assert np.abs(km - kp).max() < 1e-4
    sd = lambda name, cfg: (lnk[name] - closed(lat, lon, cfg)).std()
    print(f"2. adams_ws1 against the p2 configuration with the poles and latitudes +-t on the meridian 180 deg; arccos(1/3) = {T:.6f} deg")
    for t in (T, T + 0.01, T - 0.01, T + 1, T - 1):
        print(f"   t = {t:9.6f} deg: standard deviation of ln k - closed form {sd('adams_ws1', P2(t)):.2e}")
    assert sd("adams_ws1", P2(T)) < 1e-5 < min(sd("adams_ws1", P2(T + 0.01)), sd("adams_ws1", P2(T - 0.01)))
    print("3. adams_ws2 against the configuration of signature 442: weight 3/4 at the poles, 1/2 at (0, 180) deg")
    print(f"   adams_ws2, 442 configuration: {sd('adams_ws2', P4):.2e}"); print(f"   adams_ws2, p2 configuration of 2: {sd('adams_ws2', P2(T)):.2e}")
    print(f"   adams_ws1, 442 configuration: {sd('adams_ws1', P4):.2e}")
    assert sd("adams_ws2", P4) < 1e-5 and sd("adams_ws2", P2(T)) > 1e-2 and sd("adams_ws1", P4) > 1e-2

if __name__ == "__main__":
    main()
