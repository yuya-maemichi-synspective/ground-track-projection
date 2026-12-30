"""Angular distance from a point on the sphere to the nearest land (Natural Earth 110m land polygons).
Returns 0 on land. Coast segments are densified to 0.25 degrees and searched with a KD-tree on unit vectors."""
from numerics import ROOT
import json, numpy as np
from scipy.spatial import cKDTree
from shapely.geometry import shape, Point
from shapely.ops import unary_union
from shapely.prepared import prep

def _unit(lat, lon):
    la, lo = np.deg2rad(lat), np.deg2rad(lon); return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)

class LandDistance:
    def __init__(self, path=str(ROOT / "ne_110m_land.geojson")):
        gj = json.load(open(path)); geoms = [shape(f["geometry"]) for f in gj["features"]]
        self.land = prep(unary_union(geoms)); pts = []
        for g in geoms:
            for poly in (g.geoms if g.geom_type == "MultiPolygon" else [g]):
                c = np.asarray(poly.exterior.coords)
                for (x0, y0), (x1, y1) in zip(c[:-1], c[1:]):
                    n = max(2, int(np.hypot(x1-x0, y1-y0)/0.25)+1); t = np.linspace(0, 1, n)
                    pts.append(np.c_[y0+(y1-y0)*t, x0+(x1-x0)*t])
        ll = np.concatenate(pts); self.tree = cKDTree(_unit(ll[:, 0], ll[:, 1]))
    def __call__(self, A):
        """A: (n,3) unit vectors -> degrees to nearest land (0 if on land)."""
        A = np.atleast_2d(A); chord, _ = self.tree.query(A); ang = np.rad2deg(2*np.arcsin(np.clip(chord/2, 0, 1)))
        lat = np.rad2deg(np.arcsin(np.clip(A[:, 2], -1, 1))); lon = np.rad2deg(np.arctan2(A[:, 1], A[:, 0]))
        on = np.array([self.land.contains(Point(lo, la)) for la, lo in zip(lat, lon)])
        return np.where(on, 0.0, ang)

if __name__ == "__main__":
    ld = LandDistance()
    test = {"Point Nemo (-48.9,-123.4)": (-48.9, -123.4), "Sahara (23,10)": (23, 10), "mid-Atlantic (0,-25)": (0, -25), "N Pacific (35,-160)": (35, -160), "S Indian (-35,80)": (-35, 80)}
    for n, (la, lo) in test.items(): print(n, "%.1f deg" % ld(_unit(np.array([la]), np.array([lo])))[0])
