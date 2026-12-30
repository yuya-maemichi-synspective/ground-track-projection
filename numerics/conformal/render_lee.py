"""Draw lee_tracks.png: Lee's conformal tetrahedral map in edge-up orientation (poles at edge midpoints, vertices at
latitude +-35.26 deg) with coastlines and 1.5 orbits of three synthetic satellites, a dot every 10 minutes.
Run from the top of the archive as: uv run --locked python numerics/conformal/render_lee.py."""
from numerics import ROOT
import json
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from numerics.conformal.lee import Lee
from numerics.conformal.conformal import cut_mask, segments
from numerics.tracks import satellite_from_elements, sample_track

vl = np.rad2deg(np.arcsin(1 / np.sqrt(3)))
lee = Lee(vl, 0, 180)
fig, ax = plt.subplots(figsize=(9, 7))
for feat in json.load(open(str(ROOT / "ne_110m_coastline.geojson")))["features"]:
    g = feat["geometry"]
    for line in (g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]):
        arr = np.asarray(line); x, y = lee.forward(arr[:, 1], arr[:, 0])
        for sx, sy in segments(x, y, cut_mask(x, y, 8.0)): ax.plot(sx, sy, lw=0.4, color="0.5")
for (name, alt, inc, raan), c in zip([("SSO 97.4", 560, 97.4, 100), ("LEO 51.6", 420, 51.6, 30), ("LEO 30", 500, 30, 200)], plt.cm.tab10.colors):
    tr = sample_track(satellite_from_elements(name, alt, inc, raan), 1.5 * 5700, 10)
    x, y = lee.forward(tr.lat_deg, tr.lon_deg)
    for sx, sy in segments(x, y, cut_mask(x, y)): ax.plot(sx, sy, lw=1, color=c)
    tick = (tr.t_sec % 600) == 0; ax.plot(x[tick], y[tick], "o", ms=2.5, color=c, mec="k", mew=0.3, label=name)
ax.set_aspect("equal"); ax.axis("off"); ax.legend(fontsize=8, loc="lower left")
ax.set_title("Lee conformal tetrahedral, edge-up (poles at edge midpoints), dots every 10 min", fontsize=9)
fig.savefig(str(ROOT / "conformal/lee_tracks.png"), dpi=140, bbox_inches="tight")
