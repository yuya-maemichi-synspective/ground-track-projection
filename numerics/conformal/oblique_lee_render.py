"""Draw Lee's conformal tetrahedral map in the oblique aspect, tiled, with the fleet's ground tracks.
Run from the top of the archive:

    uv run --locked python numerics/conformal/oblique_lee_render.py [lon0_deg] [rot_deg]

Both figures draw the tracks from one start time common to the fleet.  At its epoch each satellite of
fleet_2026-12-07.json is within half a degree of argument of latitude of its ascending node, and 96 minutes are about one
revolution: tracks drawn from the epochs would begin and end along the equator, and their ends would look like a cut of
the map.  common_start chooses the start so that every track begins and ends away from the equator, and prints the rule,
the time and the latitudes of the ends (oblique_lee_render.log, for the default arguments).
The two images stored in the archive are those of the default arguments; a run writes over them.

Outputs, in conformal/:
    oblique_lee_tiled.png     a window of one rectangular supercell of the lattice and a margin: land, graticule
                                  every 30 deg, the edges of the tetrahedron, and 96 minutes of the twelve tracks of
                                  fleet_2026-12-07.json, a dot every 10 minutes. Everything is
                                  repeated by the tiling group.
    oblique_lee_unfolded.png  three hours of two satellites, each drawn once as one unfolded curve over the tiled
                                  background.
Every curve (coast ring, graticule line, track) is sampled on the sphere, mapped by ObliqueLee.forward_vec, made
continuous by ObliqueLee.unfold, and drawn under each element of the group that brings it into the window.
"""
from numerics import ROOT
import json
import sys

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from numerics.conformal.oblique_lee import L, ObliqueLee, densify, split_at_vertices, unit
from numerics.conformal.reeval import omm_sats
from numerics.tracks import TS, Track, wgs84

FLEET = str(ROOT / "conformal/fleet_2026-12-07.json")
INK, MUTED, LAND, COAST, GRID, EDGE = "#1b1b1b", "#6b6b6b", "#ececec", "#a3a3a3", "#dedede", "#8a8a8a"
GROUPS = {"38-50": ("#257de0", "inclination 37.9 to 50.3 deg (9)"), "sso": ("#f47230", "sun-synchronous, 97.4 to 97.7 deg (3)")}
TILED_MIN, UNFOLDED_H, UNFOLDED = 96.0, 3.0, ("STRIX-1", "STRIX-6")
xy = lambda z: np.c_[z.real, z.imag]


def sample_from(sat, tt0, duration_sec, dt_sec=10.0):
    """numerics.tracks.sample_track with the start tt0, a Julian date in terrestrial time, in place of the epoch."""
    t_sec = np.arange(0.0, duration_sec, dt_sec); sp = wgs84.subpoint(sat.at(TS.tt_jd(tt0 + t_sec / 86400.0)))
    return Track(sat.name, t_sec, sp.latitude.degrees, sp.longitude.degrees, float(np.rad2deg(sat.model.inclo)))


def common_start(sats):
    """The start of both figures, a Julian date in terrestrial time; prints the rule, the time and the ends."""
    newest = max(s.epoch.tt for s in sats)
    ends = [(s, m) for s in sats for m in [0.0, TILED_MIN] + ([UNFOLDED_H * 60] if s.name in UNFOLDED else [])]
    lat = lambda s, m: float(wgs84.subpoint(s.at(TS.tt_jd(newest + m / 1440.0))).latitude.degrees)
    clear = [min(abs(lat(s, k + m)) for s, m in ends) for k in range(96)]
    k = int(np.argmax(clear)); tt0 = newest + k / 1440.0
    print(f"rule: of the 96 starts 0, 1, ..., 95 min after the newest epoch of the fleet, the one with the largest smallest |latitude|\n"
          f"      over the start of every track, its end after {TILED_MIN:g} min and, for {' and '.join(UNFOLDED)}, its end after {UNFOLDED_H:g} h")
    print(f"newest epoch: {utc(newest)} UTC")
    print(f"start: {k} min after it, {utc(tt0)} UTC; smallest |latitude| of an end {clear[k]:.2f} deg; with the start at the newest epoch {clear[0]:.2f} deg")
    print(f"geodetic latitude [deg]   start | after {TILED_MIN:g} min | after {UNFOLDED_H:g} h")
    for s in sats:
        print(f"   {s.name:<9} {lat(s, k):21.2f} | {lat(s, k + TILED_MIN):12.2f} | " + (f"{lat(s, k + UNFOLDED_H * 60):9.2f}" if s.name in UNFOLDED else f"{'-':>9}"))
    return tt0


def utc(tt):
    return TS.tt_jd(tt).utc_strftime("%Y-%m-%d %H:%M:%S")


def copies_of(m, z, window):
    return [s * z + t for s, t in m.copies(z, window)]


def land_rings():
    rings = []
    for feat in json.load(open(str(ROOT / "ne_110m_land.geojson")))["features"]:
        g = feat["geometry"]
        for poly in (g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]):
            arr = np.asarray(poly[0]); rings.append(unit(arr[:, 1], arr[:, 0]))
    return rings


def graticule(step_deg=30):
    lines = []
    for lon in np.arange(-180, 180, step_deg):
        lines.append(unit(np.linspace(-90, 90, 361), np.full(361, float(lon))))
    for lat in np.arange(-90 + step_deg, 90, step_deg):
        lines.append(unit(np.full(721, float(lat)), np.linspace(-180, 180, 721)))
    return lines


def background(ax, m, window, labels=True):
    polys, coast = [], []
    for ring in land_rings():
        z = m.unfold(m.forward_vec(densify(ring, 0.5)))[0]
        for c in copies_of(m, z, window): polys.append(xy(c)); coast.append(xy(c))
    ax.add_collection(PolyCollection(polys, facecolors=LAND, edgecolors="none", zorder=1))
    grid = []
    for line in graticule():
        for piece in split_at_vertices(line, m.V):
            z = m.unfold(m.forward_vec(piece))[0]
            grid += [xy(c) for c in copies_of(m, z, window)]
    ax.add_collection(LineCollection(grid, colors=GRID, linewidths=0.5, zorder=2))
    ax.add_collection(LineCollection(coast, colors=COAST, linewidths=0.5, zorder=3))
    # the six edges of the tetrahedron: straight segments of length L between images of the cone points
    edges, points = [], []
    for za, zb in m.edges():
        edges += [xy(c) for c in copies_of(m, np.array([za, zb]), window)]
    for a in range(4):
        points += [c[0] for c in copies_of(m, m.c[a:a + 1], window)]
    ax.add_collection(LineCollection(edges, colors=EDGE, linewidths=0.6, linestyles=(0, (4, 3)), zorder=4))
    points = np.array(points)
    ax.plot(points.real, points.imag, "o", ms=4.5, mfc="white", mec=INK, mew=0.9, zorder=7, ls="none")
    if labels:
        for (lat, lon), c in zip(m.vertices_deg, m.c):
            lon = ((lon + 180) % 360) - 180
            text = f"{abs(lat):.1f}°{'N' if lat > 0 else 'S'} " if abs(lat) > 1e-9 else "0° "
            text += f"{abs(lon):.1f}°{'E' if lon > 0 else 'W'}"
            ax.annotate(text, (c.real, c.imag), xytext=(6, 6), textcoords="offset points", fontsize=7.5, color=INK, zorder=8,
                        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))


def finish(fig, ax, window, title, path):
    ax.set_xlim(window[0], window[1]); ax.set_ylim(window[2], window[3]); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color("#c9c9c9"); sp.set_linewidth(0.6)
    ax.set_title(title, fontsize=10, color=INK, loc="left", pad=8)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white"); plt.close(fig)
    print(f"wrote {path.relative_to(ROOT.parent).as_posix()}")


def group_of(tr):
    return "sso" if tr.inclination_deg > 90 else "38-50"


def tiled(m, sats, tt0, minutes=TILED_MIN):
    centre = 0.5 * (m.c[0] + m.c[1])                                      # the midpoint of the meridian edge
    half = 1.15 * np.array([np.sqrt(3) * L, L])
    window = (centre.real - half[0], centre.real + half[0], centre.imag - half[1], centre.imag + half[1])
    fig, ax = plt.subplots(figsize=(13, 7.9))
    background(ax, m, window)
    for sat in sats:
        tr = sample_from(sat, tt0, minutes * 60 + 10, 10.0); color = GROUPS[group_of(tr)][0]
        z = m.unfold_track(tr.lat_deg, tr.lon_deg); tick = (tr.t_sec % 600) == 0
        ax.add_collection(LineCollection([xy(c) for c in copies_of(m, z, window)], colors=color, linewidths=1.2, zorder=5))
        for s, t in m.copies(z, window):
            q = s * z[tick] + t
            ax.plot(q.real, q.imag, "o", ms=3.2, mfc=color, mec="white", mew=0.5, zorder=6, ls="none")
    handles = [plt.Line2D([], [], color=c, lw=1.6, marker="o", ms=4, mec="white", mew=0.5, label=lab) for c, lab in GROUPS.values()]
    handles.append(plt.Line2D([], [], color=EDGE, lw=0.8, ls=(0, (4, 3)), marker="o", mfc="white", mec=INK, ms=4.5, label="tetrahedron edge, cone point"))
    ax.legend(handles=handles, loc="lower left", fontsize=8, frameon=True, facecolor="white", edgecolor="#c9c9c9", framealpha=1.0).set_zorder(20)
    finish(fig, ax, window, f"Lee conformal tetrahedral map, oblique aspect (meridian pair at {abs(m.lon0_deg):g}°{'W' if m.lon0_deg < 0 else 'E'}), tiled: "
           f"{minutes:g} min\nof the twelve tracks from a common start, {utc(tt0)} UTC, a dot every 10 min", ROOT / "conformal/oblique_lee_tiled.png")


def unfolded(m, sats, tt0, hours=UNFOLDED_H, names=UNFOLDED):
    chosen = [s for s in sats if s.name in names] or sats[:2]
    curves = []
    for sat in chosen:
        tr = sample_from(sat, tt0, hours * 3600 + 10, 10.0)
        curves.append((sat.name, tr, m.unfold_track(tr.lat_deg, tr.lon_deg)))
    allz = np.concatenate([z for _, _, z in curves]); pad = 0.5
    window = (allz.real.min() - pad, allz.real.max() + pad, allz.imag.min() - pad, allz.imag.max() + pad)
    width = 11.0; height = width * (window[3] - window[2]) / (window[1] - window[0])
    fig, ax = plt.subplots(figsize=(width, height + 0.4))
    background(ax, m, window, labels=False)
    for (name, tr, z), offset in zip(curves, ((8, 8), (-84, 8))):
        color = GROUPS[group_of(tr)][0]; tick = (tr.t_sec % 600) == 0
        ax.plot(z.real, z.imag, color=color, lw=1.3, zorder=5)
        ax.plot(z[tick].real, z[tick].imag, "o", ms=3.2, mfc=color, mec="white", mew=0.5, zorder=6, ls="none")
        ax.plot(z[0].real, z[0].imag, "s", ms=7, mfc=color, mec="white", mew=0.8, zorder=7)
        ax.annotate(f"{name}, {tr.inclination_deg:.1f}°", (z[0].real, z[0].imag), xytext=offset, textcoords="offset points", fontsize=8,
                    color=INK, zorder=8, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    finish(fig, ax, window, f"Oblique Lee, tiled: {hours:g} h of two tracks from a common start, {utc(tt0)} UTC,\neach drawn once as one unfolded curve "
           "(square: start, dot every 10 min)", ROOT / "conformal/oblique_lee_unfolded.png")


if __name__ == "__main__":
    lon0 = float(sys.argv[1]) if len(sys.argv) > 1 else -35.0
    rot = float(sys.argv[2]) if len(sys.argv) > 2 else -90.0
    m = ObliqueLee(lon0, rot); sats = omm_sats(FLEET)
    tt0 = common_start(sats); tiled(m, sats, tt0); unfolded(m, sats, tt0)
