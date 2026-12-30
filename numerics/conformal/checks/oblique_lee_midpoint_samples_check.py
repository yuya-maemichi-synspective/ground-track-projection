"""Floating point: the samples of the 24 h tracks near the cone points of the oblique Lee map with its meridian pair at 35 W,
and its dispersion of ln k on them (report.md, section 7.2, Checks on the measures).

The tracks are those of the tables of report.md, section 7: SGP4 from each satellite's own epoch, 24 h, steps of 10 s.  The
samples are the midpoints of the steps, where the scale is taken; the ends of the steps are the points of the track itself.
The maps are Peirce's, with a cone point at longitude 0, and the oblique Lee map with its meridian pair at 32 W and at 35 W.

1. The smallest distance of an end of a step from a cone point, against oblique_lee_check.log, part 3.
2. The smallest distance of a midpoint, against opt4_check.log, part 7, for Peirce's map and the oblique Lee map at 32 W; at
   35 W with the satellite, the time and the cone point.
3. The fleet mean and maximum of the dispersion of ln k and of ln s at the midpoints, against opt4_check.log, part 5, and
   oblique_lee_window_check.log; at 35 W the ground-speed term of each satellite.
4. The reductions against Peirce's map in ln s and in ln k.
Each comparison prints PASS or FAIL.
Run from the top of the archive as

    uv run --locked python numerics/conformal/checks/oblique_lee_midpoint_samples_check.py > numerics/conformal/checks/oblique_lee_midpoint_samples_check.log
"""
import re

import numpy as np

from numerics import ROOT
from numerics.conformal.cone4 import PEIRCE, scale
from numerics.conformal.oblique_lee import ObliqueLee
from numerics.conformal.reeval import midpoints, omm_sats
from numerics.tracks import TS, sample_track

HERE = ROOT / "conformal"
DT = 10.0
good = []


def report(ok, text):
    good.append(bool(ok))
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)


def recorded(name, pattern):
    found = re.findall(pattern, (HERE / name).read_text(encoding="utf-8"), re.M)
    assert len(found) == 1, (name, pattern, len(found))
    return found[0]


def distances(P, A):
    """distance in degrees of each point from each cone point"""
    return np.degrees(np.arccos(np.clip(P @ A.T, -1, 1)))


def main():
    sats = omm_sats(str(HERE / "fleet_2026-12-07.json"))
    tracks = [sample_track(s, 24 * 3600, DT) for s in sats]
    steps = [midpoints(t.lat_deg, t.lon_deg) for t in tracks]                  # ends, midpoints, ground arcs
    lee = {w: ObliqueLee(-float(w)) for w in (32, 35)}
    cones = {"Peirce": PEIRCE, "oblique Lee, 32 W": lee[32].V, "oblique Lee, 35 W": lee[35].V}
    print(f"{len(sats)} satellites, {sum(len(M) for _, M, _ in steps)} steps")

    print("\n1. smallest distance of an end of a step from a cone point, degrees")
    for w in (32, 35):
        d = min(distances(P, lee[w].V).min() for P, _, _ in steps)
        rec = recorded("oblique_lee_check.log", rf"meridian pair at -{w} deg\n   PASS  \d+ steps farther .*\n.*nearest sample to a cone point ([\d.]+) deg;")
        report(f"{d:.3f}" == rec, f"oblique Lee, {w} W: {d:.6f}, recorded {rec}")

    print("\n2. smallest distance of a midpoint from a cone point, degrees")
    for name, row in (("Peirce", "Peirce"), ("oblique Lee, 32 W", "M regular = M(54.74, 54.74)")):
        d = min(distances(M, cones[name]).min() for _, M, _ in steps)
        rec = recorded("opt4_check.log", rf"^   {re.escape(row)} +(\d\.\d{{4}})$")
        report(f"{d:.4f}" == rec, f"{name}: {d:.6f}, recorded {rec}")
    near = []
    for s, t, (P, M, _) in zip(sats, tracks, steps):
        d = distances(M, lee[35].V)
        j, a = np.unravel_index(d.argmin(), d.shape)
        near.append((d[j, a], s.name, t.t_sec[j] + DT / 2, s.epoch.tt, a, distances(P[j:j + 2], lee[35].V)[:, a]))
    near.sort(key=lambda x: x[0])
    d, name, sec, tt0, a, ends = near[0]
    lat, lon = lee[35].vertices_deg[a]
    lon = (lon + 180) % 360 - 180
    print(f"   oblique Lee, 35 W: {d:.6f}, {name}, {sec:.0f} s after its epoch, {TS.tt_jd(tt0 + sec / 86400).utc_strftime('%Y-%m-%d %H:%M:%S')} UTC, "
          f"from the cone point at latitude {lat:.4f}, longitude {lon:.4f}; the ends of this step at {ends[0]:.6f} and {ends[1]:.6f}")
    print("   the next satellites: " + ", ".join(f"{x[1]} {x[0]:.6f}" for x in near[1:4]))
    e = min((distances(P, lee[35].V).min(), s.name) for s, (P, _, _) in zip(sats, steps))
    print(f"   the end of a step of part 1 at 35 W is on the track of {e[1]}")

    print("\n3. dispersion of ln k -> of ln s at the midpoints: fleet mean ; fleet maximum")
    v = {}
    for name, A in cones.items():
        x = np.array([[np.std(np.log(scale(M, A))), np.std(np.log(scale(M, A) * arc))] for _, M, arc in steps])
        v[name] = (x[:, 0].mean(), x[:, 1].mean(), x[:, 0].max(), x[:, 1].max())
        print(f"   {name:18s} {v[name][0]:.6f} -> {v[name][1]:.6f} ; {v[name][2]:.6f} -> {v[name][3]:.6f}")
    for name, row in (("Peirce", "Peirce"), ("oblique Lee, 32 W", "M regular = M(54.74, 54.74)")):
        rec = recorded("opt4_check.log", rf"^   {re.escape(row)} .*fleet mean ([\d.]+) -> ([\d.]+)   fleet max ([\d.]+) -> ([\d.]+)$")
        report(tuple(f"{y:.4f}" for y in v[name]) == rec, f"{name}: recorded {rec[0]} -> {rec[1]} ; {rec[2]} -> {rec[3]}")
    own = recorded("checks/oblique_lee_window_check.log", r"^1\. window .*\n.*\n   oblique Lee, 35 W  ([\d.]+) ([\d.]+) ")
    report((f"{v['oblique Lee, 35 W'][1]:.4f}", f"{v['oblique Lee, 35 W'][3]:.4f}") == own, f"oblique Lee, 35 W, ln s: recorded {own[0]} ; {own[1]}")
    diff = x[:, 1] - x[:, 0]                                                    # the last map, at 35 W
    print(f"   oblique Lee, 35 W, ln s minus ln k by satellite: {diff.min():+.6f} to {diff.max():+.6f}")

    print("\n4. reduction against Peirce's map at 35 W, percent: fleet mean ; fleet maximum")
    p, q = v["Peirce"], v["oblique Lee, 35 W"]
    red = [100 * (1 - b / a) for a, b in zip(p, q)]
    print(f"   ln s {red[1]:.3f} ; {red[3]:.3f}")
    print(f"   ln k {red[0]:.3f} ; {red[2]:.3f}")
    rec = recorded("checks/oblique_lee_window_check.log", r"^   own epochs +([\d.]+) % +([\d.]+) %$")
    report((f"{red[1]:.1f}", f"{red[3]:.1f}") == rec, f"ln s: recorded {rec[0]} ; {rec[1]}")
    print("\nPASS" if all(good) else "\nFAIL")
    raise SystemExit(0 if all(good) else 1)


if __name__ == "__main__":
    main()
