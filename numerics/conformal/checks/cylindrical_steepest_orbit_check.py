"""Floating point: the fleet maximum of the cylindrical maps under a cap on the axis ratio beside the smallest dispersion
that a cylindrical map under the same cap reaches for one orbit of the fleet alone (report.md, section 8.3).

A cylindrical map scored on several orbits has a maximum that is at least its value on any one of them, and so at least
the smallest value that a map of the same class reaches for that orbit alone. The two sides are in one model of the
orbits here: the circular orbits of cylindrical_axis_ratio_check.py, with the inclinations and node rates of the fleet.
The search for one orbit is that of part 2 of that program, with the inclination and the node rate of the orbit and with
the stored map for the fleet maximum as a further start.

1. The records that this program starts from: the fleet values of the stored maps (cylindrical_axis_ratio_maps.json) on
   the circular orbits and on the tracks, and the entries at 97.5 deg with q = 0.0677, as in cylindrical_axis_ratio_check.log.
2. For R = 1, 1.5, 2, 3: the smallest dispersion for each orbit of the fleet alone, on the circular model.
3. For the same R: the fleet maximum on the circular orbits, the smallest value for the steepest orbit alone, the fleet
   maximum on the tracks, and the entry at 97.5 deg with q = 0.0677, which is no orbit of the fleet.
Run from the top of the archive as

    uv run --locked python numerics/conformal/checks/cylindrical_steepest_orbit_check.py > numerics/conformal/checks/cylindrical_steepest_orbit_check.log
"""
import json
import re
from pathlib import Path

import numpy as np

from numerics.conformal.checks.cylindrical_axis_ratio_check import (
    CAPS, FLEET, J2, MU, NODES, Q_SWEEP, RE, WE, Orbit, best, kappa_start, ordinate, row, speeds)
from numerics.conformal.reeval import omm_sats
from numerics.tracks import sample_track

HERE = Path(__file__).parent


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return bool(ok)


def alone(inc, q, cap, extra=()):
    """the smallest dispersion found for one circular orbit under the cap"""
    o, sec = Orbit(inc, q), 1 / np.cos(np.radians(inc))
    kappa = sec**2 - 2 * q * sec
    starts = [np.zeros(len(NODES)), kappa_start(min(kappa, cap * cap - 1)), kappa_start(cap * cap - 1), *extra]
    return o.sigma(best([o], cap, None, starts))


def main():
    ok = True
    records = json.loads(FLEET.read_text(encoding="utf-8"))
    names = [r["OBJECT_NAME"] for r in records]
    inc = np.array([r["INCLINATION"] for r in records])
    sso = inc > 90
    n = np.array([r["MEAN_MOTION"] for r in records]) * 2 * np.pi / 86400
    q = (WE + 1.5 * J2 * (RE / (MU / n**2) ** (1 / 3)) ** 2 * n * np.cos(np.radians(inc))) / n
    orbits = [Orbit(i, x) for i, x in zip(inc, q)]
    tracks = [sample_track(s, 24 * 3600, 10.0) for s in omm_sats(str(FLEET))]
    geo = [(np.radians(tr.lat_deg), np.radians(tr.lon_deg), tr.t_sec) for tr in tracks]
    maps = json.loads((HERE / "cylindrical_axis_ratio_maps.json").read_text(encoding="utf-8"))
    log = (HERE / "cylindrical_axis_ratio_check.log").read_text(encoding="utf-8")
    part1, part2 = log.split("2. one circular orbit alone")

    print("1. comparisons with cylindrical_axis_ratio_check.log")
    circular, track, entry = {}, {}, {}
    for cap in CAPS:
        c = np.array(maps[f"{cap}/max"])
        circular[cap] = np.array([o.sigma(c) for o in orbits])
        track[cap] = np.array([np.std(np.log(speeds(*g, ordinate(c)[0]))) for g in geo])
        block = part1.split(f"axis ratio <= {cap:3.1f} ")[2]
        for name, values, key in (("circular orbits", circular, "circular orbits  "), ("tracks", track, "tracks, sigma_ls ")):
            text = row(values[cap], sso)
            ok &= report(block.split(key)[1].split("\n")[0] == text, f"R = {cap}, for the maximum, {name}: {text}")
    for cap in CAPS:
        entry[cap] = alone(97.5, Q_SWEEP, cap)
        recorded = re.search(rf"axis ratio <= {cap:3.1f}: (.*)", part2)[1].split()[-1]
        ok &= report(f"{entry[cap]:.3f}" == recorded, f"R = {cap}, 97.5 deg, q = {Q_SWEEP}: {recorded}")

    print("\n2. one orbit of the fleet alone, circular model: satellite, i, q | smallest sigma_ls for R = " + ", ".join(map(str, CAPS)))
    single = np.array([[alone(i, x, cap, [np.array(maps[f"{cap}/max"])]) for cap in CAPS] for i, x in zip(inc, q)])
    order = np.argsort(np.abs(inc - 90))
    for j in order:
        print(f"   {names[j]:9s} {inc[j]:8.4f} {q[j]:.5f} | " + " ".join(f"{v:.8f}" for v in single[j]))
    top = order[0]
    ok &= report(bool((single.argmax(axis=0) == top).all()), f"the largest of the twelve values is that of the steepest orbit, {names[top]}, for each R")

    print("\n3. R | fleet maximum, circular orbits, its orbit | smallest value for the steepest orbit alone | their difference"
          " | fleet maximum, tracks, its satellite | tracks less circular orbits | 97.5 deg, q = 0.0677")
    for k, cap in enumerate(CAPS):
        a, b, t = circular[cap].max(), single[top, k], track[cap].max()
        print(f"   {cap:3.1f} | {a:.8f} {names[circular[cap].argmax()]} | {b:.8f} | {a - b:+.8f} | {t:.8f} {names[track[cap].argmax()]} | {t - a:+.8f} | {entry[cap]:.8f}")
    ok &= report(all(circular[c].max() >= single[top, k] - 1e-9 for k, c in enumerate(CAPS)), "on the circular orbits the fleet maximum is not below the value for the steepest orbit alone")
    ok &= report(all(f"{circular[c].max():.4f}" == f"{single[top, k]:.4f}" for k, c in enumerate(CAPS)), "the two are the same to four decimals")
    ok &= report(all(f"{track[c].max():.3f}" == f"{entry[c]:.3f}" for c in CAPS), "the fleet maximum on the tracks and the entry at 97.5 deg are the same to three decimals")
    ok &= report(all(f"{track[c].max():.4f}" != f"{entry[c]:.4f}" for c in CAPS), "and differ in the fourth")
    print("\nPASS" if ok else "\nFAIL")


if __name__ == "__main__":
    main()
