"""Floating point: the best end points of the two searches on the tracks beside M* and the oblique Lee map, each in two
evaluations of the track measure (report.md, section 7.2).

The searches of opt4_round1.py on the tracks minimize the mean or the maximum over the fleet of the standard deviation of
ln k on samples 60 s apart, taken from each satellite's own epoch for 24 h.  The tables of section 7.2 on the tracks have
sigma_ls, the standard deviation of ln s over steps of 10 s in the same windows, which contains the ground speed.  Here each
configuration is evaluated in both ways, with the functions of opt4.py and of oblique_lee_start_scan_check.py: the end points
are the first of opt4_round1.json for trk_mean and trk_max, as stored, without a turn about the Earth's axis; M* = M(58.6,
56.6) has its meridian pair at 32 W; the oblique Lee map has its meridian pair at the seven longitudes from 40 W to 30 W of
oblique_lee_variations.py and at every 10 deg round the circle.

1. The comparisons with the records: opt4_round1.log and opt4_round1.json for the samples of 60 s; opt4_check.log, part 5,
   oblique_lee_start_scan_check.log, part 1, and oblique_lee_longitude_check.log, part 3, for sigma_ls.
2. Fleet mean and maximum in the two evaluations, and sigma_ls less the value on 60 s samples.
3. The smallest and the largest fleet mean and maximum of the oblique Lee map over the seven longitudes and round the circle
   in each evaluation, and the place of M* and of the two end points against these ranges: 0 within the range, otherwise the
   signed distance from its nearer end.
4. The end points and M* less the oblique Lee map at 35 W, in each evaluation.
Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/track_search_end_points_check.py > numerics/conformal/checks/track_search_end_points_check.log
"""
import json
import re

import numpy as np

from numerics import ROOT
from numerics.conformal.checks.oblique_lee_start_scan_check import FLEET, LONS, fleet, report
from numerics.conformal.cone4 import scale
from numerics.conformal.oblique_lee import ObliqueLee
from numerics.conformal.opt4 import REF, Problem, unit
from numerics.conformal.reeval import omm_sats

HERE = ROOT / "conformal"
CIRCLE = list(range(-180, 180, 10))                              # degrees east
SEVEN = [-w for w in LONS]
ENDS = {"end point, track mean": "trk_mean", "end point, track maximum": "trk_max"}
name = lambda w: "0" if w == 0 else f"{abs(w)} {'W' if w < 0 else 'E'}"
read = lambda n: (HERE / n).read_text(encoding="utf-8")


def main():
    stored = json.loads(read("opt4_round1.json"))
    lon = np.array([0, 0, 180 - 56.6, 180 + 56.6]) - 32
    cfg = {"Peirce": REF["Peirce"], "M*, 32 W": unit(np.array([58.6, -58.6, 0, 0]), lon)}
    cfg |= {n: np.array(stored[o][0]["points"]) for n, o in ENDS.items()}
    cfg |= {f"oblique Lee, {name(w)}": ObliqueLee(float(w)).V for w in sorted(set(CIRCLE + SEVEN))}
    pb, sats = Problem(FLEET), omm_sats(FLEET)
    sigma = dict(zip(cfg, fleet(sats, [lambda M, A=A: scale(M, A) for A in cfg.values()], None)))
    samples = {n: np.array([v.mean(), v.max()]) for n, v in ((n, pb.trk_each(A)) for n, A in cfg.items())}
    ok = True

    print("1. comparisons with the records")
    log = read("opt4_round1.log")
    lines = {"Peirce": re.search(r"^Peirce .*$", log, re.M)[0]}
    lines |= {n: log.split(f"== minimize {o}:")[1].split("\n")[1] for n, o in ENDS.items()}
    for n, line in lines.items():
        rec = re.search(r"trk_mean=([\d.]+) trk_max=([\d.]+)", line).groups()
        ok &= report(tuple(f"{x:.3f}" for x in samples[n]) == rec, f"samples of 60 s, {n}: {rec[0]} {rec[1]}, as in opt4_round1.log")
    for n, o in ENDS.items():
        ok &= report(abs(samples[n][("trk_mean", "trk_max").index(o)] - stored[o][0]["value"]) < 1e-9, f"samples of 60 s, {n}: the value stored in opt4_round1.json, within 1e-9")
    part = read("opt4_check.log").split("\n5. ")[1].split("\n6. ")[0]
    for n, label in (("Peirce", "Peirce"), ("M*, 32 W", "M* = M(58.6, 56.6)")):
        rec = re.search(rf"^   {re.escape(label)} .*fleet mean [\d.]+ -> ([\d.]+)   fleet max [\d.]+ -> ([\d.]+)$", part, re.M).groups()
        ok &= report(tuple(f"{x:.4f}" for x in sigma[n]) == rec, f"sigma_ls, {n}: {rec[0]} {rec[1]}, as in opt4_check.log, part 5")
    rows = re.findall(r"^   oblique Lee, (\d\d) W  ([\d.]+) ([\d.]+) ", read("checks/oblique_lee_start_scan_check.log").split("\n2. ")[0], re.M)
    ok &= report(len(rows) == 7 and all(tuple(f"{x:.4f}" for x in sigma[f"oblique Lee, {w} W"]) == (a, b) for w, a, b in rows), "sigma_ls, oblique Lee at the seven longitudes, as in oblique_lee_start_scan_check.log, part 1")
    rows = re.findall(r"^   oblique Lee, (\S+(?: [WE])?) +([\d.]+) ([\d.]+) ", read("checks/oblique_lee_longitude_check.log").split("\n3. ")[1].split("\n4. ")[0], re.M)
    ok &= report(len(rows) == 37 and all(tuple(f"{x:.6f}" for x in sigma[f"oblique Lee, {w}"]) == (a, b) for w, a, b in rows), "sigma_ls, oblique Lee round the circle, as in oblique_lee_longitude_check.log, part 3")

    print("\n2. ln k on samples of 60 s, fleet mean and maximum | sigma_ls on steps of 10 s, fleet mean and maximum | sigma_ls less the first, mean and maximum")
    shown = [n for n in cfg if not n.startswith("oblique")] + [f"oblique Lee, {name(w)}" for w in SEVEN]
    for n in shown:
        a, b = samples[n], sigma[n]
        print(f"   {n:25s} {a[0]:.6f} {a[1]:.6f} | {b[0]:.6f} {b[1]:.6f} | {b[0] - a[0]:+.6f} {b[1] - a[1]:+.6f}")
    gap = np.array([np.abs(sigma[f"oblique Lee, {name(w)}"] - samples[f"oblique Lee, {name(w)}"]) for w in sorted(set(CIRCLE + SEVEN))]).max(0)
    print(f"   oblique Lee at all {len(set(CIRCLE + SEVEN))} longitudes, largest absolute difference: mean {gap[0]:.6f}, maximum {gap[1]:.6f}")

    print("\n3. ranges of the oblique Lee map, and the place of the other configurations: signed distance from the range, mean and maximum")
    for title, values in (("ln k, 60 s", samples), ("sigma_ls, 10 s", sigma)):
        for where, lons in (("seven longitudes", SEVEN), ("circle", CIRCLE)):
            v = np.array([values[f"oblique Lee, {name(w)}"] for w in lons])
            lo, hi = v.min(0), v.max(0)
            print(f"   {title}, {where}: mean {lo[0]:.6f} to {hi[0]:.6f}, width {hi[0] - lo[0]:.6f}; maximum {lo[1]:.6f} to {hi[1]:.6f}, width {hi[1] - lo[1]:.6f}")
            for n in ("M*, 32 W", *ENDS):
                d = np.where(values[n] > hi, values[n] - hi, np.where(values[n] < lo, values[n] - lo, 0.0))
                print(f"      {n:25s} {d[0]:+.6f} {d[1]:+.6f}")

    print("\n4. less the oblique Lee map at 35 W, mean and maximum: ln k on samples of 60 s | sigma_ls on steps of 10 s")
    for n in ("M*, 32 W", *ENDS):
        a, b = samples[n] - samples["oblique Lee, 35 W"], sigma[n] - sigma["oblique Lee, 35 W"]
        print(f"   {n:25s} {a[0]:+.6f} {a[1]:+.6f} | {b[0]:+.6f} {b[1]:+.6f}")
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
