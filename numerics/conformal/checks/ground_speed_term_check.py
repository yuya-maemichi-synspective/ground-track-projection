"""Floating point: the ground-speed term of report.md, sections 2.3 and 7.2, on every conformal map of the tables of
section 7.1 and on the oblique maps of section 7.2: sigma_ls, the dispersion of ln s = ln k + ln v along a track, less the
dispersion of ln k on the same samples.

The tracks are those of the tables of report.md, section 7: SGP4 from each satellite's own epoch, 24 h, steps of 10 s; the
samples are the midpoints of the steps.  The scales are those of reeval.py: the closed form for four cone points, sec(phi)
for Mercator, and a finite difference of PROJ's forward map for August and Lagrange.  Kavrayskiy VII is not conformal.

1. The five configurations of opt4_check.py, with its cone points, against opt4_check.log, part 5: the smallest and the
   largest difference by satellite, the same for the correlation of ln k with ln v, and the fleet mean and maximum of both
   dispersions.
2. The oblique Lee map with its meridian pair at 35 W against oblique_lee_midpoint_samples_check.log, part 3.
3. Mercator, August and Lagrange: sigma_ls of each satellite against reeval_fleet.md, then the same quantities.
4. The largest absolute difference over the nine maps and the twelve satellites, against the bound of the report.
Each comparison prints PASS or FAIL.
Run from the top of the archive as

    uv run --locked python numerics/conformal/checks/ground_speed_term_check.py > numerics/conformal/checks/ground_speed_term_check.log
"""
import re

import numpy as np

from numerics import ROOT
from numerics.conformal.cone4 import scale, unit
from numerics.conformal.oblique_lee import ObliqueLee
from numerics.conformal.opt4 import REF
from numerics.conformal.reeval import PROJS, midpoints, omm_sats
from numerics.tracks import sample_track

HERE = ROOT / "conformal"
DT = 10.0
TET = float(np.rad2deg(np.arctan(np.sqrt(2))))                                  # 54.7356 deg
BOUND = 0.005                                                                   # report.md, sections 2.3 and 7.2
good = []


def report(ok, text):
    good.append(bool(ok))
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)


def recorded(name, pattern):
    found = re.findall(pattern, (HERE / name).read_text(encoding="utf-8"), re.M)
    assert len(found) == 1, (name, pattern, len(found))
    return found[0]


def family(alpha, beta, east=328.0):
    """M(alpha, beta) with its meridian pair at the longitude `east`, as in opt4_check.py"""
    return unit(np.array([alpha, -alpha, 0.0, 0.0]), np.array([0.0, 0.0, 180.0 - beta, 180.0 + beta]) + east)


def main():
    sats = omm_sats(str(HERE / "fleet_2026-12-07.json"))
    tracks = [sample_track(s, 24 * 3600, DT) for s in sats]
    steps = [midpoints(t.lat_deg, t.lon_deg) for t in tracks]                  # ends, midpoints, ground arcs
    lnv = [np.log(arc / DT) for _, _, arc in steps]
    print(f"{len(sats)} satellites, {sum(len(x) for x in lnv)} steps")
    largest = {}

    def term(name, lnk):
        """by satellite: std ln k, std ln s, correlation of ln k with ln v"""
        assert all(np.isfinite(x).all() for x in lnk), name
        v = np.array([(np.std(k), np.std(k + g), np.corrcoef(k, g)[0, 1]) for k, g in zip(lnk, lnv)])
        largest[name] = (np.abs(v[:, 1] - v[:, 0]).max(), sats[int(np.abs(v[:, 1] - v[:, 0]).argmax())].name)
        return v

    def text(v, n):
        d = v[:, 1] - v[:, 0]
        return ((f"{d.min():+.{n}f}", f"{d.max():+.{n}f}"), (f"{v[:, 2].min():+.2f}", f"{v[:, 2].max():+.2f}"),
                (f"{v[:, 0].mean():.{n}f}", f"{v[:, 1].mean():.{n}f}", f"{v[:, 0].max():.{n}f}", f"{v[:, 1].max():.{n}f}"))

    def show(name, v):
        d, c, f = text(v, 6)
        print(f"   {name:28s} {d[0]} to {d[1]} | {c[0]} to {c[1]} | {f[0]} -> {f[1]} ; {f[2]} -> {f[3]}")

    print("\n1. sigma(ln s) - sigma(ln k) by satellite | correlation of ln k with ln v | fleet mean ; fleet maximum of sigma(ln k) -> sigma(ln s)")
    five = {**{name: REF[name] for name in ("Peirce", "Lee edge-up", "Lee vertex-up")},
            "M* = M(58.6, 56.6)": family(58.6, 56.6), "M regular = M(54.74, 54.74)": family(TET, TET)}
    for name, A in five.items():
        v = term(name, [np.log(scale(M, A)) for _, M, _ in steps])
        show(name, v)
        rec = recorded("opt4_check.log", rf"^   {re.escape(name)} +sigma\(ln s\) - sigma\(ln k\): (\S+) \.\. (\S+)   corr\(ln k, ln v\): (\S+) \.\. (\S+)"
                                         r"   fleet mean (\S+) -> (\S+)   fleet max (\S+) -> (\S+)$")
        d, c, f = text(v, 4)
        report(d + c + f == rec, f"recorded {rec[0]} to {rec[1]} | {rec[2]} to {rec[3]} | {rec[4]} -> {rec[5]} ; {rec[6]} -> {rec[7]}")

    print("\n2. the oblique Lee map with its meridian pair at 35 W")
    A = ObliqueLee(-35.0).V
    v = term("oblique Lee, 35 W", [np.log(scale(M, A)) for _, M, _ in steps])
    show("oblique Lee, 35 W", v)
    log = "checks/oblique_lee_midpoint_samples_check.log"
    rec = recorded(log, r"^   oblique Lee, 35 W, ln s minus ln k by satellite: (\S+) to (\S+)$") + recorded(log, r"^   oblique Lee, 35 W  (\S+) -> (\S+) ; (\S+) -> (\S+)$")
    d, _, f = text(v, 6)
    report(d + f == rec, f"recorded {rec[0]} to {rec[1]} | {rec[2]} -> {rec[3]} ; {rec[4]} -> {rec[5]}")

    print("\n3. the other conformal maps of the tables of section 7.1")
    table = [[c.strip() for c in l.strip("|").split("|")] for l in (HERE / "reeval_fleet.md").read_text(encoding="utf-8").split("\n") if l.startswith("|")]
    for name in ("Mercator", "August", "Lagrange"):
        s = [PROJS[name][0](t.lat_deg, t.lon_deg, DT)[0] for t in tracks]
        v = term(name, [np.log(x) - g for x, g in zip(s, lnv)])
        show(name, v)
        col = table[0].index(name)
        rec = {r[0]: r[col].split(" / ")[0] for r in table if r[0].startswith("STRIX-")}
        report(len(rec) == len(sats) and all(f"{x:.3f}" == rec[q.name] for x, q in zip(v[:, 1], sats)), f"sigma_ls of the {len(rec)} satellites as in reeval_fleet.md")

    print("\n4. the largest absolute difference on each map, and its satellite")
    for name, (d, sat) in largest.items():
        print(f"   {name:28s} {d:.6f}  {sat}")
    name = max(largest, key=lambda n: largest[n][0])
    report(largest[name][0] <= BOUND, f"at most {BOUND} on the {len(largest)} maps; the largest is {largest[name][0]:.6f}, on {name}")
    print("\nPASS" if all(good) else "\nFAIL")
    raise SystemExit(0 if all(good) else 1)


if __name__ == "__main__":
    main()
