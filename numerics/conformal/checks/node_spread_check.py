"""Floating point: the spread over the node of the values tabulated by inclination (report.md, sections 2.2 and 6.3).

The orbits, the maps and the two measures are those of the sweep of reeval.py: circular orbits at 500 km, six nodes 60 deg
apart, 24 h at 10 s steps.  The spread is the standard deviation of sigma_ls and of CV_eps over the six nodes.
reeval_sweep.md records the means at the thirteen inclinations and, for each map, the largest spread over the inclinations of
15 deg and above; here the spread is given at each inclination, 0, 2 and 5 deg included.

1. The means at the thirteen inclinations and the largest spreads from 15 deg up, against reeval_sweep.md.
2. The spread of sigma_ls and CV_eps at each inclination, for the seven maps.
3. For each map the largest spread over 0, 2 and 5 deg, over 15 deg and above, and over all; and the same over the maps other
   than Lee vertex-up.
Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/node_spread_check.py > numerics/conformal/checks/node_spread_check.log
"""
import numpy as np

from numerics import ROOT
from numerics.conformal.reeval import PROJS, metrics
from numerics.tracks import sample_track, satellite_from_elements

INCS, NODES, DT = (0, 2, 5, 15, 30, 45, 55, 65, 75, 82.6, 87, 90, 97.4), range(0, 360, 60), 10.0
LOW = [i for i, x in enumerate(INCS) if x < 15]
HIGH = [i for i, x in enumerate(INCS) if x >= 15]


def report(ok, text):
    print(("   PASS  " if ok else "   FAIL  ") + text, flush=True)
    return bool(ok)


def main():
    names, ok = list(PROJS), True
    v = np.array([[[metrics(n, t.lat_deg, t.lon_deg, DT)[:2] for n in names]
                   for t in (sample_track(satellite_from_elements("s", 500, inc, node), 24 * 3600, DT) for node in NODES)] for inc in INCS])
    mean, spread = v.mean(1), v.std(1)                                     # inclination, map, measure
    text = (ROOT / "conformal/reeval_sweep.md").read_text(encoding="utf-8")
    print("1. against reeval_sweep.md")
    for i, inc in enumerate(INCS):
        row = f"| {inc} | " + " | ".join(f"{a:.3f} / {b:.3f}" for a, b in mean[i]) + " |"
        ok &= report(row in text.split("\n"), f"the row of means at {inc} deg")
    for j, n in enumerate(names):
        a, b = spread[HIGH, j].max(0)
        ok &= report(f"  {n}: {a:.4f} / {b:.4f}" in text.split("\n"), f"largest spread from 15 deg up, {n}: {a:.4f} / {b:.4f}")

    print("\n2. spread over the six nodes, sigma_ls / CV_eps")
    print("   i [deg] | " + " | ".join(names))
    for i, inc in enumerate(INCS):
        print(f"   {inc:7} | " + " | ".join(f"{a:.6f} / {b:.6f}" for a, b in spread[i]))

    print("\n3. largest spread, sigma_ls / CV_eps: at 0, 2 and 5 deg | from 15 deg up | at all thirteen")
    parts = (LOW, HIGH, LOW + HIGH)
    for j, n in enumerate(names):
        print(f"   {n:27s} " + " | ".join(f"{a:.6f} / {b:.6f}" for a, b in (spread[p, j].max(0) for p in parts)))
    others = [j for j, n in enumerate(names) if n != "Lee vertex-up"]
    print(f"   {'all but Lee vertex-up':27s} " + " | ".join(f"{a:.6f} / {b:.6f}" for a, b in (spread[p][:, others].max((0, 1)) for p in parts)))
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
