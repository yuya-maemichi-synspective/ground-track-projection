"""Floating point: F_mean at the configuration with the lowest F_max that the search by signature finds for the signature
2222 (report.md, section 7.2), with six decimals.

signatures_fleet_check.log gives two of the three best end points of this search the same F_max in four decimals, 0.1948, with
different values of F_mean, so it does not name the one with the lowest F_max.  The search is that of
signatures_fleet_check.py for this signature and objective, from the same starts; the three best end points are evaluated on
the grid 720 by 1440, as there.

1. The three best end points on that grid, against signatures_fleet_check.log, part 2.
2. The one with the lowest F_max, against part 3 of that log.
Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/signature_2222_maximum_check.py > numerics/conformal/checks/signature_2222_maximum_check.log
"""
import re

import numpy as np

from numerics import ROOT
from numerics.conformal.checks.signatures_fleet_check import FINE, SIG, STARTS, objectives, report, search


def main():
    log, w, ok = (ROOT / "conformal/checks/signatures_fleet_check.log").read_text(encoding="utf-8"), SIG["2222"], True
    rng = np.random.default_rng(0)
    for _ in range(STARTS):                                       # the starts of the search for F_mean before this one
        rng.uniform(-1, 1, len(w))
        rng.uniform(-np.pi, np.pi, len(w) - 1)
    ends = search(w, 1, rng)[:3]
    fine = [objectives(la, lo, w, FINE) for _, la, lo in ends]
    print("1. the three best end points: coarse grid; F_mean / F_max on the grid 720 by 1440")
    recorded = re.findall(r"^      coarse ([\d.]+); fine ([\d.]+) / ([\d.]+);", log.split("   2222 F_max:")[1].split("   333 F_mean:")[0], re.M)
    for (c, _, _), (a, b), rec in zip(ends, fine, recorded, strict=True):
        ok &= report((f"{c:.4f}", f"{a:.4f}", f"{b:.4f}") == rec, f"{c:.6f}; {a:.6f} / {b:.6f}, recorded {rec[0]}; {rec[1]} / {rec[2]}")
    j = int(np.argmin([b for _, b in fine]))
    print("\n2. the end point with the lowest F_max on the grid 720 by 1440")
    print(f"   number {j + 1} of the three: F_mean {fine[j][0]:.6f}   F_max {fine[j][1]:.6f}")
    rec, = re.findall(r"^   2222 +0\.500 0\.500 0\.500 0\.500 +[\d.]+ +([\d.]+)$", log.split("\n3. ")[1], re.M)
    ok &= report(f"{fine[j][1]:.4f}" == rec, f"F_max as in signatures_fleet_check.log, part 3: {rec}")
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
