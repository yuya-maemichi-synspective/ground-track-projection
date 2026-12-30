#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.3"]
# ///
"""Three cone points in the closed band on 71/100 <= s <= 18/25 (mercator-limit.md, section 5).

The enclosure is that of check_three_band_071.py, which is imported and left as it is.  This file
supplies two parameters: ten slabs of s of width 1/1000, and 96 cells for an ordinate where
check_three_band_071.py has 56.  With 64 cells and slabs of width 1/500 the cover does not close on
[0.718, 0.720].  run() below is the loop of that program's main() over these slabs.

    uv run check_three_band_072.py > check_three_band_072.log
"""

import platform
import sys
import time
import traceback

import flint
import numpy as np
from flint import arb

import check_three_band_071 as base

LATITUDES = 96
SLABS = [(i, i + 1) for i in range(710, 720)]  # in units of 1/1000
LABEL = "[71/100,18/25]"


def run():
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled")
    base.LATITUDES = LATITUDES
    flint.ctx.prec = 96
    base.PI = arb.pi()
    print(
        "Python", platform.python_version(), "python-flint", flint.__version__,
        "FLINT", flint.__FLINT_VERSION__, "NumPy", np.__version__, platform.platform(),
        flush=True,
    )  # fmt: skip
    print(
        "kappa=3 panels", base.PANELS, "latitude cells", base.LATITUDES,
        "angle cells per circle", base.ANGLES, "modes", base.MODES,
        "Arb bits", flint.ctx.prec, "unit 1/" + str(base.GRAM_SCALE),
        flush=True,
    )  # fmt: skip
    start = time.monotonic()
    results = [base.cover(lo, hi) for lo, hi in SLABS]
    minimum = min(r[0] for r in results)
    failed = sum(r[1] for r in results)
    leaves = sum(r[2] + base.ANGLES**2 * r[3] for r in results)
    print(
        f"coverage={LABEL} slabs={len(results)} leaves={leaves} unresolved={failed} "
        f"minimum={minimum}/{base.GRAM_SCALE} runtime_seconds={time.monotonic() - start:.3f}",
        flush=True,
    )
    return failed == 0 and minimum > 0


if __name__ == "__main__":
    try:
        ok = run()
    except Exception:  # noqa: BLE001  any failure is reported as FAIL, as in the imported program
        traceback.print_exc()
        ok = False
    print("PASS" if ok else "FAIL", flush=True)
    sys.exit(0 if ok else 1)
