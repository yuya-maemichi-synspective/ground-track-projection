#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.3"]
# ///
"""Four cone points in the closed band on 71/100 <= s <= 18/25 (mercator-limit.md, section 6).

The enclosure is that of check_four_band_071.py, which is imported and left as it is.  This file
supplies the slabs of s; run() below is the loop of that program's run() over a list of slabs.

    uv run check_four_band_072.py > check_four_band_072.log
"""

import itertools
import platform
import sys
import tempfile
import time
import traceback

import flint
import numpy as np

import check_four_band_071 as base

SLABS = [(710, 720)]  # in units of 1/1000


def run(slabs, levels=None):
    """Cover the slabs with base.cover; `levels` replaces the cells for an ordinate if given."""
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    if levels is not None:
        base.LEVELS = levels
    K, P, M = base.K, base.P, base.M
    assert K == 2**14 and P == 256 and M % 2 == 0
    assert 6 * 8 * K * K < 2**63 and 2 * P**2 * (2 * K) ** 2 < 2**63
    assert all(b == 2 * a for a, b in itertools.pairwise(base.LEVELS))
    assert all(hi == lo2 for (_, hi), (lo2, _) in itertools.pairwise(slabs))
    flint.ctx.prec = 96
    start = time.monotonic()
    print(
        "Python", platform.python_version(), "NumPy", np.__version__,
        "python-flint", flint.__version__, "FLINT", flint.__FLINT_VERSION__,
        platform.platform(), flush=True,
    )  # fmt: skip
    print(
        f"kappa=4 modes=4 panels={P} angles={M} field_scale={K} bits={flint.ctx.prec}", flush=True
    )
    results = []
    with tempfile.TemporaryDirectory() as directory:
        routine = base.native_minimum(directory)
        for lo, hi in slabs:
            result = base.cover(lo, hi, routine)
            results.append(result)
            if result[2]:
                break
    zonal, angular, unresolved = (sum(r[i] for r in results) for i in range(3))
    lower = min((r[3] for r in results if r[3] is not None), default=0)
    print(
        f"coverage=[{slabs[0][0]}/1000,{hi}/1000] slabs={len(results)} zonal={zonal} "
        f"angular={angular} longitude_cells_covered={angular * M**3} unresolved={unresolved} "
        f"minimum={lower}/{K * K} runtime_seconds={time.monotonic() - start:.3f}",
        flush=True,
    )
    return not unresolved and len(results) == len(slabs) and lower > 0


def main(slabs, levels=None):
    try:
        success = run(slabs, levels)
    except Exception:  # noqa: BLE001  any failure is reported as FAIL, as in the imported program
        traceback.print_exc()
        success = False
    print("PASS" if success else "FAIL", flush=True)
    return 0 if success else 1


if __name__ == "__main__":
    sys.exit(main(SLABS))
