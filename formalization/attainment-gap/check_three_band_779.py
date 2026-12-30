#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.3"]
# ///
"""Three cone points in the closed band on 77/100 <= s <= 779/1000 (mercator-limit.md, section 5).

The enclosure is that of check_three_band_077.py with three_band_077_cover.cpp; both are imported or read and left as
they are.  This file supplies four parameters:

- the anchors of s: 0.770 to 0.778 in steps of 1/1000, then 0.7785 and 0.779;
- the margin 2^-12 where check_three_band_077.py has 2^-10;
- the bounds 32 and 860 of the second derivatives of the finite sum in a band phase and in s, which hold for
  77/100 <= s <= 779/1000, where check_three_band_077.py has 80 and 1200.

    uv run check_three_band_779.py > check_three_band_779.log
"""

import re
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path

import flint
import numpy as np
from flint import arb

import check_three_band_077 as base
import derived

ANCHORS = [*range(7700, 7781, 10), 7785, 7790]  # in units of 1/10000
SHIFT = 12  # the margin is 2^-SHIFT
PHASE, INCLINATION = 32, 860
UNITS = 1 << (30 - SHIFT)  # the margin in the units 2^-30 of the cover

CHANGES = [
    ("BS/1024", f"(BS>>{SHIFT})", 2),
    ("slab_loss(1200*square(", f"slab_loss({INCLINATION}*square(", 1),
    ("I penalty=slab_loss+80*square(", f"I penalty=slab_loss+{PHASE}*square(", 1),
]


def run():
    if not __debug__ or sys.byteorder != "little":
        raise RuntimeError("Use a little-endian Python with assertions enabled")
    flint.ctx.prec = 96
    start = time.monotonic()
    derived.banner(np, flint)
    print(
        f"kappa=3 modes=20 phase_cells={base.J} margin=2^-{SHIFT} second_derivatives={PHASE},{INCLINATION}",
        flush=True,
    )
    assert ANCHORS[0] == 7700 and ANCHORS[-1] == 7790
    critical = arb("0.778818")  # s_e to six places; the range of the cover extends beyond it
    assert critical < arb(ANCHORS[-1]) / 10000
    totals = {"leaves": 0, "vertices": 0, "angular_cells": 0}
    minimum = None
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        binary = derived.build(Path(base.__file__).with_name("three_band_077_cover.cpp"), CHANGES, work)
        common = work / "common"
        base.common_tables(common)
        sine = [(arb.pi() * (arb(i) / base.J - arb(1) / 2)).sin() for i in range(base.J + 1)]
        for i, k in enumerate(ANCHORS):
            neighbours = [ANCHORS[m] for m in (i - 1, i + 1) if 0 <= m < len(ANCHORS)]
            width = max(abs(k - m) for m in neighbours)
            data = work / "anchor"
            base.anchor_table(data, k, sine)
            result = subprocess.run(
                [str(binary), str(common), str(data), str(k), str(width)],
                check=True, text=True, stdout=subprocess.PIPE,
            )  # fmt: skip
            print(result.stdout, end="", flush=True)
            counts = {name: int(value) for name, value in re.findall(r"(\w+)=(\d+)", result.stdout)}
            assert counts["unresolved"] == 0 and counts["min_units"] > UNITS
            for name in totals:
                totals[name] += counts[name]
            minimum = counts["min_units"] if minimum is None else min(minimum, counts["min_units"])
    print(
        f"anchor_leaves={totals['leaves']} vertices={totals['vertices']} "
        f"angular_cells={totals['angular_cells']} minimum={minimum}/2^30",
        flush=True,
    )
    print(
        f"closed_slabs={len(ANCHORS) - 1} uniform_gap=1/{1 << SHIFT} unresolved=0 "
        f"runtime_seconds={time.monotonic() - start:.3f}",
        flush=True,
    )


if __name__ == "__main__":
    try:
        run()
    except Exception:  # noqa: BLE001  any failure is reported as FAIL, as in the imported program
        traceback.print_exc()
        print("FAIL", flush=True)
        sys.exit(1)
    print("PASS", flush=True)
