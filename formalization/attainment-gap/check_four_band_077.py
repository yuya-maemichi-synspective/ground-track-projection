#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.3"]
# ///
"""Four cone points in the closed band on 18/25 <= s <= 77/100 (mercator-limit.md, section 6).

The enclosure is that of check_four_band_071.py, run by the loop of check_four_band_072.py with
two parameters of its own:

- the slabs of s: six of width 1/200 from 0.720, seven of width 1/500 from 0.750 and six of
  width 1/1000 from 0.764;
- the cells for an ordinate: from 16 to 256, where check_four_band_071.py has 8 to 128.  With 8
  cells the enclosure of e^{-4|T - t|} for a cell at the edge of the band exceeds the range of
  the integer fields on [0.73, 0.74].

    uv run check_four_band_077.py > check_four_band_077.log
"""

import sys

from check_four_band_072 import main

LEVELS = (16, 32, 64, 128, 256)
SLABS = (
    [(a, a + 5) for a in range(720, 750, 5)]
    + [(a, a + 2) for a in range(750, 764, 2)]
    + [(a, a + 1) for a in range(764, 770)]
)  # in units of 1/1000

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    sys.exit(main(SLABS, LEVELS))
