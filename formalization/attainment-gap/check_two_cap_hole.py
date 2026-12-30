#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.3"]
# ///
"""Two cone points in the closed band and one in each cap on 973/1250 <= s <= 779/1000, outside a neighbourhood of
the band points of the minimizer of the equatorial-pair family (identification.md, section 2).

The enclosure is that of check_two_cap_gram.py, run by main() of check_two_cap_three_modes.py, with a hole: for band
points with both phases within 128 cells of the equator, |U| <= pi/32, the bound is taken on the cells of the
longitude difference outside [21 pi/32, 24 pi/32] only.  A vertex then has two values, one for all longitude
differences and one for those outside the hole; a rectangle of band points inside the hole is accepted on the second,
any other on the first.  The anchors of s are 0.7784 to 0.7790 in steps of 1/10000 and the margin is 2^-18.

    uv run check_two_cap_hole.py > check_two_cap_hole.log
"""

import sys

from check_two_cap_three_modes import main

ANCHORS = list(range(7784, 7791))  # in units of 1/10000
SHIFT = 18  # the margin is 2^-SHIFT
ROUNDS = 1
HOLE = (128, 21, 24)

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    sys.exit(main(ANCHORS, SHIFT, ROUNDS, HOLE))
