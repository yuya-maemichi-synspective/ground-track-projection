#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.3"]
# ///
"""Two cone points in the closed band and one in each cap on 311/400 <= s <= 973/1250 (mercator-limit.md, section 4).

The enclosure is that of check_two_cap_three_modes.py, run by its main() with three parameters of its own:

- the anchors of s: 0.7775 to 0.7784 in steps of 1/10000;
- the margin 2^-18;
- one round of the coupling of the two caps in two_cap_three_modes_fragment.cpp, which uses the Gram matrix of the two
  cap functions of a mode where the bound with q_n alone uses its smallest eigenvalue.

    uv run check_two_cap_gram.py > check_two_cap_gram.log
"""

import sys

from check_two_cap_three_modes import main

ANCHORS = list(range(7775, 7785))  # in units of 1/10000
SHIFT = 18  # the margin is 2^-SHIFT
ROUNDS = 1

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    sys.exit(main(ANCHORS, SHIFT, ROUNDS))
