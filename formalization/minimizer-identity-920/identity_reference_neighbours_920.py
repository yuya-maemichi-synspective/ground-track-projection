"""Ball arithmetic: at s = 23/25 the variance of the pole-triangle member with its parallel at xi is larger at
xi = 3660/10000 and at 3694/10000 than at 3677/10000, and the three ordinates t = artanh(s xi) lie within 0.002 of
the middle one. So the variance of the family has an interior minimum on a segment of the box of
identity_local_920.py (minimizers-at-23-25.md, section 2, statement 5).

The variance is evaluated by identity_reference_920.py, read as text beside this file, with two replacements,
each required to occur once: the value of XI, and the last line of main(), which returns the enclosure in place of
the comparison with V_REF.

    uv run --locked python identity_reference_neighbours_920.py > identity_reference_neighbours_920.log
"""
import sys
from pathlib import Path

from flint import arb

SOURCE = Path(__file__).with_name("identity_reference_920.py").read_text()
VALUE = 'arb(3677) / 10000, arb("0.0270943")'
LAST = 'ok = V < V_REF; print("PASS" if ok else "FAIL"); return 0 if ok else 1'


def variance(numerator):
    assert SOURCE.count(VALUE) == 1 and SOURCE.count(LAST) == 1
    text = SOURCE.replace(VALUE, f'arb({numerator}) / 10000, arb("0.0270943")').replace(LAST, "return V")
    text = text.replace('if __name__ == "__main__":', "if False:")
    scope = {"__name__": "reference"}
    exec(compile(text, "identity_reference_920.py", "exec"), scope)
    return scope["main"]()


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    s = arb(23) / 25; low, mid, high = (variance(n) for n in (3660, 3677, 3694))
    t = [(s * arb(n) / 10000).atanh() for n in (3660, 3677, 3694)]
    print("V at xi = 0.3660:", low.str(20)); print("V at xi = 0.3677:", mid.str(20)); print("V at xi = 0.3694:", high.str(20))
    print("t - t_0:", (t[0] - t[1]).str(8), (t[2] - t[1]).str(8))
    ok = bool(low > mid) and bool(high > mid) and bool(abs(t[0] - t[1]) < arb("0.002")) and bool(abs(t[2] - t[1]) < arb("0.002"))
    print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
