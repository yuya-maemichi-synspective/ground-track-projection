"""exp, log and atan2 on mpmath intervals, with both ends moved outward.

mpmath 1.3.0 obtains each end of iv.exp, iv.log and iv.atan2 by rounding an approximation of that end in its own
direction; the error of the approximation is not added to the end. The functions below multiply the result of mpmath
by [1 - 2^(1 - p), 1 + 2^(1 - p)] in interval arithmetic, where p = iv.prec is the precision in force at the call.
Each nonzero finite end moves outward by at least one unit in its last place, and no end changes sign.

The result encloses the function provided the approximation of mpmath is within one unit in the last place of the
value, at the precision in force. That is a premise about mpmath, stated here and not proved.
"""
from mpmath import iv


def outward(x):
    """the interval x with each end moved outward by at least one unit in its last place"""
    unit = iv.mpf(2) ** (1 - iv.prec)
    return x * (1 + iv.mpf([-1, 1]) * unit)


def exp(x): return outward(iv.exp(x))
def log(x): return outward(iv.log(x))
def atan2(y, x): return outward(iv.atan2(y, x))


ln = log
