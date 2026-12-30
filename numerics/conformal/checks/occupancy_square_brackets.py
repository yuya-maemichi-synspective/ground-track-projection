"""Interval-arithmetic brackets for the two zeros of Lambda and for the sign of Gamma at them.

J(s) = pi s Lambda(s) = 2 ln(16 s) - 4 M(s) - 2 pi s + 2 s^2,  M(s) = E ln(1 + s Z) = sum_{k>=1} (-1)^(k+1) s^k E[Z^k] / k,
E[Z^k] = (k-1)!! / k!! for even k and (2/pi) (k-1)!! / k!! for odd k.  For 0 < s < 1 the terms decrease in absolute
value, so the partial sums of even and odd order enclose M.  All quantities are mpmath intervals (mpmath.iv), with
exact rational endpoints for s.  At a zero of Lambda,
Gamma = -24 h0^2 + 22 h0 + h2 (2 pi s - 2 s^2 - 4) - 4 s / pi + 8 s^3 / (3 pi), h0 = 1/(pi s), h2 = h0 (1/s^2 - 2);
it is enclosed over each whole bracket.  Exits nonzero if a sign is not as expected.
"""
import sys
from mpmath import iv, mpf
from numerics.conformal.checks import iv_outward as ivo

iv.dps = 40
N = 60


def moment(k):
    r = iv.mpf(1)
    for j in range(k, 1, -2): r = r * (j - 1) / j
    return r * 2 / iv.pi if k % 2 else r


def M_enclosure(s):
    terms = [(-1) ** (k + 1) * s**k * moment(k) / k for k in range(1, N + 2)]
    even, odd = sum(terms[:N]), sum(terms[:N + 1])                        # N even: lower bound, N + 1 odd: upper bound
    return iv.mpf([even.a, odd.b])


def J(s):
    s = iv.mpf(s); return 2 * ivo.log(16 * s) - 4 * M_enclosure(s) - 2 * iv.pi * s + 2 * s * s


def gamma_critical(s):
    h0 = 1 / (iv.pi * s); h2 = h0 * (1 / s**2 - 2)
    return -24 * h0**2 + 22 * h0 + h2 * (2 * iv.pi * s - 2 * s * s - 4) - 4 * s / iv.pi + 8 * s**3 / (3 * iv.pi)


if __name__ == "__main__":
    ok = True
    for name, pts, signs in (("lower zero", ("9/100", "10/100"), (-1, 1)), ("upper zero", ("69/100", "70/100"), (1, -1))):
        for p, sg in zip(pts, signs):
            a, b = p.split("/"); v = J(iv.mpf(int(a)) / int(b)); good = (v.a > 0) if sg > 0 else (v.b < 0); ok = ok and good
            print(f"{name}: J({p}) in [{float(mpf(v.a)):+.12f}, {float(mpf(v.b)):+.12f}], expected sign {'+' if sg > 0 else '-'}: {'ok' if good else 'FAILED'}")
        lo, hi = (int(q.split("/")[0]) for q in pts); g = gamma_critical(iv.mpf([lo, hi]) / 100)
        want = -1 if name == "lower zero" else 1; good = (g.b < 0) if want < 0 else (g.a > 0); ok = ok and good
        print(f"{name}: the critical form of Gamma over s in [{pts[0]}, {pts[1]}] lies in [{float(mpf(g.a)):+.4f}, {float(mpf(g.b)):+.4f}], expected sign {'+' if want > 0 else '-'}: {'ok' if good else 'FAILED'}")
    sys.exit(0 if ok else 1)
