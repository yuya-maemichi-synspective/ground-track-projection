#!/usr/bin/env python3
r"""Ball arithmetic (Arb through python-flint): the variance of one member of the pole-triangle family at s = 23/25,
as an upper bound of the minimum of the variance over p2 configurations at this s.

The member: three cone points on the parallel with tanh(t) = s XI, 120 degrees apart, the fourth at the pole of the
other hemisphere.  With T = artanh(s sin U), U uniform on (-pi/2, pi/2), r = exp(-|T - t|) and
f = 3/4 |T - t| + 1/4 T - ln cosh T (the pole point contributes 1/4 T and a constant, and nothing to the modes),

    V = Var f + 1/8 E Li2(r^6),

since the sum over the nine ordered pairs of the three band points of Re Li2(r^2 e^{i(lam_j - lam_l)}) is
3 Li2(r^2) + 6 Re Li2(r^2 e^{2 pi i / 3}) = Li2(r^6).  The two pieces of the phase are integrated by Arb's rigorous
integrator; where r reaches 1 a piece of the phase of length CUT is left out on each side and bounded by
pi^2 / 6 times its mass CUT / pi.  The program requires V < V_REF.
"""
import sys
from flint import arb, acb, ctx
ctx.prec = 128
S, XI, V_REF = arb(23) / 25, arb(3677) / 10000, arb("0.0270943")
CUT = arb(2) ** -70
OPT = dict(rel_tol=arb(2) ** -90, abs_tol=arb(2) ** -90, eval_limit=10 ** 6, depth_limit=400)

def integral(fn, lo, hi):
    v = acb.integral(lambda z, analytic: fn(z, analytic), acb(lo), acb(hi), **OPT)
    assert abs(v.imag.mid()) < 1e-25
    return v.real / arb.pi()

def main():
    t = (S * XI).atanh(); Ut = XI.asin()
    X = lambda z: S * z.sin()
    T = lambda z, an: (((1 + X(z)) / (1 - X(z))).log(analytic=an)) / 2
    lncosh = lambda z, an: -(((1 - X(z)) * (1 + X(z))).log(analytic=an)) / 2
    def f(z, an, sign):      # sign = +1 where T > t
        return arb(3) / 4 * sign * (T(z, an) - t) + T(z, an) / 4 - lncosh(z, an)
    def li(z, an, sign):
        w = (-6 * sign * (T(z, an) - t)).exp()
        if an and not ((w.real < 1) or (w.imag > 0) or (w.imag < 0)): return acb("nan")
        return w.polylog(2)
    half = arb.pi() / 2
    pieces = [(-half, Ut, -1), (Ut, half, 1)]
    m1 = sum(integral(lambda z, an, sg=sg: f(z, an, sg), lo, hi) for lo, hi, sg in pieces)
    m2 = sum(integral(lambda z, an, sg=sg: f(z, an, sg) ** 2, lo, hi) for lo, hi, sg in pieces)
    L = integral(lambda z, an: li(z, an, -1), -half, Ut - CUT) + integral(lambda z, an: li(z, an, 1), Ut + CUT, half)
    L = L + arb(0).union(arb.pi() * arb.pi() / 6 * 2 * CUT / arb.pi())
    V = m2 - m1 * m1 + L / 8
    print("s = 23/25, XI = 3677/10000, latitude of the parallel", (S * XI).asin().__mul__(180 / arb.pi()).str(8), "deg")
    print("Var f", (m2 - m1 * m1).str(20), " E Li2(r^6)", L.str(20))
    print("V", V.str(22)); print("V_REF", V_REF.str(12))
    ok = V < V_REF; print("PASS" if ok else "FAIL"); return 0 if ok else 1

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    sys.exit(main())
