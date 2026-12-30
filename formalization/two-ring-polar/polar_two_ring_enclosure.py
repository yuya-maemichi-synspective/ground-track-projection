"""Ball arithmetic (Arb through python-flint): the variance of the two-ring family for the polar orbit, its derivative
in the Mercator ordinate a of the rings, a bracket of its stationary point and an enclosure of its minimum.

With Y = |T| of density (2/pi) sech Y on Y > 0, mu = max(Y, a) and g = mu - ln cosh Y (two-ring-family.md, section 7),
    V(a)  = Var g + 1/8 E[Li2(e^{-4|Y-a|}) + Li2(e^{-4(Y+a)})] + 1/4 E Li2(-e^{-4 mu}),
    V'(a) = 2 Cov(g, 1[Y<a]) + 1/2 E[sgn(a-Y) ln(1 - e^{-4|Y-a|})] + 1/2 E ln(1 - e^{-4(Y+a)}) + P(Y<a) ln(1 + e^{-4a}).
Integrals over Y > a are taken in x = e^{-Y}, where the measure is (4/pi) dx / (1 + x^2). In V' the term with the
logarithmic singularity is taken in d = |Y - a|, where the two sides combine to a bounded integrand.
The bracket: V'(lo) < 0 < V'(hi). The family has one stationary point for the polar orbit (two-ring-family.md,
section 6), so it lies in (lo, hi). The minimum is enclosed by V(mid) and a bound of |V'| on [lo, hi] taken from
V' at a ball that contains [lo, hi]."""
import sys
from fractions import Fraction as Fr
from flint import arb, acb, ctx
ctx.prec = 128
PI = arb.pi()
CUT = arb(2)**-70
def exact(x): man, exp = x.man_exp(); return Fr(int(man)) * Fr(2) ** int(exp)      # the value of an exact ball
def decimal(q, places, up, scientific=False):
    """the rational q in decimal, rounded up if `up` and down otherwise, with `places` digits after the point"""
    q = Fr(q); e = 0
    if scientific and q:
        while abs(q) >= Fr(10) ** (e + 1): e += 1
        while abs(q) < Fr(10) ** e: e -= 1
    n = q * Fr(10) ** (places - e); n = -(-n.numerator // n.denominator) if up else n.numerator // n.denominator
    if scientific and abs(n) == 10 ** (places + 1): n //= 10; e += 1
    digits = str(abs(n)).rjust(places + 1, "0"); text = ("-" if n < 0 else "") + digits[:-places] + "." + digits[-places:]
    return text + f"e{e:+03d}" if scientific else text
OPT = dict(rel_tol=arb(2)**-90, abs_tol=arb(2)**-90, eval_limit=10**6, depth_limit=400)

def integral(fn, lo, hi):
    v = acb.integral(lambda z, analytic: fn(z, analytic), acb(lo), acb(hi), **OPT)
    assert v.imag.contains(0) or abs(v.imag.mid()) < 1e-25
    return v.real

def li2(z, analytic):
    # dilogarithm off its cut [1, oo); a ball that meets the cut is rejected, which makes the integrator bisect
    if analytic and not ((z.real < 1) or (z.imag > 0) or (z.imag < 0)): return acb("nan")
    return z.polylog(2)

def log(z, analytic): return z.log(analytic=analytic)

def moments(a):
    """P(Y<a), E g, E g^2, E[g; Y<a] and the three dilogarithm expectations"""
    ea = (-a).exp(); ln2 = arb(2).log()
    dens = lambda Y: 2 / (PI * Y.cosh())
    # Y in [0, a]: g = a - ln cosh Y ; Y > a, x = e^{-Y} in [0, e^{-a}]: g = ln 2 - ln(1 + x^2)
    low = lambda p: integral(lambda Y, an: dens(Y) * (a - log(Y.cosh(), an))**p, 0, a)
    up = lambda p: integral(lambda x, an: 4 / (PI * (1 + x * x)) * (ln2 - log(1 + x * x, an))**p, 0, ea)
    P = low(0); g1l = low(1); m1 = g1l + up(1); m2 = low(2) + up(2)
    # the argument of the dilogarithm reaches 1 at Y = a; a piece of length CUT on each side is left out, on which
    # 0 <= Li2 <= pi^2/6 and the two densities are at most 2/pi and 4/pi
    A = integral(lambda Y, an: dens(Y) * li2((-4 * (a - Y)).exp(), an), 0, a - CUT) \
      + integral(lambda x, an: 4 / (PI * (1 + x * x)) * li2(x**4 * (4 * a).exp(), an), 0, ea - CUT)
    A = A + (arb(0).union(PI * PI / 6 * 6 / PI * CUT))
    B = integral(lambda Y, an: dens(Y) * li2((-4 * (a + Y)).exp(), an), 0, a) \
      + integral(lambda x, an: 4 / (PI * (1 + x * x)) * li2(x**4 * (-4 * a).exp(), an), 0, ea)
    C = P * acb(-(-4 * a).exp()).polylog(2).real + integral(lambda x, an: 4 / (PI * (1 + x * x)) * li2(-x**4, an), 0, ea)
    return P, m1, m2, g1l, A, B, C

def V(a):
    P, m1, m2, g1l, A, B, C = moments(a)
    return m2 - m1 * m1 + (A + B) / 8 + C / 4

def dV(a):
    P, m1, m2, g1l, A, B, C = moments(a)
    ea = (-a).exp()
    h = lambda Y: 2 / (PI * Y.cosh())
    def near(d, an): return log(1 - (-4 * d).exp(), an) * (h(a - d) - h(a + d))
    # E[sgn(a-Y) ln(1-e^{-4|Y-a|})] = int_0^a ln(1-e^{-4d}) (h(a-d) - h(a+d)) dd - int_a^oo ln(1-e^{-4d}) h(a+d) dd
    eps = arb(2)**-60
    S1 = integral(near, eps, a)
    # on [0, eps]: |ln(1 - e^{-4d})| <= |ln(2 d)| for 0 < d < 1/8 and |h(a-d) - h(a+d)| <= 2 d sup|h'| <= 2 d (2/pi)
    cut = (4 / PI) * (eps * eps / 2) * (abs((2 * eps).log()) + arb(1) / 2)
    S1 = S1 + arb(0, cut.upper())
    S2 = integral(lambda x, an: log(1 - x**4, an) * 2 / (PI * (a.exp() + ea * x * x)) * 2, 0, ea)
    T2 = integral(lambda Y, an: h(Y) * log(1 - (-4 * (a + Y)).exp(), an), 0, a) \
       + integral(lambda x, an: 4 / (PI * (1 + x * x)) * log(1 - x**4 * (-4 * a).exp(), an), 0, ea)
    return 2 * (g1l - m1 * P) + (S1 - S2) / 2 + T2 / 2 + P * (1 + (-4 * a).exp()).log()

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    import flint, time
    t0 = time.time()
    print("python-flint", flint.__version__, "precision", ctx.prec)
    gd_inv = lambda deg: (arb(deg) * PI / 180).sin().atanh()
    lo, hi = gd_inv(arb("35.9032529")), gd_inv(arb("35.9032530"))
    dlo, dhi = dV(lo), dV(hi)
    print("V' at the ring latitude 35.9032529 deg:", dlo.str(12)); print("V' at the ring latitude 35.9032530 deg:", dhi.str(12))
    ok = (dlo < 0) and (dhi > 0)
    mid = (lo + hi) / 2; Vm = V(mid)
    print("V at the middle:", Vm.str(22))
    whole = dV(lo.union(hi)); print("V' on a ball that contains the bracket:", whole.str(8))
    slope = abs(whole).upper()
    width = (hi - lo).upper()
    print("bracket width in the ordinate: %s, |V'| on it at most %s" % (decimal(exact(width), 3, True, True), decimal(exact(slope), 3, True, True)))
    E_hi = Vm.upper(); E_lo = Vm.lower() - slope * width
    print("minimum of the family between %s and %s" % (decimal(exact(E_lo.lower()), 21, False), decimal(exact(E_hi), 21, True)))
    print("ring ordinate between %s and %s" % (lo.str(14), hi.str(14)))
    print("time %.0f s" % (time.time() - t0)); print("PASS" if ok else "FAIL")
    if not ok: raise SystemExit(1)
