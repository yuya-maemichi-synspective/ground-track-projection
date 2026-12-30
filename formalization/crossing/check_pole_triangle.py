"""Checker for the enclosures of pole-triangle-family.md section 5, in ball arithmetic (Arb through python-flint),
written separately from check_triangle_cap.py, check_triangle_gap.py and check_triangle_crossing.py.

F_s(t) = Var[(T + 3 |T - t|) / 4 - ln cosh T] + E Li_2(exp(-6 |T - t|)) / 8 is the variance of the configuration with
one cone point at the south pole and three at the ordinate t, 120 degrees apart; tanh t = s xi.

part cap:      F_s at xi = 1/3 is below V_s(A_M) + s^2 / 8 for 31/50 <= s <= 99/100, on intervals of s of length 1/200.
part mercator: F_s(t) > V_s(A_M) for a <= s <= b and 0 <= xi <= 1, on an adaptive subdivision of (s, xi); the default
               range is 31/50 <= s <= 391/500.
part witness:  F_s(t) < V_s(A_M) at s = 157/200, xi = 17/50.

The phase U, uniform on [-pi/2, pi/2], is cut into equal panels; on each, T = artanh(s sin U) and the functions of it
are enclosed as balls over the panel, the interval of s and the interval of xi.  The variance of the zonal field is
E (f - c)^2 - (E (f - c))^2 with c the midpoint of the enclosure of E f.  Li_2 is increasing on [0, 1], so its mean
is enclosed between its values at the ends of the enclosure of exp(-6 |T - t|), cut to [0, 1].  V_s(A_M) is evaluated from
its closed form Li_2(q^4) / 2, q = s / (1 + sqrt(1 - s^2)), increasing in s.
Run: uv run --locked python check_pole_triangle.py [cap | mercator [a b] | witness]; without argument, all three on two processes.
"""
import sys, time
from fractions import Fraction as Fr
from concurrent.futures import ProcessPoolExecutor
from flint import arb, ctx

ctx.prec = 96
PI2_6 = arb.pi() ** 2 / 6
_sines = {}


def rational(x): return arb(x.numerator) / x.denominator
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


def ball(a, b): return rational(a).union(rational(b))


def sines(n):
    if n not in _sines:
        edge = [(arb.pi() * (2 * j - n) / (2 * n)).sin() for j in range(n + 1)]; edge[0], edge[-1] = arb(-1), arb(1)
        _sines[n] = [edge[j].union(edge[j + 1]) for j in range(n)]          # sin is increasing on [-pi/2, pi/2]
    return _sines[n]


def li2(x):
    if x >= 1: return PI2_6
    if x <= 0: return arb(0)
    return x.polylog(2)


def mercator(s):
    q = s / (1 + (1 - s * s).sqrt()); return (q ** 4).polylog(2) / 2


def family(s, xi, n):
    """(lower, upper) bounds of F_s(t), tanh t = s xi, for all s and xi in the two balls"""
    t = (s * xi).atanh(); f = []; low = arb(0); high = arb(0)
    for x in sines(n):
        X = s * x; T = X.atanh(); D = T - t; d = D.abs_lower().union(D.abs_upper())
        f.append((T + 3 * d) / 4 + (1 - X * X).log() / 2)
        low += li2((-6 * d.upper()).exp().lower()); high += li2((-6 * d.lower()).exp().upper())
    c = arb(sum(f, arb(0)).mid() / n); m1 = arb(0); m2 = arb(0)
    for v in f:
        g = v - c; m1 += g; q = g * g
        m2 += arb(0).union(q.upper()) if g.contains(0) else q
    m1 = m1 / n; zonal = m2 / n - m1 * m1          # a ball power of a ball containing 0 is not finite in Arb
    return arb(max(zonal.lower(), arb(0))) + low.lower() / (8 * n), zonal.upper() + high.upper() / (8 * n)


def part_cap():
    worst = None
    for j in range(124, 198):
        a, b = Fr(j, 200), Fr(j + 1, 200); sa = rational(a)
        margin = (mercator(sa) + sa * sa / 8 - family(ball(a, b), arb(1) / 3, 2048)[1]).lower()
        assert margin > 0, (a, b); worst = margin if worst is None or margin < worst else worst
    return f"cap: 74 intervals of s in [31/50, 99/100], xi = 1/3: V_s(A_M) + s^2/8 - F at least {decimal(exact(worst), 6, False)}"


def part_mercator(a, b, width=Fr(1, 500)):
    """adaptive subdivision of [a, b] x [0, 1]; returns (boxes, smallest lower bound of F - V_s(A_M))"""
    pending = []; s0 = a
    while s0 < b: s1 = min(s0 + width, b); pending.append((s0, s1, Fr(0), Fr(1))); s0 = s1
    boxes = 0; worst = None
    while pending:
        s0, s1, x0, x1 = pending.pop(); top = mercator(rational(s1)).upper(); margin = None
        for n in (512, 2048, 8192):
            if n > 512 and (s1 - s0 > Fr(1, 1000) or x1 - x0 > Fr(1, 16)): break
            margin = (family(ball(s0, s1), ball(x0, x1), n)[0] - top).lower()
            if margin > 0: break
        if margin > 0:
            boxes += 1; worst = margin if worst is None or margin < worst else worst; continue
        assert s1 - s0 > Fr(1, 64000) or x1 - x0 > Fr(1, 4096), ("unresolved", s0, s1, x0, x1)
        if (s1 - s0) * 250 > (x1 - x0): m = (s0 + s1) / 2; pending += [(s0, m, x0, x1), (m, s1, x0, x1)]
        else: m = (x0 + x1) / 2; pending += [(s0, s1, x0, m), (s0, s1, m, x1)]
    return boxes, exact(worst)


def part_witness():
    s, xi = rational(Fr(157, 200)), rational(Fr(17, 50)); low, high = family(s, xi, 8192); e = mercator(s)
    assert (high - e).upper() < 0
    return f"witness: s = 157/200, xi = 17/50: F - V_s(A_M) in [{decimal(exact((low - e).lower()), 7, False)}, {decimal(exact((high - e).upper()), 7, True)}]"


def mercator_job(args): return args, part_mercator(*args)


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    start = time.monotonic(); arg = sys.argv[1:]
    import flint; print(f"python-flint {flint.__version__}, {ctx.prec} bits", flush=True)
    if not arg or arg[0] == "cap": print(part_cap(), flush=True)
    if not arg or arg[0] == "witness": print(part_witness(), flush=True)
    if not arg or arg[0] == "mercator":
        a, b = (Fr(arg[1]), Fr(arg[2])) if len(arg) == 3 else (Fr(31, 50), Fr(391, 500))
        cuts = [a + (b - a) * i / 12 for i in range(13)]; total = 0; worst = Fr(1)
        with ProcessPoolExecutor(2) as pool:
            for (lo_, hi_), (boxes, margin) in pool.map(mercator_job, list(zip(cuts[:-1], cuts[1:]))[::-1]):
                print(f"mercator: s in [{lo_}, {hi_}], 0 <= xi <= 1: {boxes} boxes, F - V_s(A_M) at least {decimal(margin, 3, False, True)}", flush=True)
                total += boxes; worst = min(worst, margin)
        print(f"mercator: {a} <= s <= {b}: {total} boxes, F - V_s(A_M) at least {decimal(worst, 3, False, True)}")
    print(f"{round(time.monotonic() - start)} s"); print("PASS")
