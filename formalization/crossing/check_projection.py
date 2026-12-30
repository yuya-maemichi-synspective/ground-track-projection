"""Checker for the projection certificate of classification.md section 4, written separately from the program
that accompanies the certificate and on a different interval arithmetic (mpmath.iv instead of binary64 with outward
steps).

Setting: two cone points in the cap north of the band, a third point b in the closed band, y_b = s xi_b, and a fourth
point c that is in the closed band, y_c = s xi_c (kind "band"; xi_c = 1 also stands for c north of the band), or south
of the band, exp(t_c) = eta exp(-beta) (kind "south").  On every leaf of the binary trees recorded in
mixed-projection-certificate.json, a box in (s, xi_b, xi_c or eta), the checker verifies

    B(s, b, c) - U(s) > 0,

where B = Var[f] + (L_1 + L_2 / 4 + min(D_1, D_2)) / 8 is the lower bound of the variance of section 9, and U is an
upper bound of the minimum of the variance: the Mercator variance at the upper end of the s interval, and for
s >= 53/64 also e_a + (3/10)(s_hi - a) for the anchors a <= s_lo, with e_a an upper bound of the variance of the member
of phase 267/500 of the two-ring family at s = a, verified here through check_transition.py.

It also verifies that the leaves of each tree tile its root box, by traversal and by the sum of their volumes in exact
rational arithmetic.  A leaf whose enclosure does not decide the sign is bisected, up to MAX_DEPTH times.
Expectations over the phase are enclosed by the mean of the interval ranges on the recorded number of equal panels.
Requires mpmath.  Run: uv run --locked python check_projection.py [processes]
"""
import json
import sys
import time
from fractions import Fraction as Fr
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
from mpmath import iv
import iv_outward as ivo
import check_transition as ct

iv.dps = 20
MAX_DEPTH = 2
PI = iv.pi
ROOTS = {("band", 0): (Fr(1, 4), Fr(53, 64), Fr(-1), Fr(1), Fr(-1), Fr(1)), ("band", 1): (Fr(53, 64), Fr(29, 32), Fr(-1), Fr(1), Fr(-1), Fr(1)),
         ("south", 0): (Fr(1, 4), Fr(53, 64), Fr(-1), Fr(1), Fr(0), Fr(1)), ("south", 1): (Fr(53, 64), Fr(29, 32), Fr(-1), Fr(1), Fr(0), Fr(1))}
ANCHORS = [(Fr(53, 64), Fr(411, 10000)), (Fr(27, 32), Fr(406, 10000)), (Fr(55, 64), Fr(401, 10000)), (Fr(7, 8), Fr(396, 10000)), (Fr(57, 64), Fr(391, 10000))]
PHASE = Fr(267, 500)


def exact(q): q = Fr(q); return iv.mpf(q.numerator) / q.denominator
def hull(lo, hi): return iv.mpf([exact(lo).a, exact(hi).b])
def imax(a, b): return iv.mpf([max(a.a, b.a), max(a.b, b.b)])
def imin(a, b): return iv.mpf([min(a.a, b.a), min(a.b, b.b)])
def mean(v): return sum(v, iv.mpf(0)) / len(v)
def floor0(x): return iv.mpf(max(x.a, 0))                      # lower bound of a quantity known to be nonnegative
def artanh(z): return ivo.log((1 + z) / (1 - z)) / 2


@lru_cache(None)
def sines(n): return [iv.sin(PI / 2 * (iv.mpf([2 * k, 2 * k + 2]) / n - 1)) for k in range(n)]


@lru_cache(maxsize=64)
def track(lo, hi, n):
    """per panel: H = exp(2T), T, ln cosh T, for s in [lo, hi]"""
    s = hull(lo, hi); out = []
    for z in sines(n):
        x = s * z; h = (1 + x) / (1 - x); out.append((h, ivo.log(h) / 2, -ivo.log(1 - x * x) / 2))
    return s, out


def lower_bound(kind, box, n):
    """lower bound of B on the box"""
    lo, hi, bl, bh, cl, ch = box; s, panels = track(lo, hi, n); b, c = hull(bl, bh), hull(cl, ch)
    yb = s * b; tb = artanh(yb); vb = iv.sqrt((1 - yb) / (1 + yb))
    if kind == "band":
        yc = s * c; tc = artanh(yc); vc = iv.sqrt((1 - yc) / (1 + yc))
    else:
        amplitude = c * iv.sqrt((1 - s) / (1 + s))
    f, g, j, w = [], [], [], []
    for h, t, m in panels:
        gb = imin(vb, 1 / (vb * h)); fb = imax(tb - t, iv.mpf(0))
        if kind == "band": gc = imin(vc, 1 / (vc * h)); fc = imax(tc - t, iv.mpf(0))
        else: gc = amplitude / h; fc = iv.mpf(0)
        f.append(-m + (fb + fc) / 2); g.append(gb); j.append(gc); w.append(h)
    centre = mean(f).mid; f = [v - centre for v in f]
    zonal = floor0(mean([v**2 for v in f]) - mean(f) ** 2)
    d, l = [], []
    for mode in (1, 2):
        ww = [v**mode for v in w]; gg = [v**mode for v in g]; jj = [v**mode for v in j]; total = mean(ww)
        cg = (mean([p * q for p, q in zip(ww, gg)]) / total).mid; cj = (mean([p * q for p, q in zip(ww, jj)]) / total).mid
        gg = [v - cg for v in gg]; jj = [v - cj for v in jj]
        mg = mean([p * q for p, q in zip(ww, gg)]); mj = mean([p * q for p, q in zip(ww, jj)])
        d.append(floor0(mean([p * q * r for p, q, r in zip(ww, gg, jj)]) - mg * mj / total))
        l.append(floor0(mean([p * (q - r) ** 2 for p, q, r in zip(ww, gg, jj)]) - (mg - mj) ** 2 / total))
    return (zonal + (l[0] + l[1] / 4 + imin(d[0], d[1])) / 8).a


@lru_cache(None)
def competitor(lo, hi):
    """upper bound of the minimum of the variance for s in [lo, hi]"""
    best = ct.mercator(hi, True).b
    for a, e in ANCHORS:
        if lo >= a: best = min(best, (exact(e) + exact(Fr(3, 10)) * (exact(hi) - exact(a))).b)
    return best


def decide(kind, box, n, depth=0):
    low = (lower_bound(kind, box, n) - competitor(box[0], box[1])).a
    if low > 0: return float(low), 1
    if depth == MAX_DEPTH: raise RuntimeError(f"undecided box {kind} {box}")
    parts = []
    for axis in range(3):
        mid = (box[2 * axis] + box[2 * axis + 1]) / 2
        parts = [p[:2 * axis + 1] + (mid,) + p[2 * axis + 2:] for p in (parts or [box])] + [p[:2 * axis] + (mid,) + p[2 * axis + 1:] for p in (parts or [box])]
    res = [decide(kind, p, n, depth + 1) for p in parts]
    return min(r[0] for r in res), sum(r[1] for r in res)


def leaves(root, nodes):
    """the leaf boxes of a recorded tree, by traversal from the root; every node must be reached exactly once"""
    out, stack, seen = [], [("", root)], 0
    while stack:
        path, box = stack.pop(); tag, value = nodes[path]; seen += 1
        if tag == "leaf": out.append((box, value)); continue
        assert tag == "split" and value in (0, 1, 2)
        mid = (box[2 * value] + box[2 * value + 1]) / 2
        stack.append((path + "0", box[:2 * value + 1] + (mid,) + box[2 * value + 2:])); stack.append((path + "1", box[:2 * value] + (mid,) + box[2 * value + 1:]))
    assert seen == len(nodes)
    volume = lambda b: (b[1] - b[0]) * (b[3] - b[2]) * (b[5] - b[4])
    assert sum(volume(b) for b, _ in out) == volume(root)
    return out


def work(task):
    kind, box, n = task
    return decide(kind, box, n)


def prerequisites():
    assert iv.sin(exact(PHASE)).b < exact(Fr(7, 10)).a and Fr(53, 64) >= Fr(163, 200)                    # the estimate of the landscape note applies
    assert ivo.log(2).b < exact(Fr(7, 10)).a and Fr(7, 40) + 1 / (10 * Fr(53, 64)) < Fr(3, 10)            # d/ds of the variance at fixed phase < 3/10
    assert Fr(1, 4) <= Fr(3, 10) and Fr(29, 32) >= Fr(9, 10)                                             # overlap with the ranges of sections 7 and 8
    rows = []
    for a, e in ANCHORS:
        upper = ct.gap(a, a, PHASE, PHASE, 2048, False) + ct.mercator(a, True).b                        # (F_hat - V_s(A_M)) + V_s(A_M)
        assert upper < exact(e).a; rows.append((a, float(upper), e))
    return rows


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    processes = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    data = json.loads(Path(__file__).with_name("mixed-projection-certificate.json").read_text(encoding="utf-8"))
    import mpmath
    print(f"mpmath {mpmath.__version__}, {iv.dps} digits, panels as recorded, bisection depth at most {MAX_DEPTH}, {processes} processes", flush=True)
    for a, upper, e in prerequisites(): print(f"variance of the member of phase 267/500 at s = {a}: below {upper:.10f} < {e}", flush=True)
    seen = {}; start = time.monotonic(); grand, worst_all = 0, float("inf")
    for row in data:
        kind = row["kind"]; index = seen.get(kind, 0); seen[kind] = index + 1; root = ROOTS[(kind, index)]
        assert tuple(map(Fr, row["root"])) == root
        tasks = sorted(((kind, box, n) for box, n in leaves(root, row["nodes"])), key=lambda t: (t[1][0], t[1][1], t[2]))
        with Pool(processes) as pool: results = pool.map(work, tasks, chunksize=32)
        worst = min(r[0] for r in results); used = sum(r[1] for r in results); split = sum(r[1] > 1 for r in results)
        grand += len(tasks); worst_all = min(worst_all, worst)
        print(f"{kind}, s in [{root[0]}, {root[1]}]: {len(tasks)} leaves tile the root box; B - U > 0 on all, {split} bisected ({used} boxes used); smallest lower bound {worst:.6e}; {time.monotonic() - start:.0f} s", flush=True)
    print(f"{grand} leaves; smallest lower bound {worst_all:.6e}")
    print("PASS")
