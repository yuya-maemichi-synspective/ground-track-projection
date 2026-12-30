#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.3", "scipy==1.18.1"]
# ///
"""The minimum of the variance over the two cap points as a function of the band points, near the minimizer of the
equatorial-pair family: its Hessian is positive (identification.md, section 2), 311/400 <= s <= 779/1000.

The band coordinates are (t1, t2, theta) with the band longitudes theta and -theta, on the box |t1|, |t2| <= 2/25,
21 pi/64 <= theta <= 24 pi/64, of which the part t1 >= |t2| is covered; the rest follows by the exchange of the band
points and the reflection in the equator.  For each box of a subdivision, with s the ball of the whole range:

1. the coefficients of the projection, n <= 16, are enclosed from tables of the coefficient of one band point, in the
   basis e^{nT}, e^{-nT} of the cap functions, in which a cap coefficient is zeta = e^{-beta} Z;
2. around a pair of cap coefficients Z0 found in floating point, the Krawczyk operator of the gradient of the variance
   in the cap coefficients maps a box into its interior, so for every band point of the box of step 1 the variance
   has a critical point in the cap coefficients there; it is the minimizer over the unit disks, the variance being
   convex in the cap coefficients (convexity_cap_coefficients.py);
3. the Hessian of the minimum over the cap points is the Schur complement H_bb - H_bz H_zz^{-1} H_zb, with z the cap
   coefficients: H_zz and H_zb are enclosed from their closed forms, and H_bb, the block of the band coordinates at
   fixed cap points, by hessian() of check.py on the box of the band coordinates times the image of the
   box of step 2; the three pivots of the Schur complement are positive.

A box that fails is bisected in its widest coordinate; a box of the smallest size that fails ends the run.  Arb at 88
bits as in check.py; the floating-point step only proposes Z0.

    uv run check_two_cap_local.py > check_two_cap_local.log
"""

import sys
import time
import traceback

import flint
import numpy as np
from flint import acb, arb, arb_mat
from scipy.optimize import minimize

import check as base

PI = arb.pi()
S = (arb(311) / 400).union(arb(779) / 1000)
BETA = S.atanh()
MODES = 16
STEP = arb(1) / 500  # cells of the band ordinates; the box is 40 cells either way
CELLS = 40
THETA_LOW, THETA_HIGH = 21 * PI / 64, 24 * PI / 64
THETA_PARTS = 16  # initial pieces of theta
PANELS = 2048  # phase panels of hessian()
MIN_T, MIN_THETA = 1, 1 / 8  # smallest box: cells of t, and a fraction of an initial piece of theta


def integral(f, a, b):
    return acb.integral(lambda z, analytic: f(z), a, b).real / PI


def tables(s):
    """With the cap functions e^{nT} and e^{-nT}, which do not contain beta, and for s a point or a ball:
    g_n = E e^{2nT}, their product being 1, and its derivative in s; at the edges t_k of the cells of the band ordinate,
    a = <e^{nT}, e^{-n|T - t_k|}>, its derivatives in t and in s, and a bound of its second derivative in t.  The cap
    coefficient of this basis is zeta = e^{-beta} Z = e^{-|t| + i lambda} for a cap point at the ordinate t and
    longitude lambda."""
    half = PI / 2
    edges = [STEP * k for k in range(-CELLS, CELLS + 1)]
    cuts = [(t.tanh() / s).asin() for t in edges]
    density = [(1 - t.tanh() ** 2) / (s * u.cos() * PI) for t, u in zip(edges, cuts)]  # d(mass)/dt
    largest_density = max(density, key=lambda v: float(v.upper()))
    out = {"g": [], "gs": [], "a": [], "at": [], "as": [], "bound": []}
    for n in range(1, MODES + 1):

        def power(z, n=n):  # e^{2nT}
            x = s * z.sin()
            return ((1 + x) / (1 - x)) ** n

        def slope(z, n=n):  # its derivative in s
            x = s * z.sin()
            return ((1 + x) / (1 - x)) ** n * 2 * n * z.sin() / (1 - x * x)

        out["g"].append(integral(power, -half, half))
        out["gs"].append(integral(slope, -half, half))
        row, trow, srow = [], [], []
        for t, u in zip(edges, cuts):
            middle = arb(u.mid())
            miss = (u - middle).abs_upper() / PI
            top = (n * t).exp()  # e^{nT} e^{-n|T - t|} at the cut, its largest value
            first = (-n * t).exp() * integral(power, -half, middle) + arb(0, (top * miss).upper())
            second = top * (half - u) / PI
            row.append(first + second)
            trow.append(n * (second - first))
            # d/ds: the terms from the cut cancel; |d e^{2nT}/ds| <= 2 n e^{2nT} / (1 - s^2) near the cut
            srow.append((-n * t).exp() * integral(slope, -half, middle) + arb(0, (top * 2 * n / (1 - s * s) * miss).upper()))
        out["a"].append(row)
        out["at"].append(trow)
        out["as"].append(srow)
        # |a''| <= n^2 a + 2 n e^{nt} d(mass)/dt, and a <= e^{n|t|}
        largest = (n * STEP * CELLS).exp()
        out["bound"].append(n * n * largest + 2 * n * largest * largest_density)
    return edges, out


class Local:
    def __init__(self):
        self.middle = arb(S.mid())
        self.offset = S - self.middle  # s less the middle of its range
        self.edges, self.point = tables(self.middle)
        _, self.ball = tables(S)
        self.g = [g + gs * self.offset for g, gs in zip(self.point["g"], self.ball["gs"])]
        self.boxes = self.evaluations = 0
        self.least = None

    def inner(self, n, lo, hi):
        """<e^{nT}, r^n> for a band point with ordinate in the cells lo..hi (indices of edges) and all s of the range:
        the value at the edge nearest to the middle and at the middle of s, plus the two first derivatives over the
        range of s times the offsets, plus the second derivative in t."""
        m = (lo + hi) // 2
        left, right = self.edges[lo] - self.edges[m], self.edges[hi] - self.edges[m]
        reach = max(abs(left), abs(right), key=lambda v: float(v.upper()))
        return (
            self.point["a"][n - 1][m]
            + self.ball["as"][n - 1][m] * self.offset
            + self.ball["at"][n - 1][m] * left.union(right)
            + arb(0, (self.ball["bound"][n - 1] * reach * reach / 2).upper())
        )

    def slope(self, n, lo, hi):
        """The derivative in t of inner(), over the same cells and all s of the range."""
        m = (lo + hi) // 2
        reach = max(abs(self.edges[lo] - self.edges[m]), abs(self.edges[hi] - self.edges[m]), key=lambda v: float(v.upper()))
        return self.ball["at"][n - 1][m] + arb(0, (self.ball["bound"][n - 1] * reach).upper())

    def band(self, t1, t2, theta):
        """For n <= MODES and both caps: c_k = <e_k, B_n> = a_k(t1) e^{i n theta} + a_k(t2) e^{-i n theta}, with
        e_N = e^{nT}, e_S = e^{-nT} and the band longitudes theta and -theta; and its derivatives in t1, t2, theta.
        c is minus the Gram matrix applied to the coefficients the projection chooses."""
        values, derivatives = [], []
        for n in range(1, MODES + 1):
            turn = acb(0, n * theta).exp()
            back = turn.conjugate()
            cells = ((t1[0] + CELLS, t1[1] + CELLS), (t2[0] + CELLS, t2[1] + CELLS))
            mirror = ((CELLS - t1[1], CELLS - t1[0]), (CELLS - t2[1], CELLS - t2[0]))
            row, drow = [], []
            for which, sign in ((cells, 1), (mirror, -1)):  # north; south, where a_S(t) = a_N(-t)
                a = [self.inner(n, *c) for c in which]
                d = [sign * self.slope(n, *c) for c in which]
                row.append(a[0] * turn + a[1] * back)
                drow.append((d[0] * turn, d[1] * back, acb(0, n) * (a[0] * turn - a[1] * back)))
            values.append(row)
            derivatives.append(drow)
        return values, derivatives

    def gradient(self, bn, z):
        """The gradient of the sum of the first MODES modes in the cap coefficients, as two complex numbers:
        conj(n z_k^(n-1)) (g z_k^n + z_other^n + <e_k, B_n>) / (4 n^2), summed over n."""
        total = [acb(0), acb(0)]
        for n in range(1, MODES + 1):
            g = self.g[n - 1]
            for k in range(2):
                total[k] += (n * z[k] ** (n - 1)).conjugate() * (g * z[k] ** n + z[1 - k] ** n + bn[n - 1][k]) / (4 * n * n)
        return total

    def hessian(self, bn, z):
        """The Hessian of the sum of the first MODES modes in (Re z_N, Im z_N, Re z_S, Im z_S), for z in the boxes z."""
        H = [[arb(0)] * 4 for _ in range(4)]
        units = (acb(1), acb(0, 1))
        for n in range(1, MODES + 1):
            g = self.g[n - 1]
            gram = ((g, 1), (1, g))
            first = [n * z[k] ** (n - 1) for k in range(2)]
            for a in range(2):
                for b in range(2):
                    c = first[a].conjugate() * gram[a][b] * first[b]
                    for p in range(2):
                        for q in range(2):
                            H[2 * a + p][2 * b + q] = H[2 * a + p][2 * b + q] + (units[p].conjugate() * c * units[q]).real / (4 * n * n)
                if n >= 2:
                    c = (g * z[a] ** n + z[1 - a] ** n + bn[n - 1][a]).conjugate() * (n * (n - 1)) * z[a] ** (n - 2)
                    for p in range(2):
                        for q in range(2):
                            H[2 * a + p][2 * a + q] = H[2 * a + p][2 * a + q] + (c * units[p] * units[q]).real / (4 * n * n)
        return H

    def mixed(self, dn, z):
        """The derivatives of the gradient in the band coordinates (t1, t2, theta): a 4 x 3 matrix, rows as in
        hessian().  The gradient of the mode n for the cap k is conj(n z_k^(n-1)) (... + c_k) / (4 n^2)."""
        rows = [[arb(0)] * 3 for _ in range(4)]
        for n in range(1, MODES + 1):
            for k in range(2):
                factor = (n * z[k] ** (n - 1)).conjugate() / (4 * n * n)
                for j in range(3):
                    v = factor * dn[n - 1][k][j]
                    rows[2 * k][j] = rows[2 * k][j] + v.real
                    rows[2 * k + 1][j] = rows[2 * k + 1][j] + v.imag
        return rows

    def tails(self, r):
        """Bounds of the gradient, per cap, and of the second derivatives of the modes beyond MODES, for cap
        coefficients zeta with e^{beta} |zeta| <= r < 1.

        In the coefficients Z = e^{beta} zeta and with the entries g_n e^{-2 n beta} <= 1 and e^{-2 n beta} of the Gram
        matrix: for n > MODES the first is at most that of MODES, and with A_n a bound of |Zhat_n| and
        rho = e^{-(beta - 2/25)}, g_n A_n <= 2.002 rho^n and o_n (1 + A_n) <= rho^(2n) + 0.002 rho^n
        (convexity_cap_coefficients.py).  A derivative in zeta is e^{beta} times one in Z."""
        rho = (-(BETA - STEP * CELLS)).exp()
        n = MODES + 1
        g = self.g[-1] * (-2 * MODES * BETA).exp()  # e^{-2 n beta} E e^{2nT} at n = MODES
        assert r < 1 and rho < 1
        size = g * r ** (2 * n) / (1 - r * r) + arb("2.004") * (r * rho) ** n / (1 - r * rho) + rho ** (2 * n) / (1 - rho)
        gradient = size / (4 * n * r)
        second = ((g + rho ** (2 * n)) * r ** (2 * n - 2) / (1 - r * r) + size / (r * r)) / 2
        return gradient * BETA.exp(), second * (2 * BETA).exp()

    def guess(self, bn):
        """Floating point: the minimizing cap coefficients for the midpoints of the enclosures."""
        g = [float(v.mid()) for v in self.g]
        c = [[complex(float(w.real.mid()), float(w.imag.mid())) for w in row] for row in bn]

        def cost(v):  # the sum of the modes up to a term without z
            z = (complex(v[0], v[1]), complex(v[2], v[3]))
            total = 0.0
            for n in range(1, MODES + 1):
                p = [z[k] ** n for k in range(2)]
                quadratic = g[n - 1] * (abs(p[0]) ** 2 + abs(p[1]) ** 2) + 2 * (p[0] * p[1].conjugate()).real
                linear = 2 * sum((p[k].conjugate() * c[n - 1][k]).real for k in range(2))
                total += (quadratic + linear) / (8 * n * n)
            return total

        # start from the first mode: g z_N + z_S + c_N = 0, z_N + g z_S + c_S = 0
        det = g[0] * g[0] - 1
        start = [-(g[0] * c[0][0] - c[0][1]) / det, -(g[0] * c[0][1] - c[0][0]) / det]
        r = minimize(cost, [start[0].real, start[0].imag, start[1].real, start[1].imag], method="BFGS", options={"gtol": 1e-14})
        return complex(r.x[0], r.x[1]), complex(r.x[2], r.x[3])

    def test(self, t1, t2, th):
        """One box: cells t1 = (lo, hi), t2 = (lo, hi) and theta = (lo, hi) as arb.  Returns the least pivot or None."""
        self.evaluations += 1
        theta = th[0].union(th[1])
        bn, dn = self.band(t1, t2, theta)
        z0f = self.guess(bn)
        scale = float(BETA.exp().upper())
        if max(abs(z) for z in z0f) * scale > 0.9:
            return None
        z0 = [acb(z.real, z.imag) for z in z0f]
        centre = [arb(z0f[0].real), arb(z0f[0].imag), arb(z0f[1].real), arb(z0f[1].imag)]
        tail_gradient, tail_second = self.tails(arb(max(abs(z) for z in z0f) * scale) + arb("0.08"))
        grad = self.gradient(bn, z0)
        g0 = [grad[0].real, grad[0].imag, grad[1].real, grad[1].imag]
        g0 = [v + arb(0, tail_gradient.upper()) for v in g0]
        # Krawczyk: the box of half-width `radius` around the centre is mapped into its interior
        radius = arb("0.0015")
        for _ in range(6):
            box = [acb(arb(z.real, 0) + arb(0, radius.upper()), arb(z.imag, 0) + arb(0, radius.upper())) for z in z0f]
            H = self.hessian(bn, box)
            H = arb_mat([[H[i][j] + arb(0, tail_second.upper()) for j in range(4)] for i in range(4)])
            try:
                C = arb_mat([[arb(H[i, j].mid()) for j in range(4)] for i in range(4)]).inv()
            except ZeroDivisionError:
                return None
            C = arb_mat([[arb(C[i, j].mid()) for j in range(4)] for i in range(4)])
            step = C * arb_mat([[v] for v in g0])
            defect = arb_mat([[int(i == j) for j in range(4)] for i in range(4)]) - C * H
            spread = [sum(abs(defect[i, j]) for j in range(4)) * radius for i in range(4)]
            reach = [(abs(step[i, 0]) + spread[i]).upper() for i in range(4)]
            if all(v < radius for v in reach):
                break
            radius = arb(max(float(v) for v in reach)) * 2
            if not radius < arb("0.025"):
                return None
        else:
            return None
        image = [centre[i] - step[i, 0] + arb(0, spread[i].upper()) for i in range(4)]
        z = [acb(image[0], image[1]), acb(image[2], image[3])]  # the minimizing cap coefficients of the box
        # the blocks of the Hessian in (zeta, band coordinates) on the box times this enclosure
        Hzz = self.hessian(bn, z)
        Hzz = arb_mat([[Hzz[i][j] + arb(0, tail_second.upper()) for j in range(4)] for i in range(4)])
        Hzb = self.mixed(dn, z)
        # the derivatives in a band coordinate of the gradient of the modes beyond MODES are bounded with the gradient
        Hzb = arb_mat([[Hzb[i][j] + arb(0, (tail_gradient * (MODES + 1)).upper()) for j in range(3)] for i in range(4)])
        try:
            solved = Hzz.solve(Hzb)
        except ZeroDivisionError:
            return None
        # the block of the band coordinates from hessian() of check.py, at the cap points of the enclosure:
        # t3 = -ln|zeta_N|, t4 = ln|zeta_S|, lambda = arg zeta, near pi
        caps = []
        for k in range(2):
            turned = -z[k]  # near the positive real axis
            caps.append((-abs(z[k]).log() if k == 0 else abs(z[k]).log(), PI + (turned.imag / turned.real).atan()))
        cells = [self.edges[c[0] + CELLS].union(self.edges[c[1] + CELLS]) for c in (t1, t2)]
        H = base.hessian(S, [cells[0], cells[1], caps[0][0], caps[1][0]], [theta, -theta, caps[0][1], caps[1][1]], PANELS)
        band = [0, 1, 4]
        A = arb_mat([[H[i, j] for j in band] for i in band]) - Hzb.transpose() * solved
        least = None
        for j in range(3):
            pivot = A[j, j]
            if not pivot > 0:
                return None
            least = pivot.lower() if least is None else min(least, pivot.lower())
            for k in range(j + 1, 3):
                for m in range(j + 1, 3):
                    A[k, m] -= A[k, j] * A[j, m] / pivot
        return least

    def cover(self, t1, t2, th, depth_theta):
        if t1[1] <= 0 or t2[0] >= t1[1] or -t2[1] >= t1[1]:
            return  # outside t1 >= |t2|
        least = self.test(t1, t2, th)
        if least is not None:
            self.boxes += 1
            self.least = least if self.least is None else min(self.least, least)
            return
        w1, w2 = t1[1] - t1[0], t2[1] - t2[0]
        wide = float((th[1] - th[0]).mid()) * 250  # theta against the cells of t
        if w1 >= max(w2, wide) and w1 > MIN_T:
            m = (t1[0] + t1[1]) // 2
            self.cover((t1[0], m), t2, th, depth_theta)
            self.cover((m, t1[1]), t2, th, depth_theta)
        elif w2 >= wide and w2 > MIN_T:
            m = (t2[0] + t2[1]) // 2
            self.cover(t1, (t2[0], m), th, depth_theta)
            self.cover(t1, (m, t2[1]), th, depth_theta)
        elif depth_theta < 3:
            m = (th[0] + th[1]) / 2
            self.cover(t1, t2, (th[0], m), depth_theta + 1)
            self.cover(t1, t2, (m, th[1]), depth_theta + 1)
        elif max(w1, w2) > MIN_T:
            if w1 >= w2:
                m = (t1[0] + t1[1]) // 2
                self.cover((t1[0], m), t2, th, depth_theta)
                self.cover((m, t1[1]), t2, th, depth_theta)
            else:
                m = (t2[0] + t2[1]) // 2
                self.cover(t1, (t2[0], m), th, depth_theta)
                self.cover(t1, (m, t2[1]), th, depth_theta)
        else:
            raise RuntimeError(f"unresolved box t1={t1} t2={t2} theta=[{th[0].str(8)}, {th[1].str(8)}]")


def run(selected=None):
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    flint.ctx.prec = 88
    start = time.monotonic()
    print("Python", sys.version.split()[0], "python-flint", flint.__version__, "FLINT", flint.__FLINT_VERSION__, "NumPy", np.__version__, flush=True)
    print(
        f"s in [311/400, 779/1000]; |t1|, |t2| <= 2/25 in cells of 1/500; theta in [21 pi/64, 24 pi/64]; modes {MODES}; phase panels {PANELS}",
        flush=True,
    )
    local = Local()
    print(f"tables_seconds={time.monotonic() - start:.1f}", flush=True)
    pieces = [
        (THETA_LOW + (THETA_HIGH - THETA_LOW) * k / THETA_PARTS, THETA_LOW + (THETA_HIGH - THETA_LOW) * (k + 1) / THETA_PARTS)
        for k in range(THETA_PARTS)
    ]
    for k, th in enumerate(pieces):
        if selected is not None and k not in selected:
            continue
        before = local.boxes
        for a in range(0, CELLS, 8):
            for b in range(-CELLS, CELLS, 8):
                local.cover((a, a + 8), (b, b + 8), th, 0)
        print(
            f"theta_piece={k} boxes={local.boxes - before} evaluations={local.evaluations} least_pivot={local.least.str(6)} seconds={time.monotonic() - start:.0f}",
            flush=True,
        )
    print(
        f"boxes={local.boxes} evaluations={local.evaluations} least_pivot={local.least.str(6)} runtime_seconds={time.monotonic() - start:.1f}",
        flush=True,
    )


if __name__ == "__main__":
    try:
        run({int(a) for a in sys.argv[1:]} or None)
    except Exception:  # noqa: BLE001
        traceback.print_exc()
        print("FAIL", flush=True)
        sys.exit(1)
    print("PASS (selected pieces only)" if len(sys.argv) > 1 else "PASS", flush=True)
