#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
r"""Second enclosure for four cone points in the closed band, 18/25 <= s <= 779/1000
(mercator-limit.md, section 6).

At each anchor of s the finite sum

    F_4 = Var f_4 + sum_{n<=4} ||B_n||^2 / (8 n^2) - V_s(A_M)

is bounded from below at the vertices of a cover of the four band phases, for all longitudes,
and carried into the cells of the cover and between the anchors by the bounds on its second
derivatives in a phase and in s: 13 and 820 for s <= 77/100, 14 and 830 for s <= 779/1000.

This driver computes the tables of an anchor in ball arithmetic (Arb), with rigorous integration
over each cell of the phase, and hands them as binary64 numbers to crosscheck_four_band_077.cpp,
which it compiles at each run.  Nothing is taken from check_four_band_*.py.

    uv run crosscheck_four_band_077.py > crosscheck_four_band_077.log     # all covers
    uv run crosscheck_four_band_077.py 720 779                            # these anchors only

Without uv: python3 with python-flint 0.9.0.  A C++17 compiler is needed as `c++`.
"""

import platform
import struct
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import flint
from flint import acb, arb

J = 256  # cells of the phase
MESH = 192  # finest mesh of a longitude
MODES = 4

# Groups of anchors, s in units of 1/1000, each with the bounds of the second derivatives of F_4
# in a phase and in s that hold up to its last anchor.
GROUPS = [
    ([720, 725, 730, 735, 740, 745, 750, 755, 760, 765, 770], 13, 820),
    ([770, 773, 776, 779], 14, 830),
]

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "crosscheck_four_band_077.cpp"
COMPILE = ["c++", "-std=c++17", "-O2", "-fno-fast-math", "-ffp-contract=off"]

flint.ctx.prec = 128


def integral(f, a, b):
    """(1/pi) times the integral of f(z, analytic) over [a, b], as a ball; f passes the flag to its logarithms."""
    v = acb.integral(f, a, b)
    assert v.imag.contains(0) or abs(v.imag) < arb(2) ** -80
    return v.real / arb.pi()


def prefix(cells):
    """Sums over the cells before each node: [0, c_0, c_0 + c_1, ...]."""
    return [sum(cells[:k], arb(0)) for k in range(J + 1)]


def mirrored(cells, sign):
    """The cells J/2..J-1 from the cells 0..J/2-1 of an integrand that is even or odd in U."""
    return cells + [sign * v for v in reversed(cells)]


def tables(s):
    """All numbers of one anchor as Arb balls, in the order in which the C++ program reads them.

    Eg, Eg2, V_s(A_M); E q_i; E[g q_i]; E[q_i q_j]; the Gram entries G^n_ij for n = 1..4; the cosines
    of the mesh.  Here T = artanh(s sin U), g = -ln cosh T and q_i = |T - t_i|.
    """
    nodes = range(J + 1)
    U = [arb.pi() * (arb(k) / J - arb(1) / 2) for k in nodes]
    x = [arb(k) / J for k in nodes]  # the mass of the phase before a node
    t = [(s * u.sin()).atanh() for u in U]
    t[0], t[J] = -s.atanh(), s.atanh()

    def X(z):
        return s * z.sin()

    def T(z, analytic):
        return ((1 + X(z)) / (1 - X(z))).log(analytic=analytic) / 2

    def g(z, analytic):
        return ((1 - X(z)) * (1 + X(z))).log(analytic=analytic) / 2

    def half_cells(f):
        return [integral(f, U[k], U[k + 1]) for k in range(J // 2)]

    # Moments of T and g over the cells; T is odd in U and g is even.
    c1 = mirrored(half_cells(T), -1)
    c2 = mirrored(half_cells(lambda z, analytic: T(z, analytic) ** 2), 1)
    cg = mirrored(half_cells(g), 1)
    cg2 = mirrored(half_cells(lambda z, analytic: g(z, analytic) ** 2), 1)
    cgT = mirrored(half_cells(lambda z, analytic: g(z, analytic) * T(z, analytic)), -1)
    A1, A2, Hg, HT = prefix(c1), prefix(c2), prefix(cg), prefix(cgT)
    A1[J] = HT[J] = arb(0)  # odd integrands
    Eg, Eg2, ET2 = Hg[J], sum(cg2, arb(0)), A2[J]

    # The distances q_i = |T - t_i|: means, products with g, products with one another.
    Eq = [t[i] * (2 * x[i] - 1) - 2 * A1[i] for i in nodes]
    Egq = [t[i] * (2 * Hg[i] - Eg) - 2 * HT[i] for i in nodes]
    Eqq = [[None] * (J + 1) for _ in nodes]
    for i in nodes:
        for j in range(i, J + 1):
            between = (
                (A2[j] - A2[i]) - (t[i] + t[j]) * (A1[j] - A1[i]) + t[i] * t[j] * (x[j] - x[i])
            )
            Eqq[i][j] = Eqq[j][i] = ET2 + t[i] * t[j] - 2 * between

    # G^n_ij = E[r_i^n r_j^n] with r_i = e^{-|T - t_i|}.  On a cell e^{2nT} = ((1+X)/(1-X))^n, and
    # e^{-2nT} on the cell k is e^{2nT} on the cell J-1-k.
    G = []
    for n in range(1, MODES + 1):

        def power(z, analytic, n=n):
            return ((1 + X(z)) / (1 - X(z))) ** n

        cells = [integral(power, U[k], U[k + 1]) for k in range(J)]
        P = prefix(cells)  # E[e^{2nT}; U < U_i]
        S = [P[J - j] for j in nodes]  # E[e^{-2nT}; U > U_j]
        a = [(-n * v).exp() for v in t]
        Gn = [[None] * (J + 1) for _ in nodes]
        for i in nodes:
            for j in range(i, J + 1):
                left = a[i] * a[j] * P[i]
                between = a[j] / a[i] * (x[j] - x[i])
                right = S[j] / (a[i] * a[j])
                Gn[i][j] = Gn[j][i] = left + between + right
        G.append(Gn)

    q = s / (1 + (1 - s * s).sqrt())
    v_mercator = (q**4).polylog(2) / 2
    cosine = [(2 * arb.pi() * k / MESH).cos() for k in range(MESH)]

    flat = [Eg, Eg2, v_mercator] + Eq + Egq
    flat += [v for row in Eqq for v in row]
    flat += [v for Gn in G for row in Gn for v in row]
    flat += cosine
    return flat


def to_doubles(flat):
    """The binary64 midpoints, and the largest distance of one from the exact value of its ball."""
    out, worst = [], 0.0
    for v in flat:
        d = float(v.mid())
        worst = max(worst, float(abs(v - arb(d)).upper()))
        out.append(d)
    return out, worst


def cover(exe, workdir, group, anchor):
    """Run the cover of one anchor; returns (passed, line for the log)."""
    anchors, cphase, cs = GROUPS[group]
    k = anchors.index(anchor)
    slab = max(abs(anchor - anchors[m]) for m in (k - 1, k + 1) if 0 <= m < len(anchors))
    flat, worst = to_doubles(tables(arb(anchor) / 1000))
    assert worst < 2.0**-45, worst
    table = workdir / f"t{group}_{anchor}.bin"
    table.write_bytes(struct.pack(f"<{len(flat)}d", *flat))
    args = [str(exe), str(table), str(anchor), str(slab), str(cphase), str(cs)]
    r = subprocess.run(args, capture_output=True, text=True, check=False)
    passed = r.returncode == 0 and "unresolved=0 " in r.stdout
    return passed, r.stdout.strip() + f" table_error<{worst:.1e}"


def main(selected):
    start = time.monotonic()
    print(
        "Python", platform.python_version(),
        "python-flint", flint.__version__,
        "FLINT", flint.__FLINT_VERSION__,
        platform.platform(),
        flush=True,
    )  # fmt: skip
    jobs = [(g, a) for g, (anchors, _, _) in enumerate(GROUPS) for a in anchors]
    if selected:
        jobs = [job for job in jobs if job[1] in selected]
    ok = True
    with tempfile.TemporaryDirectory() as d:
        workdir = Path(d)
        exe = workdir / "cover"
        subprocess.run(COMPILE + [str(SOURCE), "-o", str(exe)], check=True)
        version = subprocess.run(
            ["c++", "--version"], capture_output=True, text=True, check=True
        ).stdout
        print("compiler", version.split("\n")[0], "|", " ".join(COMPILE[1:]), flush=True)
        with ThreadPoolExecutor(2) as pool:  # two anchors at a time
            for passed, line in pool.map(lambda job: cover(exe, workdir, *job), jobs):
                print(line, flush=True)
                ok = ok and passed
    print(f"covers={len(jobs)} runtime_seconds={time.monotonic() - start:.1f}")
    if not ok:
        print("FAIL")
    else:
        print("PASS (selected anchors only)" if selected else "PASS")
    return 0 if ok else 1


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    sys.exit(main({int(a) for a in sys.argv[1:]}))
