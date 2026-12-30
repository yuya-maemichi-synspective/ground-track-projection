#!/usr/bin/env python3
r"""Ball arithmetic: the Hessian of the variance at s for three cone points in the band and the fourth at the north
pole, in the six coordinates (t_1, t_2, t_3, lam_1, lam_2, lam_3), all of which may be balls.

The routine follows hessian() of ground-track-projection/formalization/attainment-gap/check.py, which is written for
two band points and one point in each cap (configuration-variations.md, section 4): the same enclosure of the
integrands on panels of the phase, the same terms for a band point and for a pair.  Differences: three band points;
no cap terms, the point at the pole having r = 0; and the zonal function f = 1/4 sum |T - t_j| - 1/4 T - ln cosh T,
whose linear term enters the mean of f and its value at a band point.
"""
import os, sys
from itertools import combinations
from pathlib import Path
sys.path.insert(0, str(Path(os.environ.get("GROUND_TRACK_PROJECTION") or next(p for p in Path(__file__).resolve().parents if (p / "formalization").is_dir())) / "formalization" / "attainment-gap"))
from flint import arb as R, acb as C, arb_mat as M
import check as base
PI, ONE, interval = base.PI, base.ONE, base.interval
PAIRS3 = tuple(combinations(range(3), 2))

def hessian3(s, ts, ls, n):
    x = [t.tanh() for t in ts]
    assert all(abs(v) < s for v in x)
    angles = [(ls[j] - ls[k]).sin_cos() for j, k in PAIRS3]
    cuts = [(v / s).asin() for v in x]
    derivatives = [(1 - v * v) / (s * a.cos()) for v, a in zip(x, cuts)]
    mean = R(0); diagonal = [R(0)] * 3; moments = [[R(0)] * 4 for _ in PAIRS3]
    for u, sinu in base.phase_grid(n):
        X = s * sinu; T = X.atanh()
        dist = [abs(T - ts[j]) for j in range(3)]
        rad = [(-v).exp() for v in dist]
        e = [ONE if a > u else -ONE if a < u else interval(-1, 1) for a in cuts]
        mean += sum(dist, R(0)) / 4 - T / 4 + (1 - X * X).log() / 2
        for j in range(3):
            a = cuts[j]; v = (u - a) / 2; av = abs(v)
            assert av < PI / 2
            sinc = av.upper().sinc().union(av.lower().max(R(0)).sinc())
            dsinc = -v / 3 * (-v * v / 4).hypgeom_0f1(R("2.5"))
            diagonal[j] = diagonal[j] + (-e[j] * derivatives[j] / 2 * (((u + a) / 2).tan() + dsinc / sinc) - 1 + e[j] * x[j]) / 4
        for i, (j, k) in enumerate(PAIRS3):
            sn, cs = angles[i]; r = rad[j] * rad[k]; den = 1 - 2 * r * cs + r * r
            assert den > 0
            W = r * (cs - r) / (4 * den); Y = r * sn / (4 * den)
            row = moments[i]; moments[i] = [row[0] + W, row[1] + e[j] * e[k] * W, row[2] + e[j] * Y, row[3] + e[k] * Y]
    H = [[R(0)] * 6 for _ in range(6)]
    for j in range(3): H[j][j] += diagonal[j] / n
    for i, (j, k) in enumerate(PAIRS3):
        W, Woff, Yj, Yk = [v / n for v in moments[i]]
        H[j][j] += W; H[k][k] += W; H[j][k] += Woff; H[k][j] += Woff
        for a, ea in [(j, 1), (k, -1)]:
            for b, eb in [(j, 1), (k, -1)]: H[a + 3][b + 3] -= ea * eb * W
            for b, Yb in [(j, Yj), (k, Yk)]: H[b][3 + a] += ea * Yb; H[3 + a][b] += ea * Yb
    for j, a in enumerate(cuts):
        for k, b in enumerate(cuts):
            sp = ONE if j == k else 1 - 2 * abs(a - b) / PI
            H[j][k] += (sp - 4 * a * b / PI**2) / 8
        rho = derivatives[j] / PI
        at = sum((abs(ts[j] - ts[k]) for k in range(3) if k != j), R(0)) / 4 - ts[j] / 4 - ts[j].cosh().log()
        H[j][j] += rho * (at - mean / n)
        bcut = (2 * s * a.cos() / (1 - x[j]**2)).log()
        H[j][j] += rho * ((PI / 2 + a).log() + (PI / 2 - a).log() + 2 * bcut) / 4
        for k in range(3):
            if k != j:
                z = C(-abs(ts[j] - ts[k]), ls[j] - ls[k]).exp()
                H[j][j] += rho * (1 - z).log().real / 2
    return M(H)

if __name__ == "__main__":
    import numpy as np
    from numerics.minimizer_identity.anchor.variance import V
    s = 0.92; rng = np.random.default_rng(3); worst = 0
    for trial in range(3):
        y = np.array([-0.352, -0.352, -0.352, 30.0, 0, 2 * np.pi / 3, 4 * np.pi / 3, 0.0]); y[[0, 1, 2, 4, 5, 6]] += rng.uniform(-0.15, 0.15, 6) * (trial > 0)
        idx = [0, 1, 2, 4, 5, 6]; h = 2e-3; F = np.zeros((6, 6)); I8 = np.eye(8) * h
        for p, a in enumerate(idx):
            for q, b in enumerate(idx):
                if q < p: continue
                F[p, q] = F[q, p] = (V(s, y + I8[a] + I8[b]) - V(s, y + I8[a] - I8[b]) - V(s, y - I8[a] + I8[b]) + V(s, y - I8[a] - I8[b])) / (4 * h * h)
        A = hessian3(R(23) / 25, [R(float(v)) for v in y[:3]], [R(float(v)) for v in y[4:7]], 4096)
        Am = np.array([[float(A[i, j].mid()) for j in range(6)] for i in range(6)]); rad = max(float(A[i, j].rad()) for i in range(6) for j in range(6))
        worst = max(worst, np.abs(Am - F).max())
        print("point %d: largest |ball midpoint - difference quotient| %.2e, largest radius %.2e, eigenvalues of the midpoint %s" % (trial, np.abs(Am - F).max(), rad, np.round(np.linalg.eigvalsh(Am), 4)))
