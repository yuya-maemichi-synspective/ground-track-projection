#!/usr/bin/env python3
r"""Ball arithmetic: at s = 23/25 the variance is strictly convex on a box around the pole-triangle minimum, in the
seven coordinates (t_1, t_2, t_3, lam_2, lam_3, x, y) with lam_1 = 0 and zeta = x + i y = e^{beta - t_c + i lam_c} the
coefficient of the cone point in the northern cap, beta = artanh s; zeta = 0 is the pole.

For band points b and a cap coefficient zeta, with E_n = e^{-n(beta - T)},
    V(b, zeta) = V(b, 0) + sum_n [2 Re(conj(zeta)^n a_n(b)) + g_n |zeta|^{2n}] / (8 n^2),
    a_n = sum_j e^{i n lam_j} c_n(t_j),   c_n(t) = E[e^{-n|T - t|} E_n],   g_n = E[E_n^2].
The Hessian of V(b, 0) comes from identity_hessian3.py.  Of the sum the program keeps the terms with a_n for
n <= MODES and the term g_1 |zeta|^2 / 8.  The terms g_n |zeta|^{2n}, n >= 2, are convex and are left out, which
lowers the Hessian in the Loewner order.  The terms with a_n for n > MODES enter every entry as an interval of radius
TAIL = (9/4) rho^{MODES+1} / (1 - rho), rho = e^{-(beta - t_max)} >= |c_n|^{1/n}; the bound of an entry of the mode n
by (9/4) rho^n uses |c_n| <= rho^n, |c_n'| <= n rho^n, |c_n''| <= (n^2 + 2 n p) rho^n with the density p <= 1/2 of T.
c_n = e^{-n(t+beta)} M_n + e^{n(t-beta)} (1 - F), c_n' = n [-e^{-n(t+beta)} M_n + e^{n(t-beta)} (1 - F)],
c_n'' = n^2 c_n - 2 n e^{n(t-beta)} p, with M_n(t) = E[e^{2nT}; T < t], enclosed between its values at the ends of
the ball of t by Arb's integrator, and F(t) = P(T < t).

Test: let H_c be the matrix of the binary64 midpoints and RHO the largest row sum of the distances of the entries
from them, so that every symmetric matrix of the enclosure is H_c + E with the spectral norm of E at most RHO.  With
Q the eigenvectors of H_c in binary64, every row of Q^T (H_c - RHO) Q, evaluated in ball arithmetic, has its diagonal
entry above the sum of the moduli of the others; so H_c - RHO is positive definite, and so is H_c + E.
"""
import os, sys
import numpy as np
from flint import arb as R, acb as C, arb_mat as M, ctx
from identity_hessian3 import hessian3, PI
ctx.prec = 88
S = R(23) / 25
MODES = 10

def integral(fn, lo, hi):
    v = C.integral(lambda z, analytic: fn(z), C(lo), C(hi), rel_tol=R(2)**-60, abs_tol=R(2)**-60)
    return v.real / PI

def cap_tables(t):
    """c_n, c_n', c_n'' for n = 1..MODES on the ball t, and the density p of T there"""
    beta = S.atanh(); out = []
    lo, hi = R(t.lower()), R(t.upper())
    a_lo, a_hi = (lo.tanh() / S).asin(), (hi.tanh() / S).asin()
    x = t.tanh(); a = (x / S).asin(); p = (1 - x * x) / (S * a.cos()) / PI; F = R(1) / 2 + a / PI
    for n in range(1, MODES + 1):
        f = lambda z, n=n: ((1 + S * z.sin()) / (1 - S * z.sin()))**n
        Mn = integral(f, -PI / 2, a_lo).union(integral(f, -PI / 2, a_hi))
        A = (-n * (t + beta)).exp() * Mn; B = (n * (t - beta)).exp() * (1 - F)
        c = A + B; out.append((c, n * (B - A), n * n * c - 2 * n * (n * (t - beta)).exp() * p))
    return out, p

def g(n):
    beta = S.atanh(); return (-2 * n * beta).exp() * integral(lambda z: ((1 + S * z.sin()) / (1 - S * z.sin()))**n, -PI / 2, PI / 2)

def hessian7(ts, l2, l3, x, y, panels):
    ls = [R(0), l2, l3]; H3 = hessian3(S, ts, ls, panels)
    H = [[R(0)] * 8 for _ in range(8)]
    for i in range(6):
        for j in range(6): H[i][j] = H3[i, j]
    tabs = [cap_tables(t) for t in ts]; beta = S.atanh()
    assert all(tb[1] < R(1) / 2 for tb in tabs)
    zbar = C(x, -y)
    for n in range(1, MODES + 1):
        Zn = zbar**n; Zn1 = n * zbar**(n - 1); Zn2 = n * (n - 1) * zbar**(n - 2) if n >= 2 else C(0)
        k = R(1) / (4 * n * n)
        for j in range(3):
            c, c1, c2 = tabs[j][0][n - 1]; A = C(0, n * ls[j]).exp(); AZ = A * Zn; AZ1 = A * Zn1; AZ2 = A * Zn2
            H[j][j] += k * c2 * AZ.real
            v = -k * n * c1 * AZ.imag; H[j][3 + j] += v; H[3 + j][j] += v
            H[3 + j][3 + j] += -k * n * n * c * AZ.real
            for (row, val) in ((j, k * c1 * AZ1.real), (3 + j, -k * n * c * AZ1.imag)):
                H[row][6] += val; H[6][row] += val
            for (row, val) in ((j, k * c1 * AZ1.imag), (3 + j, k * n * c * AZ1.real)):
                H[row][7] += val; H[7][row] += val
            H[6][6] += k * c * AZ2.real; H[7][7] += -k * c * AZ2.real
            v = k * c * AZ2.imag; H[6][7] += v; H[7][6] += v
    g1 = g(1); H[6][6] += g1 / 4; H[7][7] += g1 / 4
    tmax = max(R(t.upper()) for t in ts); rho = (-(beta - tmax)).exp(); tail = R(9) / 4 * rho**(MODES + 1) / (1 - rho)
    keep = [0, 1, 2, 4, 5, 6, 7]
    return M([[H[i][j] + R(0, tail.upper()) for j in keep] for i in keep]), tail

def positive_definite(H):
    n = H.nrows(); mid = np.array([[float(H[i, j].mid()) for j in range(n)] for i in range(n)]); mid = (mid + mid.T) / 2
    dist = [[abs(H[i, j] - R(float(mid[i, j]))) for j in range(n)] for i in range(n)]
    rho = max(sum(row, R(0)).upper() for row in dist); rho = R(rho)
    lam, Q = np.linalg.eigh(mid); Qm = M([[R(float(Q[i, j])) for j in range(n)] for i in range(n)])
    Hc = M([[R(float(mid[i, j])) - (rho if i == j else 0) for j in range(n)] for i in range(n)])
    A = Qm.transpose() * Hc * Qm
    margins = [A[i, i] - sum((abs(A[i, j]) for j in range(n) if j != i), R(0)) for i in range(n)]
    return all(m > 0 for m in margins), lam, min(float(m.lower()) for m in margins)

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    r_band, r_cap, panels = [float(v) for v in sys.argv[1:3]] + [int(sys.argv[3])] if len(sys.argv) > 3 else (0.002, 0.02, 4096)
    t0 = -(S * R(3677) / 10000).atanh()
    ball = lambda c, r: c + R(0, r)
    H, tail = hessian7([ball(t0, r_band)] * 3, ball(2 * PI / 3, r_band), ball(4 * PI / 3, r_band), R(0, r_cap), R(0, r_cap), panels)
    ok, lam, margin = positive_definite(H)
    print("box: |t_j - t0| <= %g with tanh(t0) = -s 3677/10000, |lam_2 - 2pi/3|, |lam_3 - 4pi/3| <= %g, |x|, |y| <= %g; %d panels" % (r_band, r_band, r_cap, panels))
    print("eigenvalues of the midpoint", np.round(lam, 5)); print("largest radius of an entry %.2e, tail %.1e, g_1 %s" % (max(float(H[i, j].rad()) for i in range(7) for j in range(7)), float(tail.upper()), g(1).str(8)))
    print("smallest row margin of Q^T (H_c - RHO) Q %.5f" % margin); print("PASS" if ok else "FAIL")
    if not ok: raise SystemExit(1)
