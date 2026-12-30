"""Floating point: the variance V_1 of a p2 configuration for the polar orbit (s = 1), and its truncation to N
longitude modes. A configuration is y = (t_1..t_4, lam_1..lam_4): Mercator ordinates and longitudes of the four cone
points. T = artanh(sin U), U uniform on (-pi/2, pi/2); f = 1/4 sum |T - t_j| - ln cosh T; r_j = exp(-|T - t_j|);
V = Var f + 1/8 sum_{j,l} E Re Li2(r_j r_l e^{i(lam_j - lam_l)}),  V^(N) = Var f + 1/8 sum_{n<=N} E|B_n|^2 / n^2,
B_n = sum_j r_j^n e^{i n lam_j}. Quadrature: Gauss-Legendre on the pieces of U cut at the phases of the t_j, after a
substitution that flattens the integrand at both ends of a piece."""
import numpy as np
from scipy.special import spence

_x, _w = np.polynomial.legendre.leggauss(48)
_x = 0.5 * (_x + 1); _w = 0.5 * _w
# x -> x^3 (10 - 15 x + 6 x^2): two vanishing derivatives at both ends
_px = _x**3 * (10 - 15 * _x + 6 * _x**2); _pw = _w * 30 * _x**2 * (1 - _x)**2

def nodes(t):
    """phases U and weights (summing to 1) for the pieces cut at the phases of t"""
    cuts = np.concatenate(([-np.pi / 2], np.sort(np.arcsin(np.tanh(np.asarray(t, float)))), [np.pi / 2]))
    U = []; W = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        if b - a < 1e-15: continue
        U.append(a + (b - a) * _px); W.append((b - a) * _pw / np.pi)
    return np.concatenate(U), np.concatenate(W)

def parts(y):
    t = np.asarray(y[:4], float); lam = np.asarray(y[4:], float)
    U, W = nodes(t)
    sU = np.sin(U); T = np.arctanh(np.clip(sU, -1 + 1e-16, 1 - 1e-16))
    d = np.abs(T[None, :] - t[:, None])
    lncosh = -0.5 * np.log1p(-np.clip(sU, -1 + 1e-16, 1 - 1e-16)**2)
    f = 0.25 * d.sum(0) - lncosh
    r = np.exp(-d)
    return W, f, r, lam

def li2(z):
    return spence(1 - z)

def V(y):
    W, f, r, lam = parts(y)
    m = W @ f; var = W @ (f - m)**2
    u = r * np.exp(1j * lam)[:, None]
    tot = 0.0
    for j in range(4):
        tot += W @ li2(np.minimum(r[j]**2, 1 - 1e-300)).real
        for l in range(j + 1, 4):
            tot += 2 * (W @ li2(u[j] * np.conj(u[l])).real)
    return var + tot / 8

def VN(y, N):
    W, f, r, lam = parts(y)
    m = W @ f; var = W @ (f - m)**2
    tot = 0.0
    for n in range(1, N + 1):
        B = (r**n * np.exp(1j * n * lam)[:, None]).sum(0)
        tot += (W @ (B.real**2 + B.imag**2)) / n**2
    return var + tot / 8

def two_ring(phi_deg):
    t0 = np.arctanh(np.sin(np.radians(phi_deg)))
    return np.array([t0, t0, -t0, -t0, 0, np.pi, np.pi / 2, 3 * np.pi / 2])
