"""Floating point: the variance V_s of a p2 configuration y = (t_1..t_4, lam_1..lam_4) for an orbit with s = sin(iota),
0 < s <= 1. T = artanh(s sin U), U uniform; f = 1/4 sum |T - t_j| - ln cosh T; r_j = exp(-|T - t_j|);
V = Var f + 1/8 sum_{j,l} E Re Li2(r_j r_l e^{i(lam_j - lam_l)}). Gauss-Legendre on the pieces of U cut at the phases
of the cone points inside the band, after a substitution that flattens the integrand at the ends of a piece."""
import numpy as np
from scipy.special import spence
_x, _w = np.polynomial.legendre.leggauss(48); _x = 0.5 * (_x + 1); _w = 0.5 * _w
_px = _x**3 * (10 - 15 * _x + 6 * _x**2); _pw = _w * 30 * _x**2 * (1 - _x)**2
def V(s, y):
    t = np.asarray(y[:4], float); lam = np.asarray(y[4:], float)
    xi = np.tanh(t) / s; inside = np.abs(xi) < 1
    cuts = np.concatenate(([-np.pi / 2], np.sort(np.arcsin(xi[inside])), [np.pi / 2]))
    U = np.concatenate([a + (b - a) * _px for a, b in zip(cuts[:-1], cuts[1:])])
    W = np.concatenate([(b - a) * _pw / np.pi for a, b in zip(cuts[:-1], cuts[1:])])
    x = np.clip(s * np.sin(U), -1 + 1e-16, 1 - 1e-16); T = np.arctanh(x)
    d = np.abs(T[None, :] - t[:, None]); f = 0.25 * d.sum(0) + 0.5 * np.log1p(-x * x)
    r = np.exp(-d); m = W @ f; tot = 0.0; u = r * np.exp(1j * lam)[:, None]
    for j in range(4):
        tot += W @ spence(1 - np.minimum(r[j]**2, 1 - 1e-300)).real
        for l in range(j + 1, 4): tot += 2 * (W @ spence(1 - u[j] * np.conj(u[l])).real)
    return W @ (f - m)**2 + tot / 8
def mercator(s):
    q = s / (1 + np.sqrt(1 - s * s)); return spence(1 - q**4) / 2
