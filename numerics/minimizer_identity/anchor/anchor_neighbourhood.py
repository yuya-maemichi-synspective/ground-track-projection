"""Floating point, s = 23/25: the variance near the lowest minimum with the cap point anywhere in the cap. Band
coordinates within 0.03 in xi_j = tanh(t_j)/s and 0.04 in the longitudes of the minimum, the fourth cone point at a
random point of the cap. Output: V - V_min, with V_min the value at the minimum, against the colatitude of the cap point, and the smallest eigenvalue, modulo
the rotation about the axis, of the Hessian in a tangent chart of the four points on the sphere."""
import numpy as np
from numerics.minimizer_identity.anchor.variance import V
s = 0.92; rng = np.random.default_rng(11)
from scipy.optimize import minimize_scalar
def conf(xi, lam, colat, az):
    t = np.arctanh(s * np.asarray(xi)); z = np.concatenate((np.tanh(t), [-np.cos(colat)])); lon = np.concatenate((lam, [az]))
    c = np.sqrt(1 - z * z); return np.stack((c * np.cos(lon), c * np.sin(lon), z), 1)
def y_of(P):
    z = np.clip(P[:, 2], -1 + 1e-15, 1 - 1e-15); return np.concatenate((np.arctanh(z), np.arctan2(P[:, 1], P[:, 0])))
W = lambda P: V(s, y_of(P))
def frame(P):
    out = []
    for p in P:
        a = np.array([1.0, 0, 0]) if abs(p[0]) < 0.9 else np.array([0, 1.0, 0]); e1 = np.cross(p, a); e1 /= np.linalg.norm(e1); out.append((e1, np.cross(p, e1)))
    return out
def chart(P, fr, u):
    Q = np.array([P[j] + u[2 * j] * fr[j][0] + u[2 * j + 1] * fr[j][1] for j in range(4)]); return Q / np.linalg.norm(Q, axis=1)[:, None]
def hess(P, h=2e-3):
    fr = frame(P); H = np.zeros((8, 8)); I = np.eye(8) * h; f0 = W(P)
    for a in range(8):
        H[a, a] = (W(chart(P, fr, I[a])) - 2 * f0 + W(chart(P, fr, -I[a]))) / h**2
        for b in range(a + 1, 8):
            H[a, b] = H[b, a] = (W(chart(P, fr, I[a] + I[b])) - W(chart(P, fr, I[a] - I[b])) - W(chart(P, fr, I[b] - I[a])) + W(chart(P, fr, -I[a] - I[b]))) / (4 * h * h)
    return H
r = minimize_scalar(lambda x: W(conf([x, x, x], [0, 2 * np.pi / 3, 4 * np.pi / 3], 1e-9, 0.0)), bounds=(0.2, 0.5), method="bounded", options=dict(xatol=1e-11))
x0 = r.x; v_min = r.fun; lam0 = np.array([0, 2 * np.pi / 3, 4 * np.pi / 3]); cap = np.pi / 2 - np.arcsin(s)
print("minimum: xi = %.6f (latitude %.3f deg, the pole point at the other pole), V_min = %.8f; the cap has the angular radius %.2f deg" % (x0, np.degrees(np.arcsin(s * x0)), v_min, np.degrees(cap)))
print("cap point moved off the pole, band points at the minimum: V - V_min")
for frac in (0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 0.99):
    vals = [W(conf([x0] * 3, lam0, frac * cap, az)) - v_min for az in np.linspace(0, 2 * np.pi / 3, 7)]
    print("   colatitude %5.2f deg: %.6f to %.6f" % (np.degrees(frac * cap), min(vals), max(vals)))
rows = []
for k in range(120):
    xi = x0 + rng.uniform(-0.03, 0.03, 3); lam = lam0 + np.concatenate(([0], rng.uniform(-0.04, 0.04, 2)))
    colat = cap * np.sqrt(rng.uniform(0, 0.98)); az = rng.uniform(0, 2 * np.pi); P = conf(xi, lam, colat, az)
    ev = np.linalg.eigvalsh(hess(P)); rows.append((colat / cap, ev[1], W(P) - v_min, ev[0]))
rows = np.array(rows)
for lo, hi in ((0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)):
    m = (rows[:, 0] >= lo) & (rows[:, 0] < hi)
    print("cap point at %.2f to %.2f of the cap radius, %3d samples: smallest eigenvalue modulo rotation %.4f, smallest V - V_min %.6f" % (lo, hi, m.sum(), rows[m, 1].min(), rows[m, 2].min()))
print("largest |eigenvalue| along the rotation: %.1e" % np.abs(rows[:, 3]).max())
