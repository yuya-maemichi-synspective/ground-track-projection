"""Floating point, for one s: the lowest minimum found by descent from random p2 configurations; the eigenvalues of
its Hessian in a tangent chart of the four cone points on the sphere (eight coordinates, one zero for the rotation
about the axis); the stationary points reached by Gauss-Newton on the gradient from random rigid rotations of the
minimum, with their value above the minimum and their number of negative eigenvalues."""
import sys
import numpy as np
from scipy.optimize import minimize, least_squares
from numerics.minimizer_identity.anchor.variance import V
s = float(sys.argv[1]); rng = np.random.default_rng(int(1e6 * s) + 1)
def y_of(P):
    z = np.clip(P[:, 2], -1 + 1e-15, 1 - 1e-15); return np.concatenate((np.arctanh(z), np.arctan2(P[:, 1], P[:, 0])))
def xyz(y):
    z = np.tanh(y[:4]); c = 1 / np.cosh(y[:4]); return np.stack((c * np.cos(y[4:]), c * np.sin(y[4:]), z), 1)
def frame(P):
    out = []
    for p in P:
        a = np.array([1.0, 0, 0]) if abs(p[0]) < 0.9 else np.array([0, 1.0, 0]); e1 = np.cross(p, a); e1 /= np.linalg.norm(e1); out.append((e1, np.cross(p, e1)))
    return out
def chart(P, fr, u):
    Q = np.array([P[j] + u[2 * j] * fr[j][0] + u[2 * j + 1] * fr[j][1] for j in range(4)]); return Q / np.linalg.norm(Q, axis=1)[:, None]
def W(P): return V(s, y_of(P))
def grad(P, fr, h=1e-5):
    return np.array([(W(chart(P, fr, h * e)) - W(chart(P, fr, -h * e))) / (2 * h) for e in np.eye(8)])
def hess(P, fr, h=2e-3):
    H = np.zeros((8, 8)); I = np.eye(8) * h; f0 = W(P)
    for a in range(8):
        H[a, a] = (W(chart(P, fr, I[a])) - 2 * f0 + W(chart(P, fr, -I[a]))) / h**2
        for b in range(a + 1, 8):
            H[a, b] = H[b, a] = (W(chart(P, fr, I[a] + I[b])) - W(chart(P, fr, I[a] - I[b])) - W(chart(P, fr, I[b] - I[a])) + W(chart(P, fr, -I[a] - I[b]))) / (4 * h * h)
    return H
def descend(P):
    for it in range(6):
        fr = frame(P); r = minimize(lambda u: W(chart(P, fr, u)), np.zeros(8), method="BFGS", options=dict(gtol=1e-9)); P = chart(P, fr, r.x)
        if np.abs(r.x).max() < 1e-7: break
    return P
def describe(P):
    lat = np.degrees(np.arcsin(P[:, 2])); o = np.argsort(lat); lon = np.degrees(np.arctan2(P[:, 1], P[:, 0])); lon = np.mod(lon - lon[o[0]], 360)
    return "latitudes %s longitudes %s" % ([round(float(v), 2) for v in lat[o]], [round(float(v), 1) for v in lon[o]])
best = None
for k in range(24):
    v = rng.normal(size=(4, 3)); P = descend(v / np.linalg.norm(v, axis=1)[:, None]); val = W(P)
    if best is None or val < best[0] - 1e-9: best = (val, P)
v_min, P0 = best; fr0 = frame(P0); ev = np.linalg.eigvalsh(hess(P0, fr0))
print("s = %.6f (%.2f deg): lowest minimum of 24 descents V = %.8f, %s" % (s, np.degrees(np.arcsin(s)), v_min, describe(P0)))
print("  Hessian eigenvalues:", np.round(ev, 5))
out = []
for k in range(80):
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    R = np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)], [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])
    P = P0 @ R.T
    for it in range(8):
        fr = frame(P); r = least_squares(lambda u: grad(chart(P, fr, u), frame(chart(P, fr, u))), np.zeros(8), xtol=1e-12, ftol=1e-14, gtol=1e-12, max_nfev=12); P = chart(P, fr, r.x)
        if np.abs(r.x).max() < 1e-8: break
    fr = frame(P); g = np.abs(grad(P, fr)).max()
    if g < 1e-7:
        e = np.linalg.eigvalsh(hess(P, fr)); out.append((W(P) - v_min, int((e < -1e-5).sum()), describe(P)))
out.sort(); last = None
for o in out:
    if last is None or abs(o[0] - last[0]) > 2e-6 or o[1] != last[1]: print("  V - min = %+.6f  negative eigenvalues %d  %s" % o); last = o
