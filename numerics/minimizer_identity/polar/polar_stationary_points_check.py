import numpy as np, sys
import pathlib; HERE = pathlib.Path(__file__).resolve().parent
from scipy.optimize import least_squares
from numerics.minimizer_identity.polar.polar_variance import V
y0 = np.load(HERE / "y0.npy"); v0 = V(y0); Q = np.load(HERE / "Q.npy"); lam = np.load(HERE / "lam.npy")
def grad(y, h=1e-5):
    return np.array([(V(y + h * e) - V(y - h * e)) / (2 * h) for e in np.eye(8)])
def hess(y, h=2e-3):
    n = 8; H = np.zeros((n, n)); F0 = V(y)
    for a in range(n):
        ea = np.zeros(n); ea[a] = h; H[a, a] = (V(y + ea) - 2 * F0 + V(y - ea)) / h**2
        for b in range(a + 1, n):
            eb = np.zeros(n); eb[b] = h
            H[a, b] = H[b, a] = (V(y + ea + eb) - V(y + ea - eb) - V(y - ea + eb) + V(y - ea - eb)) / (4 * h * h)
    return H
def to_xyz(y):
    z = np.tanh(y[:4]); c = np.sqrt(1 - z * z); return np.stack((c * np.cos(y[4:]), c * np.sin(y[4:]), z), 1)
def from_xyz(P):
    z = np.clip(P[:, 2], -1 + 1e-9, 1 - 1e-9); return np.concatenate((np.arctanh(z), np.arctan2(P[:, 1], P[:, 0])))
rng = np.random.default_rng(3); P0 = to_xyz(y0); out = []
for k in range(60):
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    R = np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)], [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])
    y = from_xyz(P0 @ R.T)
    r = least_squares(lambda v: np.concatenate((grad(v), [v[4]])), y, xtol=1e-12, ftol=1e-14, gtol=1e-12, max_nfev=60)
    if np.abs(r.fun[:8]).max() < 1e-7 and np.abs(r.x[:4]).max() < 6:
        ev = np.linalg.eigvalsh(hess(r.x)); neg = int((ev < -1e-5).sum())
        out.append((V(r.x) - v0, neg, tuple(np.round(np.degrees(np.arcsin(np.tanh(np.sort(r.x[:4])))), 2)), tuple(np.round(np.degrees(np.mod(r.x[4:] - r.x[4], 2*np.pi))[np.argsort(r.x[:4])], 1))))
out.sort(); seen = []
for o in out:
    if not seen or abs(o[0] - seen[-1][0]) > 1e-6 or o[1] != seen[-1][1]: seen.append(o); print("V - V(y0) = %.6f  negative eigenvalues %d  latitudes %s  longitudes %s" % o)
# radial profile: (V - V(y0)) / (q/2) along random rays at given q = v^T H0 v
print("ratio (V - V(y0)) / (q / 2) over 400 random directions in the reduced coordinates, at levels of q:")
for q in (2e-5, 1e-4, 2e-4, 5e-4, 1e-3, 2e-3):
    rat = []
    for k in range(400):
        u = rng.normal(size=7); u /= np.linalg.norm(u); v = Q @ (u * np.sqrt(q / lam)); rat.append((V(y0 + v) - v0) / (q / 2))
    print("  q = %.0e: min %.3f  max %.3f" % (q, min(rat), max(rat)))
