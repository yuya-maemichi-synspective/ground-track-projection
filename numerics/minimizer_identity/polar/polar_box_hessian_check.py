import numpy as np, sys
import pathlib; HERE = pathlib.Path(__file__).resolve().parent
from numerics.minimizer_identity.polar.polar_variance import V, VN
y0 = np.load(HERE / "y0.npy"); v0 = V(y0)
def hess(F, y, h=2e-3):
    n = len(y); H = np.zeros((n, n)); F0 = F(y)
    for a in range(n):
        ea = np.zeros(n); ea[a] = h; H[a, a] = (F(y + ea) - 2 * F0 + F(y - ea)) / h**2
        for b in range(a + 1, n):
            eb = np.zeros(n); eb[b] = h
            H[a, b] = H[b, a] = (F(y + ea + eb) - F(y + ea - eb) - F(y - ea + eb) + F(y - ea - eb)) / (4 * h * h)
    return H
H0 = hess(V, y0); lam, Q = np.linalg.eigh(H0)
rotv = np.concatenate((np.zeros(4), np.ones(4))) / 2.0
# reduced coordinates: orthogonal complement of the rotation
lam = lam[1:]; Q = Q[:, 1:]
print("eigenvalues", np.round(lam, 5))
for i in range(7): print("  vec %d: t %s  lam %s" % (i, np.round(Q[:4, i], 3), np.round(Q[4:, i], 3)))
np.save(HERE / "Q.npy", Q); np.save(HERE / "lam.npy", lam)
rng = np.random.default_rng(5)
for delta in (1e-4, 3e-4, 1e-3, 2e-3):
    w = 1.2 * np.sqrt(2 * delta / lam); mins = []; dv = []; t16 = []; t32 = []
    for k in range(150):
        c = rng.uniform(-1, 1, 7)
        if k < 60: c = np.sign(c)                       # corners
        y = y0 + Q @ (c * w); Hy = hess(V, y)
        P = np.eye(8) - np.outer(rotv, rotv) * 4 / 4.0  # rotv has norm 1
        ev = np.linalg.eigvalsh(Q.T @ Hy @ Q); mins.append(ev[0]); dv.append(V(y) - v0)
    print("delta %.0e: half-widths %s" % (delta, np.round(w, 3)))
    print("   smallest eigenvalue of the reduced Hessian over 150 points of the box: min %.5f, median %.5f;  V - V(y0) on corners: min %.2e" % (min(mins), np.median(mins), min(dv[:60])))
