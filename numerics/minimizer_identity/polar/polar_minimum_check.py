import pathlib; HERE = pathlib.Path(__file__).resolve().parent
import numpy as np, sys
from scipy.optimize import minimize, minimize_scalar
from numerics.minimizer_identity.polar.polar_variance import V, VN, two_ring
r = minimize_scalar(lambda p: V(two_ring(p)), bounds=(20, 50), method="bounded", options=dict(xatol=1e-10))
print("two-ring minimum: ring latitude %.6f deg, V = %.10f" % (r.x, r.fun))
y0 = two_ring(r.x); v_min = r.fun
for N in (4, 8, 12, 20, 40, 80): print("N=%d  V^(N) at the minimum = %.8f, tail = %.2e" % (N, VN(y0, N), v_min - VN(y0, N)))
# Hessian by central differences, modulo rotation
def hess(F, y, h=2e-3):
    n = len(y); H = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            ea = np.zeros(n); eb = np.zeros(n); ea[a] = h; eb[b] = h
            H[a, b] = H[b, a] = (F(y + ea + eb) - F(y + ea - eb) - F(y - ea + eb) + F(y - ea - eb)) / (4 * h * h)
    return H
H = hess(V, y0); print("Hessian eigenvalues (8 coordinates, one zero for the rotation):", np.round(np.linalg.eigvalsh(H), 5))
g = np.array([(V(y0 + 1e-4 * e) - V(y0 - 1e-4 * e)) / 2e-4 for e in np.eye(8)]); print("gradient max", abs(g).max())
np.save(HERE / "y0.npy", y0)
