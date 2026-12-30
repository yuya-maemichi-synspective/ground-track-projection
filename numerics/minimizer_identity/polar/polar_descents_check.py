import numpy as np, time, sys
from scipy.optimize import minimize
from numerics.minimizer_identity.polar.polar_variance import V, two_ring
v_two_ring = 0.0339079475
rng = np.random.default_rng(1)
t0 = time.time(); V(two_ring(30.0)); print("one evaluation: %.2f ms" % (1e3 * (time.time() - t0)))
found = []
for k in range(240):
    z = rng.uniform(-0.995, 0.995, 4); y = np.concatenate((np.arctanh(z), rng.uniform(0, 2 * np.pi, 4)))
    r = minimize(V, y, method="BFGS", options=dict(gtol=1e-8, maxiter=400))
    y = r.x; t = np.sort(y[:4])
    found.append((r.fun, tuple(np.round(np.degrees(np.arcsin(np.tanh(t))), 2)), np.linalg.norm(r.jac)))
found.sort()
vals = np.array([f[0] for f in found])
print("smallest value %.10f, excess over the two-ring minimum %.2e" % (vals[0], vals[0] - v_two_ring))
# cluster by value
cl = []
for f in found:
    if cl and abs(f[0] - cl[-1][0]) < 2e-6: cl[-1][2] += 1
    else: cl.append([f[0], f[1], 1, f[2]])
for c in cl: print("V = %.8f  (+%.5f)  latitudes %s  count %d  |grad| %.1e" % (c[0], c[0] - v_two_ring, c[1], c[2], c[3]))
