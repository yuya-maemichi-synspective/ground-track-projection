import sys, numpy as np
from scipy.optimize import minimize
from numerics.minimizer_identity.anchor.variance import V, mercator
s = float(sys.argv[1]); starts = int(sys.argv[2]); rng = np.random.default_rng(int(1e6 * s))
found = []
for k in range(starts):
    z = rng.uniform(-0.99, 0.99, 4); y = np.concatenate((np.arctanh(z), rng.uniform(0, 2 * np.pi, 4)))
    r = minimize(lambda v: V(s, v), y, method="BFGS", options=dict(gtol=1e-8, maxiter=500))
    lat = np.degrees(np.arcsin(np.tanh(r.x[:4]))); o = np.argsort(lat)
    lon = np.degrees(np.mod(r.x[4:] - r.x[4:][o[0]], 2 * np.pi))[o]
    found.append((r.fun, tuple(np.round(lat[o], 2)), tuple(np.round(lon, 1)), np.abs(r.jac).max()))
found.sort(); cl = []
for f in found:
    if cl and abs(f[0] - cl[-1][0]) < 3e-6: cl[-1][4] += 1
    else: cl.append([f[0], f[1], f[2], f[3], 1])
print("s = %.6f (%.2f deg), Mercator %.8f, %d descents" % (s, np.degrees(np.arcsin(s)), mercator(s), starts))
for c in cl: print("  V = %.8f  latitudes %s  longitudes %s  |grad| %.0e  count %d" % (c[0], [float(v) for v in c[1]], [float(v) for v in c[2]], c[3], c[4]))
