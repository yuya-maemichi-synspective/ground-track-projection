import numpy as np, sys
import pathlib; HERE = pathlib.Path(__file__).resolve().parent
from scipy.optimize import minimize
from numerics.minimizer_identity.polar.polar_variance import V, VN, two_ring
y0 = np.load(HERE / "y0.npy"); v0 = V(y0)
def to_xyz(y):
    z = np.tanh(y[:4]); c = np.sqrt(1 - z * z); return np.stack((c * np.cos(y[4:]), c * np.sin(y[4:]), z), 1)
def from_xyz(P):
    z = np.clip(P[:, 2], -1 + 1e-12, 1 - 1e-12); return np.concatenate((np.arctanh(z), np.arctan2(P[:, 1], P[:, 0])))
def rot(axis_az, a):
    k = np.array([np.cos(axis_az), np.sin(axis_az), 0.0]); K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(a) * K + (1 - np.cos(a)) * K @ K
P0 = to_xyz(y0)
print("rigid tilt of the two-ring minimum about an equatorial axis at azimuth az, by angle a: V - V(y0)")
for az in (0, 22.5, 45, 67.5, 90):
    row = []
    for a in (5, 10, 20, 30, 45, 60, 90):
        y = from_xyz(P0 @ rot(np.radians(az), np.radians(a)).T); row.append(V(y) - v0)
    print("az %5.1f: " % az + " ".join("%.5f" % v for v in row))
# the largest value on the path of smallest variance: maximize over rigid rotations, crude
best = 0
rng = np.random.default_rng(0)
vals = []
for k in range(4000):
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    R = np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)], [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])
    vals.append(V(from_xyz(P0 @ R.T)) - v0)
vals = np.array(vals); print("over 4000 random rigid rotations of the minimizer: V - V(y0) min %.5f median %.5f max %.5f" % (vals.min(), np.median(vals), vals.max()))
