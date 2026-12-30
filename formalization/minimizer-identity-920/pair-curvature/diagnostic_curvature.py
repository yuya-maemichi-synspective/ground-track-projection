"""Numerical checks of (2) and the curvature proof. No interval claims."""
from itertools import product
from functools import cache
import numpy as np
from scipy.special import roots_legendre, spence
import certify_curvature as cert

s = 0.92
alpha, beta = 2*np.pi/3, np.arctanh(s)
base = -0.352178477751431
g, w = roots_legendre(96)
z = np.sin(g*np.pi/2)
wt = w*np.cos(g*np.pi/2)/4


@cache
def energy(X, Y, Z):
    x, y, a = 0.185*X, 0.185*Y, 0.361*Z
    t, u, theta = base+x, base+y, alpha+a
    angles = np.arcsin(np.tanh([t, u])/s)
    ends = np.unique([-np.pi/2, *angles, np.pi/2])
    widths = np.diff(ends)[:, None]
    phase = (ends[:-1, None]+widths*(1+z)/2).ravel()
    weights = (widths*wt).ravel()
    T = np.arctanh(s*np.sin(phase))
    h = -np.log(np.cosh(T))-T/4
    mean = lambda f: weights@f
    cov = lambda f, g: mean(f*g)-mean(f)*mean(g)

    def point(v):
        q = np.abs(T-v)
        c = mean(np.exp(T-q-beta))
        A = (cov(q, q)/16+cov(h, q)/2
             +mean(spence(-np.expm1(-2*q)))/8-9*c*c/8)
        return A, c, q

    A, c, q = point(t)
    B, C, Q = point(u)
    cross = spence(1-np.exp(-q-Q+1j*theta)).real
    P = (A+B)/2+cov(q, Q)/8+mean(cross)/4-9*c*C*np.cos(theta)/4
    return 1000*(P-0.075*((x*x+y*y)/4+x*y))


def hessian(v, step):
    def diff(direction):
        return (energy(*(v+step*direction))-2*energy(*v)
                +energy(*(v-step*direction)))/step**2
    a, b, c = np.eye(3)
    cross = lambda x, y: (diff(x+y)-diff(x-y))/4
    return np.array([diff(a), diff(b), cross(a,b), cross(a,c), cross(b,c), diff(c)])


def check_angles(x, y, at_reference):
    # Closed proof cells. At a shared edge select the cell to its right.
    def index(v):
        return min(cert.M-1, int((v+1)*cert.M/2))

    i, j = sorted((index(x), index(y)))
    pair = cert.angular_pair(i, j)
    for a in (-1, -0.5, 0, 0.5, 1):
        if a == 0:
            value = float(at_reference)
        else:
            step = 0.002
            value = (energy(x,y,a+step)-2*energy(x,y,a)+energy(x,y,a-step))/step**2
        lo, hi = cert.angular_bounds(pair, index(a))
        if not (lo <= value <= hi and value > 2.6):
            raise ArithmeticError(("angular containment", x, y, a, value, lo, hi))


def run():
    worst = 0
    for x, y in product((-1, -0.5, 0, 0.5, 1), repeat=2):
        v = np.array([x, y, 0])
        fine = hessian(v, 0.002)
        coarse = hessian(v, 0.004)
        worst = max(worst, np.max(np.abs(fine-coarse)))
        balls = cert.hessian(int(x*cert.N), int(y*cert.N))
        if not all(b.contains(float(f)) for b,f in zip(balls, fine[:5])):
            raise ArithmeticError((v, fine, balls))
        check_angles(x, y, fine[5])
    print("125 angular differences in the certified intervals at five angles")
    print("25 stencils at the reference angle, maximum step change %.3g" % worst)
    if worst >= 1e-5:
        raise ArithmeticError("step")
    origin = energy(0,0,0)
    slope = [(energy(*v)-energy(*(-v)))/0.0002 for v in 0.0001*np.eye(3)]
    residual = []
    for v in product((-1,-0.5,0,0.5,1), repeat=3):
        if any(v):
            residual.append((energy(*v)-origin-np.dot(slope,v))/(1000*np.dot(v,v)))
    print("124 tangent residuals, minimum per squared length %.8g" % min(residual))
    corner = hessian(np.array([-1,-1,-1]), 0.002)
    print("scaled xx at (-1,-1,-1) %.6f" % corner[0])
    if min(residual) <= 1e-5 or corner[0] >= 0:
        raise ArithmeticError("residual or corner")
    print("PASS")


if __name__ == "__main__":
    run()
