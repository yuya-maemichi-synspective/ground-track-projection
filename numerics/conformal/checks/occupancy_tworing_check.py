"""Checks of the reduced variance of the two-ring family (occupancy_tworing.py).

1. Reduced variance against the kernel quadrature; first variation against differences of the reduced variance.
2. Outside the band: sign of the first variation, its upper bound, the limit of the variance and its closed form.
3. Stationary points of the reduced variance on a grid scan, by inclination.
4. Hessian along the family: the block formulas against central differences of the kernel quadrature in all
   eight coordinates.
5. Eigenvalues along the two branches, and the variance against V_s(A_M).
6. Inclinations at which eigenvalues change sign on the branch of maxima, and at which the variance of the
   branch of minima equals V_s(A_M).
7. The polar orbit.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_tworing_check.py.
"""
import numpy as np
from scipy.optimize import brentq
from numerics.conformal.checks.occupancy_tworing import two_ring_variance, slope, mercator_variance, hessian_parts, stationary_points, latitude, prob, PI, STATS
from numerics.conformal.checks.occupancy_square import family, variance

SQ = [0.0, PI / 2, PI, 3 * PI / 2]
sn = lambda inc: np.sin(np.deg2rad(inc)) if inc < 90 else 1.0
tl = lambda lat: np.arctanh(np.sin(np.deg2rad(lat)))

if __name__ == "__main__":
    print("1. reduced variance F_s(t) against the kernel quadrature, and F_s'(t) against central differences of F_s (h = 1e-4)")
    worst = [0.0, 0.0]
    for inc, lat in ((10.0, 3.0), (10.0, 8.17065), (30.0, 12.0), (45.0, 7.71594), (60.0, 27.96178), (60.0, 59.2), (60.0, 75.0), (82.6, 20.0), (82.6, 82.0), (82.6, 88.0)):
        s, t = sn(inc), tl(lat); e = two_ring_variance(s, t)[0]; k = family(t, inc); sl = slope(s, t); fd = (two_ring_variance(s, t + 1e-4)[0] - two_ring_variance(s, t - 1e-4)[0]) / 2e-4
        worst = [max(worst[0], abs(e - k)), max(worst[1], abs(sl - fd))]
        print(f"   iota = {inc}, rings at {lat} deg: F_s = {e:.12f}, kernel quadrature {k:.12f}; F_s' = {sl:+.10f}, difference quotient {fd:+.10f}")
    print(f"   largest |F_s - kernel quadrature| = {worst[0]:.1e}; largest |F_s' - difference quotient| = {worst[1]:.1e}")

    print("\n2. outside the band, t >= beta: F_s' < exp(-4 t) (1 - E exp(4 T)) < 0; limit of F_s; Var[ln cosh T] against Li2(tan^4(iota/2)) / 2")
    from numerics.conformal.checks.occupancy_tworing import _expect
    for inc in (5.0, 30.0, 60.0, 82.6, 89.0):
        s = sn(inc); beta = np.arctanh(s); e4 = _expect([lambda T, X: np.cosh(4 * T)], s, 50.0)[0]; row = []
        for f in (1.0, 1.02, 1.3, 2.0, 4.0):
            t = f * beta; sl = slope(s, t); bd = np.exp(-4 * t) * (1 - e4); row.append((sl, bd))
        cq, cc = mercator_variance(s)
        print(f"   iota = {inc}: F_s' at t = beta x (1, 1.02, 1.3, 2, 4): " + ", ".join(f"{a:+.3e}" for a, b in row) + f"; largest F_s' - bound: {max(a - b for a, b in row):+.1e}; "
              f"F_s(beta + 6) - Var[ln cosh T] = {two_ring_variance(s, beta + 6)[0] - cq:+.1e}; Var[ln cosh T] = {cq:.12f}, closed form {cc:.12f}")

    print("\n3. stationary points of F_s on 0 < t < beta: sign changes of F_s' on 400 phases and 40 points next to the turning latitude; ring latitudes in degrees")
    INCS = (3.0, 5.3, 5.35, 5.39, 5.45, 5.6, 6.0, 10.0, 20.0, 30.0, 40.0, 43.9, 44.0, 45.0, 50.0, 60.0, 70.0, 80.0, 82.6, 85.0, 89.0, 89.9)
    table = {}
    for inc in INCS:
        s = sn(inc); roots = stationary_points(s); table[inc] = roots
        print(f"   iota = {inc:5.2f}: {len(roots)} stationary point(s)" + "".join(f"; {latitude(t):.5f} deg (residual {slope(s, t):+.1e}, F_s = {two_ring_variance(s, t)[0]:.10f})" for t in roots)
              + f"; F_s'(0+) = {slope(s, 1e-6) / 1e-6:+.4f} t, F_s'(beta) = {slope(s, np.arctanh(s)):+.4f}")

    print("\n4. Hessian in the eight coordinates at members of the family: block formulas against central differences of the kernel quadrature (h = 2e-3)")
    def hessian_fd(inc, t, h=2e-3):
        x0 = np.array([t, -t, t, -t] + SQ); f = lambda x: variance(x[:4], x[4:], inc); f0 = f(x0); H = np.zeros((8, 8)); E = np.eye(8) * h
        fp = [f(x0 + E[k]) for k in range(8)]; fm = [f(x0 - E[k]) for k in range(8)]
        for j in range(8):
            H[j, j] = (fp[j] - 2 * f0 + fm[j]) / h**2
            for l in range(j):
                H[j, l] = H[l, j] = (f(x0 + E[j] + E[l]) - f(x0 + E[j] - E[l]) - f(x0 - E[j] + E[l]) + f(x0 - E[j] - E[l])) / (4 * h * h)
        return H
    for inc, t, what in ((60.0, table[60.0][0], "minimum of the family"), (60.0, table[60.0][1], "maximum of the family"), (10.0, table[10.0][0], "maximum of the family"),
                         (30.0, tl(12.0), "not stationary"), (82.6, tl(20.0), "not stationary"), (82.6, table[82.6][0], "minimum of the family")):
        s = sn(inc); hp = hessian_parts(s, t); H = hessian_fd(inc, t); ev = np.sort(np.linalg.eigvalsh(H))
        sg = np.array([1, -1, 1, -1.0]); U = np.diag(np.concatenate([sg, np.ones(4)])); Hu = U @ H @ U                    # u_j = (-1)^j dt_j
        lat_b, lon_b, mix = Hu[:4, :4], Hu[4:, 4:], Hu[:4, 4:]
        print(f"   iota = {inc}, rings at {latitude(t):.4f} deg ({what}): largest |eigenvalue by differences - by formula| = {np.abs(ev - hp['eigenvalues']).max():.1e}")
        print(f"      by differences: " + " ".join(f"{x:+.6f}" for x in ev)); print(f"      by formula:     " + " ".join(f"{x:+.6f}" for x in hp['eigenvalues']))
        print(f"      blocks in u: latitude adjacent {lat_b[0, 1]:+.6f} (-C/8 = {-hp['C'] / 8:+.6f}), opposite {lat_b[0, 2]:+.6f} (S/8 = {hp['S'] / 8:+.6f}), row sum {lat_b[0].sum():+.6f} (ell = {hp['ell']:+.6f}); "
              f"longitude adjacent {lon_b[0, 1]:+.6f} (-a/8 = {-hp['a'] / 8:+.6f}), opposite {lon_b[0, 2]:+.6f} (-b/8 = {-hp['b'] / 8:+.6f}); mixed row {' '.join(f'{x:+.6f}' for x in mix[0])} (|Q|/8 = {hp['Q'] / 8:.6f})")

    print("\n5. along the branches: F_s'' = 4 ell, eigenvalues, number of negative eigenvalues, variance against V_s(A_M)")
    for inc in INCS:
        s = sn(inc); cq = mercator_variance(s)[1]
        for k, t in enumerate(table[inc]):
            hp = hessian_parts(s, t); e = two_ring_variance(s, t)[0]; name = "maximum of the family" if hp["ell"] < 0 else "minimum of the family"
            neg = int(hp["separation"] < 0) + int(hp["common shift"] < 0) + int(hp["twist"] < 0) + 2 * int(hp["tilt"][0] < 0) + 2 * int(hp["tilt"][1] < 0)
            print(f"   iota = {inc:5.2f}, {name} at {latitude(t):8.5f} deg: F_s'' = {4 * hp['ell']:+.5f}, common shift {hp['common shift']:+.5f}, twist {hp['twist']:+.5f}, tilt {hp['tilt'][0]:+.5f} {hp['tilt'][1]:+.5f}; negative eigenvalues {neg}; "
                  f"F_s = {e:.8f}, V_s(A_M) {cq:.8f}, F_s - V_s(A_M) = {e - cq:+.6f}; sigma = {np.sqrt(e):.5f}")

    print("\n6. changes of sign along the branches")
    low = lambda inc: stationary_points(sn(inc), n=300)[-1]; up = lambda inc: stationary_points(sn(inc), n=300)[0]      # largest and smallest stationary t
    r = brentq(lambda i: hessian_parts(sn(i), low(i))["tilt"][0], 5.35, 5.39, xtol=1e-7); print(f"   branch of maxima: smallest tilt eigenvalue vanishes at iota = {r:.5f} deg, rings at {latitude(low(r)):.4f} deg")
    r = brentq(lambda i: hessian_parts(sn(i), low(i))["common shift"], 5.39, 6.0, xtol=1e-7); print(f"   branch of maxima: common-shift eigenvalue vanishes at iota = {r:.5f} deg, rings at {latitude(low(r)):.4f} deg")
    r = brentq(lambda i: two_ring_variance(sn(i), up(i))[0] - mercator_variance(sn(i))[1], 45.0, 60.0, xtol=1e-9); print(f"   branch of minima: variance equals V_s(A_M) at iota = {r:.6f} deg, rings at {latitude(up(r)):.4f} deg, F_s = {two_ring_variance(sn(r), up(r))[0]:.8f}")
    from numerics.conformal.checks.occupancy_square import Lam, roots as sq_roots
    sq = lambda i: family(0.0, i); r2 = brentq(lambda i: sq(i) - mercator_variance(sn(i))[1], 30.0, 70.0, xtol=1e-9); print(f"   the square: variance equals V_s(A_M) at iota = {r2:.6f} deg, F_s = {sq(r2):.8f}")

    print("\n7. polar orbit, s = 1")
    roots = stationary_points(1.0)
    for t in roots:
        hp = hessian_parts(1.0, t); e = two_ring_variance(1.0, t)[0]
        print(f"   stationary point at {latitude(t):.6f} deg (t = {t:.8f}, residual {slope(1.0, t):+.1e}): F_s = {e:.10f}, sigma = {np.sqrt(e):.6f}; F_s'' = {4 * hp['ell']:+.5f}, common shift {hp['common shift']:+.5f}, twist {hp['twist']:+.5f}, tilt {hp['tilt'][0]:+.5f} {hp['tilt'][1]:+.5f}")
    print(f"   number of stationary points found on 0 < t < 12: {len(roots)}; regular tetrahedron at {np.degrees(np.arcsin(1 / np.sqrt(3))):.6f} deg; V_1(A_M) = pi^2/12 = {PI**2 / 12:.10f}; F_s'(12) = {slope(1.0, 12.0):+.2e}")
    print(f"\nquadrature: {STATS['integrals']} integrals; {STATS['flagged']} flagged by QUADPACK as not reaching the requested tolerance 1e-11, with error estimates up to {STATS['largest flagged error estimate']:.1e}; largest error estimate overall {STATS['largest error estimate']:.1e}")
