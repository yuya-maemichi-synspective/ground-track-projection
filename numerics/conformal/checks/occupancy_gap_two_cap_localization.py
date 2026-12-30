"""Floating point: where the bounds of mode-bounds.md, section 4, for two cone points in the band and one in
each cap fall to the variance of Mercator, and what the residual of the projection leaves for the cap points.

For each s: the minimizer of the equatorial-pair family and its gap to Mercator; a scan of the larger of the two
bounds over the band latitudes and the longitude difference; the smallest value by descent and the extent of the set
{bound <= V_s(A_M)} around it along the common shift of the band points, their tilt and the longitude difference; and,
at the minimizer of the bound, the radius sqrt((V_s(A_M) - projection bound)/q_1) that V <= V_s(A_M) leaves for the distance of
a cap coefficient from the coefficient the projection chooses, against the half-width 3/1024 of the box of section 6.
No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_two_cap_localization.py.

    uv run --locked python conformal/occupancy_gap_two_cap_localization.py > conformal/occupancy_gap_two_cap_localization.log
"""
import numpy as np
from scipy.optimize import minimize, brentq
from numerics.conformal.checks import occupancy_equatorial_pair_check as ep
from numerics.conformal.checks import occupancy_multi_point_check as mp
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks.occupancy_gap_three_band_check import phase

def bounds(s, xb, xc, lam_bc, N=24):
    """projection bound, coupling term, bound through one cone point, the coefficients chosen for mode 1, q_1"""
    ts = np.arctanh(s * np.clip(np.array([xb, xc]), -1, 1) * (1 - 1e-13)); T, w = phase(s, ts); beta = np.arctanh(s)
    f = np.abs(T - ts[0]) / 4 + np.abs(T - ts[1]) / 4 - np.log(np.cosh(T)); total = w @ f**2 - (w @ f) ** 2; a = {}; q = {}
    for n in range(1, N + 1):
        K = np.stack([np.exp(n * (T - beta)), np.exp(-n * (T + beta))], axis=1)
        B = np.exp(-n * np.abs(T - ts[0])) + np.exp(1j * n * lam_bc) * np.exp(-n * np.abs(T - ts[1]))
        G = (K * w[:, None]).T @ K; coef = np.linalg.solve(G, (K * w[:, None]).T @ B); total += (w @ np.abs(B - K @ coef) ** 2) / (8 * n * n)
        if n <= 2: a[n] = -coef; q[n] = np.linalg.eigvalsh(G)[0] / (8 * n * n)
    corr = sum(abs(a[1][k] ** 2 - a[2][k]) ** 2 / ((1 + abs(a[1][k])) ** 2 / q[1] + 1 / q[2]) for k in range(2))
    return total, corr, sum(mp.joint(s, [xb, xc])), a[1], q[1]

def larger(s, xb, xc, lam_bc):
    p, c, one, _, _ = bounds(s, xb, xc, lam_bc); return max(p + c, one) - pt.mercator(s)

def coupled_modes(s, xb, xc, lam_bc, M=3, N=24):
    """projection bound with N modes plus, for each cap, the smallest value over the unit disk of
    sum_{n<=M} q_n |Z^n - (coefficient chosen for mode n)|^2, by a polar grid and a descent"""
    ts = np.arctanh(s * np.clip(np.array([xb, xc]), -1, 1) * (1 - 1e-13)); T, w = phase(s, ts); beta = np.arctanh(s)
    f = np.abs(T - ts[0]) / 4 + np.abs(T - ts[1]) / 4 - np.log(np.cosh(T)); total = w @ f**2 - (w @ f) ** 2; a = []; q = []
    for n in range(1, N + 1):
        K = np.stack([np.exp(n * (T - beta)), np.exp(-n * (T + beta))], axis=1)
        B = np.exp(-n * np.abs(T - ts[0])) + np.exp(1j * n * lam_bc) * np.exp(-n * np.abs(T - ts[1]))
        G = (K * w[:, None]).T @ K; coef = np.linalg.solve(G, (K * w[:, None]).T @ B); total += (w @ np.abs(B - K @ coef) ** 2) / (8 * n * n)
        if n <= M: a.append(-coef); q.append(np.linalg.eigvalsh(G)[0] / (8 * n * n))
    R, A = np.meshgrid(np.linspace(0, 1, 41), np.linspace(0, 2 * np.pi, 121)[:-1]); Z = (R * np.exp(1j * A)).ravel()
    for k in range(2):
        cost = lambda z: sum(q[n] * np.abs(z ** (n + 1) - a[n][k]) ** 2 for n in range(M))
        z0 = Z[np.argmin(cost(Z))]
        r = minimize(lambda v: cost(complex(v[0], v[1]) / max(1.0, abs(complex(v[0], v[1])))), [z0.real, z0.imag], method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-15))
        total += min(r.fun, cost(z0))
    return total

if __name__ == "__main__":
    BOX = 3 / 1024
    print("The projection bound with the cap coefficients of the first M modes coupled, less V_s(A_M): smallest value over the band points, by descent from the band points of the equatorial-pair family")
    for s in (0.770, 0.772, 0.775, 0.777, 0.778, 0.7788):
        v_mercator = pt.mercator(s); rho, c, v_pair_min = ep.minimum(s); lam_bc = 2 * np.arccos(c); out = []
        for M, N in ((1, 24), (2, 24), (3, 24), (4, 24), (3, 40)):
            r = minimize(lambda z: coupled_modes(s, z[0], z[1], z[2], M, N), [0.0, 0.0, lam_bc], method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-10, maxfev=400)); out.append(f"M={M}, {N} modes: {r.fun - v_mercator:+.6f}")
        print(f"   s = {s}: min_Ce V_s - V_s(A_M) = {v_pair_min - v_mercator:+.6f}; " + "; ".join(out), flush=True)
    print()
    print("With three modes coupled and 40 modes, the larger of that bound and the bound through one cone point, less V_s(A_M)")
    for s in (0.775, 0.778, 0.7788):
        v_mercator = pt.mercator(s); rho, c, v_pair_min = ep.minimum(s); lam_bc = 2 * np.arccos(c)
        g3 = lambda xb, xc, t: max(coupled_modes(s, xb, xc, t, 3, 40), sum(mp.joint(s, [xb, xc]))) - v_mercator
        xs = np.linspace(-0.9, 0.9, 13); angles = np.radians(np.arange(0, 181, 15)); vals = [(g3(xb, xc, t), xb, xc, np.degrees(t)) for i, xb in enumerate(xs) for xc in xs[: i + 1] for t in angles]
        low = min(vals); neg = sum(v[0] <= 0 for v in vals); line = f"   s = {s}: scan of {len(vals)} points: {neg} at or below V_s(A_M), smallest {low[0]:+.6f} at xi=({low[1]:+.2f},{low[2]:+.2f}), {low[3]:.0f} deg; at the band points of the family {g3(0.0, 0.0, lam_bc):+.6f}"
        if g3(0.0, 0.0, lam_bc) < 0:
            def extent(d):
                g = lambda u: g3(u * d[0], u * d[1], lam_bc + u * d[2]); hi = 1e-3
                while g(hi) < 0 and hi < 1.5: hi *= 1.5
                return brentq(g, 0, hi, xtol=1e-6)
            line += f"; half-extent of the set at or below V_s(A_M): common shift of the ordinates {s * (extent((1, 1, 0)) + extent((-1, -1, 0))) / 2:.4f}, tilt {s * (extent((1, -1, 0)) + extent((-1, 1, 0))) / 2:.4f}, longitude difference {(extent((0, 0, 1)) + extent((0, 0, -1))) / 2:.4f} rad, against {BOX:.4f}"
        print(line, flush=True)
    print()
    for s in (0.772, 0.775, 0.7788):
        v_mercator = pt.mercator(s); beta = np.arctanh(s); rho, c, v_pair_min = ep.minimum(s); lam_bc = 2 * np.arccos(c); tc = -np.log(rho)
        print(f"s = {s}: V_s(A_M) = {v_mercator:.6f}; equatorial-pair minimizer: longitude difference {np.degrees(lam_bc):.2f} deg, cap ordinate {tc:.4f} (edge of the band {beta:.4f}), min_Ce V_s - V_s(A_M) = {v_pair_min - v_mercator:+.6f}")
        # scan
        xs = np.linspace(-0.9, 0.9, 13); angles = np.radians(np.arange(0, 181, 15)); neg = []
        for i, xb in enumerate(xs):
            for xc in xs[: i + 1]:
                for t in angles:
                    v = larger(s, xb, xc, t)
                    if v <= 0: neg.append((xb, xc, np.degrees(t), v))
        print(f"   scan of {len(xs) * (len(xs) + 1) // 2 * len(angles)} points, xi in steps of 0.15, angle in steps of 15 deg: {len(neg)} with the larger bound at or below V_s(A_M)" + ("" if not neg else ": " + "; ".join(f"xi=({a:+.2f},{b:+.2f}) {t:.0f} deg {v:+.5f}" for a, b, t, v in neg[:8])))
        r = minimize(lambda z: larger(s, z[0], z[1], z[2]), [0.0, 0.0, lam_bc], method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-13, maxfev=4000)); xb, xc, t0 = r.x
        p, corr, one, a1, q1 = bounds(s, xb, xc, t0)
        print(f"   smallest value of the larger bound: {r.fun:+.6f} at xi = ({xb:+.4f}, {xc:+.4f}), {np.degrees(t0):.2f} deg; there the projection bound less V_s(A_M) is {p - v_mercator:+.6f}, the coupling term {corr:.6f}, the bound through one cone point less V_s(A_M) {one - v_mercator:+.6f}")
        if r.fun < 0:
            def extent(direction):
                g = lambda u: larger(s, xb + u * direction[0], xc + u * direction[1], t0 + u * direction[2])
                hi = 1e-3
                while g(hi) < 0 and hi < 1.5: hi *= 1.5
                return brentq(g, 0, hi, xtol=1e-7) if g(hi) > 0 else float("nan")
            shift = (extent((1, 1, 0)) + extent((-1, -1, 0))) / 2; tilt = (extent((1, -1, 0)) + extent((-1, 1, 0))) / 2; ang = (extent((0, 0, 1)) + extent((0, 0, -1))) / 2
            print(f"   half-extent of the set where the larger bound is at most V_s(A_M), through its smallest point: common shift of xi {shift:.4f} (ordinate {s * shift:.4f}), tilt of xi {tilt:.4f} (ordinate {s * tilt:.4f}), longitude difference {ang:.4f} rad ({np.degrees(ang):.2f} deg); half-width of the box of section 6: {BOX:.4f}")
            radius = np.sqrt(max(v_mercator - p, 0) / q1); Ze = np.exp(beta - tc)
            print(f"   cap coefficients: the projection chooses moduli {abs(a1[0]):.4f}, {abs(a1[1]):.4f}, arguments {np.degrees(np.angle(a1[0])):.2f}, {np.degrees(np.angle(a1[1])):.2f} deg (meridian opposite to the band points: {np.degrees(t0) / 2 + 180 - 360:.2f} deg); the family has the modulus {Ze:.4f}; q_1 = {q1:.6f}")
            print(f"   V <= V_s(A_M) leaves a distance of at most {radius:.4f} from the chosen coefficient, which is {radius / Ze:.4f} in the ordinate and the longitude of a cap point at that modulus, {radius / Ze / BOX:.0f} times the half-width of the box")
        # the loss of the relaxation at the minimizer of the family itself
        ts = np.zeros(2); T, w = phase(s, ts); Z = Ze * np.exp(1j * (lam_bc / 2 + np.pi)); f = np.abs(T) / 2 - np.log(np.cosh(T)); zon = w @ f**2 - (w @ f) ** 2
        full = proj = zon; res = []
        for n in range(1, 25):
            K = np.stack([np.exp(n * (T - beta)), np.exp(-n * (T + beta))], axis=1); B = np.exp(-n * np.abs(T)) * (1 + np.exp(1j * n * lam_bc))
            G = (K * w[:, None]).T @ K; coef = np.linalg.solve(G, (K * w[:, None]).T @ B)
            whole = (w @ np.abs(B + K @ np.array([Z**n, Z**n])) ** 2) / (8 * n * n); part = (w @ np.abs(B - K @ coef) ** 2) / (8 * n * n); full += whole; proj += part; res.append(whole - part)
        print(f"   at the minimizer of the family: variance less V_s(A_M) {v_pair_min - v_mercator:+.6f}; sum of 24 modes with its cap points less V_s(A_M) {full - v_mercator:+.6f}; projection bound less V_s(A_M) {proj - v_mercator:+.6f}")
        print("   what the projection gives away there, by mode 1 to 8: " + " ".join(f"{v:.6f}" for v in res[:8]) + f"; modes 9 to 24 together {sum(res[8:]):.6f}")
        print(flush=True)
