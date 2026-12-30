"""Floating point: checks of oblique_lee.ObliqueLee, for report.md, section 7.2.
Run from the top of the archive:

    uv run --locked python numerics/conformal/oblique_lee_check.py > numerics/conformal/oblique_lee_check.log

1. The scale by differences of the forward map against the closed forms (lee.Lee.scale and ObliqueLee.scale) at
   random points of the whole sphere; the forward map against lee.Lee.forward where that quadrature is accurate.
2. Agreement of the charts of two vertices modulo the tiling group.
3. Continuity of the unfolded 24 h tracks of the fleet.
4. Fleet sigma_ls from the step lengths in the plane.
5. The images of the cone points and the area of one copy of the sphere.
Checks 1 to 4 run for the meridian pair at 35 W, the default of the module, and at 32 W, the longitude of the
row of M regular in the table of fleet metrics of report.md, section 7.2; the track values depend on this longitude in the third decimal. Each check prints PASS or FAIL against the bound stated on its line.
"""
from numerics import ROOT
import json

import numpy as np
from numerics.conformal.oblique_lee import ALPHA_DEG, AREA, K0, L, ObliqueLee, unit
from numerics.conformal.lee import Lee
from numerics.conformal.reeval import midpoints, omm_sats
from numerics.tracks import sample_track

FLEET = str(ROOT / "conformal/fleet_2026-12-07.json")
REPORT_ROW = np.array([0.176, 0.197, 0.194, 0.170])
verdict = lambda ok: "PASS" if ok else "FAIL"
failures = []


def report(ok, text):
    print(f"   {verdict(ok)}  {text}")
    if not ok:
        failures.append(text)


def orbit_distance(m, w, target):
    s, t = m.nearest_element(w, target)
    return np.abs(s * w + t - target)


def random_sphere(seed, n):
    rng = np.random.default_rng(seed)
    return np.degrees(np.arcsin(rng.uniform(-1, 1, n))), rng.uniform(-180, 180, n)


def arc_distance_deg(P, a, b):
    """Angular distance from unit vectors P to the great-circle arc from a to b (shorter than 180 deg)."""
    n = np.cross(a, b); n /= np.linalg.norm(n)
    q = P - (P @ n)[:, None] * n; q /= np.linalg.norm(q, axis=1, keepdims=True)
    inside = (np.cross(a, q) @ n >= 0) & (np.cross(q, b) @ n >= 0)
    d_plane = np.abs(np.arcsin(np.clip(P @ n, -1, 1)))
    d_ends = np.minimum(np.arccos(np.clip(P @ a, -1, 1)), np.arccos(np.clip(P @ b, -1, 1)))
    return np.degrees(np.where(inside, d_plane, d_ends))


def check_scale(m, lon0):
    print(f"1. scale by differences against the closed forms, meridian pair at {lon0:+.0f} deg")
    lat, lon = random_sphere(2, 40000); h = 1e-5
    w0, w1 = m.forward_vec(unit(lat - h, lon)), m.forward_vec(unit(lat + h, lon))
    k_num = orbit_distance(m, w1, w0) / np.radians(2 * h)
    lee = Lee(ALPHA_DEG, lon0, 0.0)
    rel_lee = np.abs(k_num / lee.scale(lat, lon) - 1); rel_own = np.abs(k_num / m.scale(lat, lon) - 1)
    P = unit(lat, lon)
    near_cut = np.min([arc_distance_deg(P, m.V[j], -m.V[0]) for j in (1, 2, 3)], axis=0) < 2.0
    report(rel_lee.max() < 1e-6, f"against Lee.scale, 40000 random points of the whole sphere: largest relative difference"
           f" {rel_lee.max():.1e}, above 1e-6: {(rel_lee > 1e-6).sum()} points (bound 1e-6)")
    report(rel_lee[near_cut].max() < 1e-6, f"the {near_cut.sum()} of them within 2 deg of the three cuts of Lee.forward:"
           f" largest {rel_lee[near_cut].max():.1e} (bound 1e-6)")
    report(rel_own.max() < 1e-6, f"against ObliqueLee.scale = K0 prod chord^(-1/2), K0 = {K0:.6f}: largest {rel_own.max():.1e} (bound 1e-6)")
    quarter = np.argmax(P @ m.V.T, axis=1) == 0
    xl, yl = lee.forward(lat[quarter], lon[quarter])
    d = orbit_distance(m, m.forward_vec(P[quarter]), np.exp(1j * np.radians(m.rot_deg)) * (xl + 1j * yl))
    report(d.max() < 1e-9, f"against Lee.forward turned by rot, the {quarter.sum()} points nearest to V0, modulo the group:"
           f" largest distance {d.max():.1e} (bound 1e-9)")


def check_charts(m, lon0):
    print(f"2. agreement of charts modulo the group, meridian pair at {lon0:+.0f} deg")
    P = unit(*random_sphere(3, 40000))
    order = np.argsort(-(P @ m.V.T), axis=1); j, k = order[:, 0], order[:, 1]
    # (a) points moved onto the boundary between the regions of their two nearest vertices
    diff = m.V[j] - m.V[k]
    Q = P - ((P * diff).sum(1) / (diff * diff).sum(1))[:, None] * diff; Q /= np.linalg.norm(Q, axis=1, keepdims=True)
    dots = Q @ m.V.T; on = np.sort(dots, axis=1)[:, -2] >= np.sort(dots, axis=1)[:, -1] - 1e-12
    on &= (np.argsort(-dots, axis=1)[:, 2:] != j[:, None]).all(1) & (np.argsort(-dots, axis=1)[:, 2:] != k[:, None]).all(1)
    worst, count = 0.0, 0
    for a in range(4):
        for b in range(4):
            sel = on & (j == a) & (k == b)
            if sel.any():
                worst = max(worst, orbit_distance(m, m.chart(Q[sel], a), m.chart(Q[sel], b)).max()); count += sel.sum()
    report(worst < 1e-12, f"{count} points on the six boundaries: largest distance between the two charts {worst:.1e} (bound 1e-12)")
    # (b) points off the boundary where the chart of the second nearest vertex has |zeta| <= 0.6
    worst, count = 0.0, 0
    for a in range(4):
        for b in range(4):
            sel = (j == a) & (k == b)
            if not sel.any(): continue
            zeta = np.hypot(P[sel] @ m.e1[b], P[sel] @ m.e2[b]) / (np.sqrt(2) * (1 + P[sel] @ m.V[b]))
            keep = zeta <= 0.6
            worst = max(worst, orbit_distance(m, m.chart(P[sel][keep], a), m.chart(P[sel][keep], b)).max()); count += keep.sum()
    report(worst < 1e-12, f"{count} random points with |zeta| <= 0.6 in the chart of the second nearest vertex:"
           f" largest distance {worst:.1e} (bound 1e-12)")


def fleet_tracks():
    with open(FLEET) as file:
        inc = np.array([r["INCLINATION"] for r in json.load(file)])
    return [sample_track(s, 24 * 3600, 10.0) for s in omm_sats(FLEET)], inc


def check_tracks(m, lon0, tracks, inc):
    print(f"3. continuity of the unfolded 24 h tracks at 10 s, meridian pair at {lon0:+.0f} deg")
    ratios_out, ratios_all, nearest, sig, sig_closed = [], [], [], [], []
    for tr in tracks:
        P, M, arc = midpoints(tr.lat_deg, tr.lon_deg)
        z = m.unfold(m.forward_vec(P))[0]; step = np.abs(np.diff(z))
        ratio = step / (m.scale_vec(M) * arc)
        dist = np.degrees(np.arccos(np.clip((M @ m.V.T).max(1), -1, 1)))
        ratios_out.append(ratio[dist > 1.0]); ratios_all.append(ratio); nearest.append(np.degrees(np.arccos(np.clip((P @ m.V.T).max(), -1, 1))))
        sig.append(np.std(np.log(step))); sig_closed.append(np.std(np.log(m.scale_vec(M) * arc)))
    out = np.concatenate(ratios_out); allr = np.concatenate(ratios_all)
    report(out.max() <= 1.5, f"{len(out)} steps farther than 1 deg from every cone point: step / (k at the midpoint x ground distance)"
           f" between {out.min():.6f} and {out.max():.6f} (bound 1.5)")
    print(f"         all {len(allr)} steps: between {allr.min():.4f} and {allr.max():.4f}; nearest sample to a cone point {min(nearest):.3f} deg;"
          f" {len(allr) - len(out)} steps within 1 deg")
    print(f"4. fleet sigma_ls from the step lengths in the plane, meridian pair at {lon0:+.0f} deg")
    sig, sig_closed = np.array(sig), np.array(sig_closed); sso = inc > 90
    got = np.array([sig.mean(), sig.max(), sig[sso].mean(), sig[~sso].mean()])
    ref = np.array([sig_closed.mean(), sig_closed.max(), sig_closed[sso].mean(), sig_closed[~sso].mean()])
    names = "mean, max, SSO group, 38-50 group"
    print(f"         {names}: plane steps {', '.join(f'{v:.4f}' for v in got)}; closed form at the midpoints {', '.join(f'{v:.4f}' for v in ref)}")
    report(bool((np.round(got, 3) == np.round(ref, 3)).all()), "the two agree when rounded to three decimals")
    if lon0 == -32.0:
        report(bool((np.round(got, 3) == REPORT_ROW).all()), f"rounded to three decimals {', '.join(f'{v:.3f}' for v in got)}: the row of M regular in report.md, section 7.2, 0.176, 0.197, 0.194, 0.170,"
               " computed there for 32 W")
    else:
        print(f"         rounded to three decimals {', '.join(f'{v:.3f}' for v in got)}; the row of M regular in report.md, section 7.2, 0.176, 0.197, 0.194, 0.170, is for 32 W")
    print(f"         largest difference per satellite between the two measures: {np.abs(sig - sig_closed).max():.1e}")


def check_plane():
    print("5. the plane (rot = 0)")
    m = ObliqueLee(-35.0, 0.0)
    w = m.forward_vec(m.V); target = L * np.array([0, 1, np.exp(-1j * np.pi / 3), np.exp(1j * np.pi / 3)])
    for (lat, lon), wj, cj in zip(m.vertices_deg, w, target):
        print(f"         ({lat:+8.4f}, {((lon + 180) % 360) - 180:+9.4f}) -> {wj.real:+.6f} {wj.imag:+.6f} i")
    # near c_j the map is 2 sqrt(zeta): a rounding error of 1e-16 in the position of a vertex is 2e-8 in the plane
    report(np.abs(w - target).max() < 1e-7, f"the cone points go to 0, L, L exp(-i pi/3), L exp(+i pi/3), L = {L:.6f}:"
           f" largest deviation {np.abs(w - target).max():.1e} (bound 1e-7; the map is a square root there, so 1e-16 on the sphere is 2e-8 in the plane)")
    # the edges: samples of each great-circle arc, unfolded, lie on one line; with the distances from the first
    # and the last sample to the orbits of the end points the length is L; the midpoint of the arc goes to the
    # midpoint of the segment listed by ObliqueLee.edges
    worst_line, worst_len, worst_mid = 0.0, 0.0, 0.0
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (3, 2)]
    for (a, b), (za, zb) in zip(pairs, m.edges()):
        f = np.linspace(0, 1, 2001)[1:-1, None]; ang = np.arccos(m.V[a] @ m.V[b])
        arc = (np.sin((1 - f) * ang) * m.V[a] + np.sin(f * ang) * m.V[b]) / np.sin(ang)
        z = m.unfold(m.forward_vec(arc))[0]
        rel = (z - z[0]) / (z[-1] - z[0])
        worst_line = max(worst_line, np.abs(rel.imag).max() * abs(z[-1] - z[0]))
        length = orbit_distance(m, m.c[a], z[0]) + abs(z[-1] - z[0]) + orbit_distance(m, m.c[b], z[-1])
        worst_len = max(worst_len, abs(length - L), abs(abs(zb - za) - L))
        worst_mid = max(worst_mid, orbit_distance(m, m.forward_vec(arc[999:1000]), 0.5 * (za + zb))[0])
    report(max(worst_line, worst_mid) < 1e-12 and worst_len < 1e-7, f"the six edges go to the segments of ObliqueLee.edges: 1999 samples of an edge"
           f" within {worst_line:.1e} of one line (bound 1e-12), length within {worst_len:.1e} of L (bound 1e-7), midpoint within {worst_mid:.1e} (bound 1e-12)")
    # (a) each region is slit along the cut of its chart; its image is bounded by the image of the boundary of the
    # region and a segment through c_j, so by Green's formula about c_j its area is 1/2 sum Im(conj(z_i) z_(i+1)).
    total, areas = 0.0, []
    for j in range(4):
        phi = np.linspace(-np.pi, np.pi, 6 * 4000 + 1); phi[0] += 1e-13; phi[-1] -= 1e-13
        d = np.cos(phi)[:, None] * m.e1[j] + np.sin(phi)[:, None] * m.e2[j]
        others = [k for k in range(4) if k != j]
        with np.errstate(divide="ignore"):
            theta = np.min([np.where(d @ m.V[k] > 0, np.arctan((1 - m.V[k] @ m.V[j]) / (d @ m.V[k])), np.inf) for k in others], axis=0)
        B = np.cos(theta)[:, None] * m.V[j] + np.sin(theta)[:, None] * d
        z = m.chart(B, j) - m.c[j]
        areas.append(0.5 * np.sum((z[:-1].conjugate() * z[1:]).imag)); total += areas[-1]
    report(abs(total / AREA - 1) < 1e-9, f"area of one copy, sum over the four regions of the area inside the image of the boundary:"
           f" {total:.9f} = {' + '.join(f'{a:.6f}' for a in areas)}; sqrt(3) L^2 = {AREA:.9f} (bound 1e-9 relative)")
    # (b) images of the triangles of a 0.25 deg latitude-longitude mesh, each unfolded from its first corner
    lat = np.linspace(-90, 90, 721); lon = np.linspace(-180, 180, 1441)
    W = m.forward_vec(unit(*np.meshgrid(lat, lon, indexing="ij")))
    def tri(a, b, c):
        sb, tb = m.nearest_element(b, a); sc, tc = m.nearest_element(c, a)
        return 0.5 * np.abs(((sb * b + tb - a).conjugate() * (sc * c + tc - a)).imag)
    mesh = (tri(W[:-1, :-1], W[1:, :-1], W[:-1, 1:]) + tri(W[1:, 1:], W[1:, :-1], W[:-1, 1:])).sum()
    report(abs(mesh / AREA - 1) < 1e-3, f"area of one copy, images of the 2 x 720 x 1440 triangles of a 0.25 deg mesh: {mesh:.5f} (bound 1e-3 relative)")


if __name__ == "__main__":
    import platform, scipy
    print(f"Python {platform.python_version()}, NumPy {np.__version__}, SciPy {scipy.__version__}")
    tracks, inc = fleet_tracks()
    for lon0 in (-35.0, -32.0):
        m = ObliqueLee(lon0)
        check_scale(m, lon0); check_charts(m, lon0); check_tracks(m, lon0, tracks, inc)
    check_plane()
    print(f"{'all checks pass' if not failures else str(len(failures)) + ' check(s) fail'}")
    if failures: raise SystemExit(1)
