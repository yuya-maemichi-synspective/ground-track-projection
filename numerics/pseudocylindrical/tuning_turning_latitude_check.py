"""Floating point: the dispersion of tuning.py on the maps whose ordinate y = asin(sin phi / sin i_eff) is linear in time,
and the steps of the 97.4 deg track about i_eff = 82.6 deg, where that ordinate has an unbounded derivative and beyond
which it is constant (report.md, section 8.2; tuning.md in notes/).

The speed of a step is taken in three ways:
    differences     speeds of tuning.py: the ordinate as its difference over the step, the abscissa by the Jacobian at the
                    mean latitude and the mean longitude of the step, applied to the differences of latitude and longitude;
    definition      report.md, section 2.1: the linear scale of the map along the great circle of the step at the midpoint
                    of that arc on the sphere, times the arc length of the step;
    mean latitude   as the differences, with the ordinate f'(phi_m) dphi at the mean latitude phi_m of the step.
In the last two f' = cos phi / sqrt(sin^2 i_eff - sin^2 phi) below i_eff and 0 beyond it.  g' is a central difference with
the step 1e-5 rad of tuning.py in all three.

1. The highest latitude of each track; the steps with both ends beyond i_eff and those with one end beyond it; the
   midpoints beyond it, by the mean latitude and on the sphere; the smallest distance of a midpoint from it.
2. The six rows of tuning.md, sigma_ls / CV: by differences, which must give the record; by the definition; with f' at the
   mean latitude.  With y = phi the three are compared too.
3. The 97.4 deg track, by distance of the mean latitude of a step from i_eff: sigma_ls / CV over all steps, over the steps
   inside and over those farther inside than 0.05 to 2 deg, by differences and by the definition.
4. The members named lowest, by each of the three.
5. The 97.4 deg track with the first sample 0 to 9 s after the epoch, the samples 10 s apart: sigma_ls / CV, and the member
   with the lowest sigma_ls.
Each comparison prints PASS or FAIL.
Run from the top of the archive as:

    uv run --locked python numerics/pseudocylindrical/tuning_turning_latitude_check.py > numerics/pseudocylindrical/tuning_turning_latitude_check.log
"""
import contextlib
import io

import numpy as np

from numerics import ROOT
from numerics.tracks import Track, sample_track, satellite_from_elements

with contextlib.redirect_stdout(io.StringIO()) as printed:
    from numerics.pseudocylindrical import tuning as tu

I = tu.I_EFF
WAYS = ("differences", "definition", "mean latitude")


def report(ok, text):
    print(f"   {'PASS' if ok else 'FAIL'}  {text}")
    return bool(ok)


def slope(p, linear):
    """f' of the ordinate"""
    d = np.sin(I) ** 2 - np.sin(p) ** 2
    return np.where(d > 0, np.cos(p) / np.sqrt(np.where(d > 0, d, 1.0)), 0.0) if linear else np.ones_like(p)


def length(g, p, l, dp, dl, linear, h=1e-5):
    """length on the map of the displacement (dp, dl) at latitude p and longitude l"""
    dg = (g(p + h) - g(p - h)) / (2 * h)
    return np.hypot(1.5 * (g(p) * dl + l * dg * dp), slope(p, linear) * dp)


def on_sphere(tr):
    """latitude and longitude of the midpoints, the displacement along the unit tangent, and the arc length of the step"""
    a, b = np.deg2rad(tr.lat_deg), np.deg2rad(tr.lon_deg)
    P = np.stack([np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)], axis=1)
    M, D = P[1:] + P[:-1], P[1:] - P[:-1]
    chord = np.linalg.norm(D, axis=1)
    M, t = M / np.linalg.norm(M, axis=1)[:, None], D / chord[:, None]
    c = np.hypot(M[:, 0], M[:, 1])
    return np.arctan2(M[:, 2], c), np.arctan2(M[:, 1], M[:, 0]), t[:, 2] / c, (M[:, 0] * t[:, 1] - M[:, 1] * t[:, 0]) / c ** 2, 2 * np.arcsin(chord / 2)


def in_coordinates(tr):
    """mean latitude and longitude and the differences, as in speeds of tuning.py"""
    phi, lam = np.deg2rad(tr.lat_deg), np.deg2rad((tr.lon_deg + 180) % 360 - 180)
    dp, dl = np.diff(phi), (np.diff(lam) + np.pi) % (2 * np.pi) - np.pi
    return phi[:-1] + dp / 2, (lam[:-1] + dl / 2 + np.pi) % (2 * np.pi) - np.pi, dp, dl


def speed(way, g, linear, tr):
    if way == "differences":
        return tu.speeds(g, tu.f_lin if linear else tu.f_id, tr)
    if way == "definition":
        p, l, dp, dl, arc = on_sphere(tr)
        return length(g, p, l, dp, dl, linear) * arc / tu.DT
    return length(g, *in_coordinates(tr), linear) / tu.DT


def measures(s):
    return np.std(np.log(s)), s.std() / s.mean()


def members():
    """in the order of tuning.py"""
    out = []
    for linear, word in ((False, "y = phi"), (True, "y linear in time")):
        out += [(f"A(a={a:.2f}), {word}", lambda p, a=a: (1 - a) * tu.g_K(p) + a * tu.g_U(p), linear) for a in np.linspace(0, 1, 21)]
        out += [(f"B(p={q:.1f}), {word}", lambda p, q=q: np.sqrt(1 / 3) * np.cos(p) ** q, linear) for q in np.linspace(0, 2.5, 26)]
    return out


def pairs(r, n=4):
    return " | ".join(f"{a:.{n}f} / {b:.{n}f}" for a, b in r)


def main():
    ALL = members()
    names = [m[0] for m in ALL]
    record = (ROOT / "pseudocylindrical" / "tuning.md").read_text(encoding="utf-8")
    ok = report(printed.getvalue() == record and len(ALL) == 94, "tuning.md is the output of tuning.py, and it has 94 members")

    print(f"\n1. i_eff = {np.rad2deg(I):.4f} deg; track | highest latitude, deg | steps | both ends beyond i_eff | one end beyond | mean latitude beyond | midpoint on the sphere beyond | "
          "smallest distance of a mean latitude and of a midpoint on the sphere from i_eff, deg")
    for (name, *_), tr in zip(tu.ORBITS, tu.TRACKS):
        out = np.abs(np.deg2rad(tr.lat_deg)) > I
        mean, mid = np.abs(in_coordinates(tr)[0]), np.abs(on_sphere(tr)[0])
        print(f"   {name} | {np.abs(tr.lat_deg).max():.4f} | {len(mid)} | {(out[1:] & out[:-1]).sum()} | {(out[1:] ^ out[:-1]).sum()} | {(mean > I).sum()} | {(mid > I).sum()} | "
              f"{np.rad2deg(np.abs(mean - I).min()):.5f} {np.rad2deg(np.abs(mid - I).min()):.5f}")

    S = {w: [[speed(w, g, linear, tr) for tr in tu.TRACKS] for _, g, linear in ALL] for w in WAYS}
    ok &= report(all(np.isfinite(s).all() and (s > 0).all() for w in WAYS for m in S[w] for s in m), "every step of every member has a finite positive speed in the three ways, so the filter of tuning.py leaves none out")
    V = {w: np.array([[measures(s) for s in m] for m in S[w]]) for w in WAYS}       # member, track, measure

    KEY = (("lowest mean sigma_ls", lambda v: v[:, :, 0].mean(1)), ("lowest SSO sigma_ls", lambda v: v[:, 0, 0]), ("lowest max sigma_ls", lambda v: v[:, :, 0].max(1)))
    low = {w: [int(f(V[w]).argmin()) for _, f in KEY] for w in WAYS}
    rows = [("Kavrayskiy VII", 0), ("Kavrayskiy VII, y linear in time", names.index("A(a=0.00), y linear in time")), ("g_U, y linear in time", names.index("A(a=1.00), y linear in time"))]
    rows += [(f"{k}: {names[j]}", j) for (k, _), j in zip(KEY, low["differences"])]
    print("\n2. sigma_ls / CV: 97.4 deg | 51.6 deg | 30 deg | mean")
    full = lambda w, j: pairs(list(V[w][j]) + [V[w][j].mean(0)])
    for label, j in rows:
        print(f"   {label}")
        for w in WAYS if ALL[j][2] else WAYS[:2]:
            print(f"      {w:13s} | {full(w, j)}")
    ok &= report(record.split("\n")[4:10] == [tu.row(label, V["differences"][j]) for label, j in rows], "by differences the six rows are those of tuning.md")
    gap = {(w, l): max(np.abs(V[w][j] - V["differences"][j]).max() for j in range(94) if ALL[j][2] == l) for w in WAYS[1:] for l in (False, True)}
    leo = max(np.abs(V[w][:, 1:] - V["differences"][:, 1:]).max() for w in WAYS[1:])
    print(f"   largest difference from the values by differences, over the members, the tracks and the two measures: with y = phi, definition {gap['definition', False]:.1e}, mean latitude {gap['mean latitude', False]:.1e};"
          f" with y linear in time, definition {gap['definition', True]:.1e}, mean latitude {gap['mean latitude', True]:.1e}; on the tracks at 51.6 and 30 deg alone, over all members {leo:.1e}")
    ok &= report(max(gap["definition", False], gap["mean latitude", False], leo) < 5e-4, "with y = phi, and on the tracks at 51.6 and 30 deg, the three ways agree within 0.0005")
    print("   97.4 deg, the reparameterization alone, sigma_ls by differences with y = phi and with y linear in time: "
          + "; ".join(f"{n} {V['differences'][j][0, 0]:.4f} {V['differences'][j + 47][0, 0]:.4f}" for n, j in (("Kavrayskiy VII", 0), ("A(0.65)", 13), ("g_U", 20))))
    tuned = [j for j in range(94) if V["differences"][j][0, 0] <= V["differences"][low["differences"][2]][0, 0]]
    v = V["differences"][tuned][:, :, 0]
    print(f"   members with sigma_ls at 97.4 deg not above that of {names[low['differences'][2]]}: {len(tuned)}; their smallest sigma_ls at 51.6 deg {v[:, 1].min():.4f}, at 30 deg {v[:, 2].min():.4f}")
    ok &= report((v[:, 1:].min(0) - V["differences"][0][1:, 0] > 0.08).all(), "each of them has the tracks at 51.6 and 30 deg above those of Kavrayskiy VII by more than 0.08")

    print("\n3. 97.4 deg: steps | sigma_ls / CV by differences | by the definition")
    inside = np.rad2deg(I - np.abs(in_coordinates(tu.TRACKS[0])[0]))
    far = 0.0
    for label, j in (("g_U, y linear in time", 67), ("Kavrayskiy VII, y linear in time", 47), ("A(0.65), y linear in time", 60), ("g_U, y = phi", 20), ("Kavrayskiy VII, y = phi", 0), ("A(0.50), y = phi", 10)):
        print(f"   {label}")
        for cut, word in ((None, "all steps"), (0.0, "inside"), *((c, f"more than {c} deg inside") for c in (0.05, 0.1, 0.2, 0.5, 1, 2))):
            m = np.ones(len(inside), bool) if cut is None else inside > cut
            two = [measures(S[w][j][0][m]) for w in WAYS[:2]]
            print(f"      {word:26s} {m.sum():5d} | {pairs(two)}")
            if cut and cut >= 0.05:
                far = max(far, np.abs(np.subtract(*two)).max())
    ok &= report(names[67] == "A(a=1.00), y linear in time" and names[60] == "A(a=0.65), y linear in time" and names[10] == "A(a=0.50), y = phi", "the members of this part are those named")
    ok &= report(far < 5e-4, f"over the steps more than 0.05 deg inside the two evaluations agree within 0.0005: largest difference {far:.5f}")

    print("\n4. the members named lowest")
    for (k, _), *js in zip(KEY, *(low[w] for w in WAYS)):
        print(f"   {k}: " + "; ".join(f"{w} {names[j]}" for w, j in zip(WAYS, js)))
    ok &= report(low["definition"] == low["differences"], "by the definition the three are those of tuning.md")
    print("   lowest SSO sigma_ls and the next, with f' at the mean latitude: " + ", ".join(f"{V['mean latitude'][j][0, 0]:.4f} {names[j]}" for j in np.argsort(V["mean latitude"][:, 0, 0])[:2]))

    print("\n5. 97.4 deg: first sample, s after the epoch | way | sigma_ls / CV of Kavrayskiy VII, y linear in time | of A(0.65), y linear in time | of g_U, y linear in time | lowest sigma_ls and its member")
    n, alt, inc, raan = tu.ORBITS[0]
    fine = sample_track(satellite_from_elements(n, alt, inc, raan), 24 * 3600 + 10, 1.0)
    size, same, span = len(tu.TRACKS[0].lat_deg), 0.0, {w: [] for w in WAYS[:2]}
    for o in range(10):
        tr = Track(n, *(x[o::10][:size] for x in (fine.t_sec, fine.lat_deg, fine.lon_deg)), inc)
        for w in WAYS[:2]:
            v = np.array([measures(speed(w, g, linear, tr)) for _, g, linear in ALL])
            if o == 0:
                same = max(same, np.abs(v - V[w][:, 0]).max())
            j = int(v[:, 0].argmin())
            span[w].append((v[[47, 60, 67]], v[j, 0], names[j]))
            print(f"   {o} | {w:11s} | {pairs(v[[47, 60, 67]])} | {v[j, 0]:.4f} {names[j]}")
    ok &= report(same < 1e-6, "the start at the epoch gives the values of part 2")
    for w in WAYS[:2]:
        a, lows, who = np.array([s[0] for s in span[w]]), [s[1] for s in span[w]], [s[2] for s in span[w]]
        for k, label in enumerate(("Kavrayskiy VII, y linear in time", "A(0.65), y linear in time", "g_U, y linear in time")):
            print(f"   over the ten starts, {w}, {label}: sigma_ls {a[:, k, 0].min():.4f} to {a[:, k, 0].max():.4f}, CV {a[:, k, 1].min():.4f} to {a[:, k, 1].max():.4f}")
        print(f"   over the ten starts, {w}, lowest sigma_ls: {min(lows):.4f} to {max(lows):.4f}; " + ", ".join(f"{m} at {who.count(m)}" for m in sorted(set(who), key=who.index)))
    print("\nPASS" if ok else "\nFAIL")


if __name__ == "__main__":
    main()
