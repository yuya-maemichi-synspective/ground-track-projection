"""Floating point: more digits for the recorded values of report.md that lie half way between two values of the rounding
used there.  A record of three decimals that ends in 5 does not decide its rounding to two decimals: 0.595 can stand for
0.59528 and for 0.59497.

Each value is computed as in the program behind the record, with the functions of that program wherever they can be
imported, and is printed with six decimals.  A line passes if the value rounds to the recorded digits; it ends with the
value rounded half up, from the six decimals, to the digits of report.md.  The recorded digits are read from the logs.

1. Section 6.3, sigma_ls and CV_eps by inclination, mean over six nodes: reeval.metrics, against reeval_sweep.md; and the
   largest difference over the seven maps between the prograde orbit at 82.6 deg and the retrograde one at 97.4 deg,
   which passes if the values of all seven maps at both inclinations round to the recorded digits.
2. Section 7.2, dispersion of ln k by inclination under the occupancy measure, 720 arguments of latitude by 2880
   longitudes and 360000 longitudes at 0 deg: opt4.occupancy_points, lnk and wstd, against opt4_check.log, part 2.
3. Section 7.2, F_mean of the two-ring family with the rings at 45 deg: occupancy_kernel.sigma, against
   occupancy_inclination_range_check.log, part 5.
4. The 24 h tracks of the fleet, each from its own epoch:
   sections 2.3 and 7.2, the standard deviation of ln v per satellite, against opt4_check.log, part 5;
   sections 7.2 and 9.2, the largest sigma_ls on the oblique Lee map with the meridian pair at 30 W, from the lengths of
   the steps in the plane, against oblique_lee_variations.log;
   section 8.3, two cylindrical maps under a cap on the axis ratio, from cylindrical_axis_ratio_maps.json, against
   cylindrical_axis_ratio_check.log.
5. Section 3.2, the crossings of one meridian per orbit at 97.4 deg, mean over six nodes:
   window_and_edge_crossing_check.track and crossings, against window_and_edge_crossing_check.log.
6. Section 8.3, the axis ratio of Kavrayskiy VII at the equator and the angular deformation omega that belongs to its
   largest axis ratio up to 85 deg, from the formula and on the grid of cylindrical_axis_ratio_check.py, part 3, which has
   no function for it; against cylindrical_axis_ratio_check.log.  omega is not recorded there, and the line passes if the
   axis ratio rounds to the recorded digits.
7. Section 7.2, the smallest F_mean found for the signature 442: the search of signatures_fleet_check.py for this signature
   and objective, from the same starts, against signatures_fleet_check.log, part 3.
The program needs pyproj, sgp4 and skyfield and takes about one minute.  Run from the top of the archive as:

    uv run --locked python numerics/conformal/checks/rounding_records_check.py > numerics/conformal/checks/rounding_records_check.log
"""
import json
import re
from decimal import ROUND_HALF_UP, Decimal

import numpy as np

from numerics import ROOT
from numerics.conformal.checks import cylindrical_axis_ratio_check as cap
from numerics.conformal.checks import signatures_fleet_check as signatures
from numerics.conformal.checks import window_and_edge_crossing_check as crossing
from numerics.conformal.checks.occupancy_kernel import sigma, unit as point
from numerics.conformal.oblique_lee import ObliqueLee
from numerics.conformal.opt4 import REF, lnk, occupancy_points, unit, wstd
from numerics.conformal.reeval import metrics, midpoints, omm_sats
from numerics.tracks import sample_track, satellite_from_elements

HERE = ROOT / "conformal"
SWEEP = {5: ["sigma_ls, Lee edge-up", "sigma_ls, Lee vertex-up"], 0: ["sigma_ls, Lee edge-up", "CV_eps, Lee edge-up"], 15: ["sigma_ls, August"],
         30: ["sigma_ls, Lagrange", "CV_eps, August"], 55: ["CV_eps, Lee edge-up", "CV_eps, Mercator"], 65: ["CV_eps, Lee vertex-up", "CV_eps, Mercator"],
         75: ["sigma_ls, Lagrange", "CV_eps, Lagrange"], 82.6: ["sigma_ls, Mercator", "sigma_ls, Lagrange"], 87: ["sigma_ls, Peirce", "sigma_ls, Mercator"]}
OCCUPANCY = [("Lee edge-up", 0), ("Lee edge-up", 82.6), ("Peirce", 45)]
ok = True


def read(name):
    return (HERE / name).read_text(encoding="utf-8")


def show(label, value, recorded, places, checked=None):
    """One line: the value, the record, the value rounded half up to the given number of decimals."""
    global ok
    digits = len(recorded.split(".")[1])
    good = f"{value if checked is None else checked:.{digits}f}" == recorded
    ok &= good
    short = Decimal(f"{value:.6f}").quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)
    print(f"   {'PASS' if good else 'FAIL'}  {label}: {value:.6f}  recorded {'' if checked is None else 'axis ratio '}{recorded}; to {places} decimal{'' if places == 1 else 's'} {short}", flush=True)


def sweep():
    global ok
    print("1. section 6.3, 24 h, mean over six nodes, against reeval_sweep.md")
    lines = [l.strip("|").split("|") for l in read("reeval_sweep.md").splitlines() if l.startswith("|")]
    names = [x.strip() for x in lines[0][1:]]
    table = {l[0].strip(): dict(zip(names, [x.split("/") for x in l[1:]])) for l in lines[2:]}
    for inc in sorted(SWEEP):
        tracks = [sample_track(satellite_from_elements("s", 500, inc, node), 24 * 3600, 10.0) for node in range(0, 360, 60)]
        for item in SWEEP[inc]:
            metric, name = item.split(", ")
            j = ("sigma_ls", "CV_eps").index(metric)
            value = np.mean([metrics(name, t.lat_deg, t.lon_deg, 10.0)[j] for t in tracks])
            show(f"6.3 {item}, {inc} deg", value, table[str(inc)][name][j].strip(), 2)
    both = {}
    for inc in (82.6, 97.4):
        tracks = [sample_track(satellite_from_elements("s", 500, inc, node), 24 * 3600, 10.0) for node in range(0, 360, 60)]
        both[inc] = {n: np.mean([metrics(n, t.lat_deg, t.lon_deg, 10.0)[:2] for t in tracks], axis=0) for n in names}
    for j, metric in enumerate(("sigma_ls", "CV_eps")):
        good = all(f"{both[i][n][j]:.3f}" == table[str(i)][n][j].strip() for i in both for n in names)
        ok &= good
        gap, name = max((abs(both[82.6][n][j] - both[97.4][n][j]), n) for n in names)
        short = Decimal(f"{gap:.6f}").quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)
        print(f"   {'PASS' if good else 'FAIL'}  6.3 {metric}, largest difference between 82.6 and 97.4 deg: {gap:.6f}  recorded values {table['82.6'][name][j].strip()} and"
              f" {table['97.4'][name][j].strip()}, {name}; to 3 decimals {short}", flush=True)


def occupancy():
    print("\n2. section 7.2, dispersion of ln k by inclination, against opt4_check.log, part 2")
    part = read("opt4_check.log").split("\n2. ")[1].split("\n3. ")[0]
    for name, inc in OCCUPANCY:
        if inc == 0:
            lon = (np.arange(360000) + 0.5) * 0.001
            points = unit(np.zeros(lon.size), lon)
        else:
            points = occupancy_points(inc, 720, 2880)
        row, = re.findall(rf"^ +{inc} +(0\..*)$", part, re.M)
        show(f"7.2 occupancy, {name}, {inc} deg", wstd(lnk(points, REF[name])), row.split()[list(REF).index(name)], 2)


def two_ring(records):
    print("\n3. section 7.2, two-ring family, against occupancy_inclination_range_check.log, part 5")
    A = np.array([point(45, 0), point(-45, 90), point(45, 180), point(-45, 270)])
    value = np.mean([sigma(A, [0.5] * 4, inc_deg=min(r["INCLINATION"], 180 - r["INCLINATION"])) for r in records])
    recorded, = re.findall(r"^ +45\.00 +([\d.]+) +[\d.]+$", read("checks/occupancy_inclination_range_check.log"), re.M)
    show("7.2 F_mean of the two-ring family at 45 deg", value, recorded, 4)


def fleet():
    print("\n4. the tracks of the fleet, against opt4_check.log, oblique_lee_variations.log and cylindrical_axis_ratio_check.log")
    tracks = [sample_track(s, 24 * 3600, 10.0) for s in omm_sats(str(HERE / "fleet_2026-12-07.json"))]
    mids = [midpoints(t.lat_deg, t.lon_deg) for t in tracks]
    v = [np.log(arc / 10.0).std() for _, _, arc in mids]
    low, high = re.search(r"std\(ln v\) per satellite: min ([\d.]+)  max ([\d.]+)", read("opt4_check.log")).groups()
    show("7.2 std of ln v on the tracks, smallest", min(v), low, 3)
    show("7.2 std of ln v on the tracks, largest", max(v), high, 3)
    m = ObliqueLee(-30.0)
    value = max(np.std(np.log(np.abs(np.diff(m.unfold(m.forward_vec(P))[0])))) for P, _, _ in mids)
    recorded, = re.findall(r"^ +-30\.00 \|[^|]*\| [\d.]+ ([\d.]+) [\d.]+ [\d.]+ \|", read("oblique_lee_variations.log"), re.M)
    show("7.2 sigma_ls of the oblique Lee map at 30 W, maximum, steps in the plane", value, recorded, 3)
    maps = json.loads(read("checks/cylindrical_axis_ratio_maps.json"))
    geo = [(np.radians(t.lat_deg), np.radians(t.lon_deg), t.t_sec) for t in tracks]
    log = read("checks/cylindrical_axis_ratio_check.log")
    for bound, name, j in (("1.5", "mean", 0), ("2.0", "max", 1)):
        y = cap.ordinate(np.array(maps[f"{bound}/mean"]))[0]
        s = np.array([np.std(np.log(cap.speeds(*g, y))) for g in geo])
        row = re.search(rf"axis ratio <= {bound} .*chosen for the mean.*\n.*\n +tracks, sigma_ls (.*)", log)[1].split(" / ")
        show(f"8.3 cylindrical, R = {bound.replace('.0', '')}, for the mean, {name}", (s.mean(), s.max())[j], row[j], 3)


def meridian():
    print("\n5. section 3.2, crossings of the meridian 180 deg per orbit, against window_and_edge_crossing_check.log")
    count = []
    for node in range(0, 360, 60):
        t, period = crossing.track(97.4, node)
        count.append(int(np.sum(crossing.crossings(t.lon_deg, 180))) / (crossing.DAY / period))
    recorded, = re.findall(r"i =  97\.4: [\d.]+ \| [\d.]+ \| ([\d.]+) ", read("checks/window_and_edge_crossing_check.log"))
    show("3.2 crossings of one meridian per orbit at 97.4 deg", np.mean(count), recorded, 1)


def kavrayskiy():
    print("\n6. section 8.3, Kavrayskiy VII, against cylindrical_axis_ratio_check.log, part 3")
    p, lam = np.meshgrid(np.radians(np.linspace(0, 85.0, 3401)), np.radians(np.linspace(0, 180, 721)), indexing="ij")
    r = np.sqrt(np.pi**2 / 3 - p * p)
    east, skew = 1.5 / np.pi * r / np.cos(p), -1.5 / np.pi * lam * p / r
    trace = east**2 + skew**2 + 1
    ratio = (trace + np.sqrt(trace * trace - 4 * east**2)) / 2 / east
    top, equator = re.search(r"up to 85\.0 deg: ([\d.]+); at the equator ([\d.]+)", read("checks/cylindrical_axis_ratio_check.log")).groups()
    show("8.3 Kavrayskiy VII, axis ratio at the equator", ratio[0, 0], equator, 2)
    show("8.3 Kavrayskiy VII, largest axis ratio, band 85 deg", ratio.max(), top, 1)
    omega = np.degrees(2 * np.arcsin((ratio.max() - 1) / (ratio.max() + 1)))
    show("8.3 Kavrayskiy VII, omega in degrees, band 85 deg", omega, top, 0, checked=ratio.max())


def signature_442():
    print("\n7. section 7.2, search for the signature 442 and F_mean, against signatures_fleet_check.log, part 3")
    rng = np.random.default_rng(0)
    for name in ("2222", "2222", "333", "333"):                         # the starts of the four searches before this one
        for _ in range(signatures.STARTS):
            rng.uniform(-1, 1, len(signatures.SIG[name]))
            rng.uniform(-np.pi, np.pi, len(signatures.SIG[name]) - 1)
    w = signatures.SIG["442"]
    ends = signatures.search(w, 0, rng)
    value = min(signatures.objectives(la, lo, w, signatures.FINE)[0] for _, la, lo in ends[:3])
    recorded, = re.findall(r"^   442 +0\.750 0\.750 0\.500 +([\d.]+) ", read("checks/signatures_fleet_check.log"), re.M)
    show("7.2 smallest F_mean found for the signature 442", value, recorded, 3)


if __name__ == "__main__":
    with open(HERE / "fleet_2026-12-07.json") as file:
        records = json.load(file)
    sweep()
    occupancy()
    two_ring(records)
    fleet()
    meridian()
    kavrayskiy()
    signature_442()
    print("\nPASS" if ok else "\nFAIL")
    raise SystemExit(0 if ok else 1)
