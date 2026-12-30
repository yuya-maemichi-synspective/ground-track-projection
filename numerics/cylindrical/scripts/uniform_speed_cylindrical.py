"""The cylindrical map  x = lam, y = Y_kappa(phi),  Y' = sqrt(sec^2 phi + kappa),
with kappa = sec^2 i - 2 q sec i, draws every circular track of inclination i and node-drift ratio q
at constant map speed |sec i - q| (units of the mean motion).

Checks: (1) closed form of Y_kappa against quadrature; (2) speed along a simulated circular track by
finite differences of map coordinates; (3) the closed form of the log-speed variance of any other
circular orbit on the same map against simulation; (4) SGP4 tracks of the fleet on the map tuned to
each satellite; (5) for comparison, Snyder's cylindrical satellite-tracking map (tracks straight:
y' = c (a w - q)/sqrt(1 - a^2 w), so the map speed is proportional to |a w - q|)."""
import math, sys
import numpy as np
from scipy.integrate import quad
from numerics.cylindrical.scripts.orbit_model import load_fleet, q_ratio, circular_track, sgp4_subpoints, li2

def Y(phi, kappa):
    """Closed form of int_0^phi sqrt(sec^2 t + kappa) dt, kappa >= 0."""
    s = np.sin(phi)
    return (np.sqrt(kappa) * np.arcsin(s * np.sqrt(kappa / (1 + kappa)))
            + np.arctanh(s / np.sqrt(1 + kappa * np.cos(phi) ** 2)))

def kappa_exact(inc_deg, q):
    sec = 1 / math.cos(math.radians(inc_deg))
    return sec * sec - 2 * q * sec

def sigma_closed(inc_deg, q, kappa):
    """Std of ln(map speed) of a circular orbit (inc, q) on the map Y_kappa, occupancy (time) measure."""
    a = math.cos(math.radians(inc_deg)); s2 = 1 - a * a
    A = q * q + kappa; B = 1 - 2 * a * q - kappa * a * a
    st2 = A * s2 / (A + B)                       # sin^2 of the auxiliary angle
    p = (1 - abs(a)) / (1 + abs(a))              # tan^2(iota/2)
    ct = math.sqrt(max(1 - st2, 0.0)); pt = (1 - ct) / (1 + ct)
    return math.sqrt(max(0.5 * (li2(pt * pt) - 2 * li2(p * pt) + li2(p * p)), 0.0))

def sigma_track(phi, lam, t, kappa):
    x = lam; y = Y(phi, kappa)
    s = np.hypot(np.diff(x), np.diff(y)) / np.diff(t)
    return float(np.std(np.log(s))), s

if __name__ == "__main__":
    fleet = load_fleet(sys.argv[1])
    print("(1) closed form of Y_kappa vs quadrature, max abs difference")
    worst = 0.0
    for kap in (0.0, 0.3, 1.0, 2.0, 10.0, 59.7):
        for ph in (0.2, 0.9, 1.3, 1.5):
            ref = quad(lambda t: math.sqrt(1 / math.cos(t) ** 2 + kap), 0, ph, epsabs=1e-13, epsrel=1e-13)[0]
            worst = max(worst, abs(ref - float(Y(ph, kap))))
    print(f"    {worst:.2e}")

    print("(2) simulated circular tracks on their own exact map: sigma_ls and speed/|sec i - q|")
    for inc, n in ((30.0, 15.0), (45.0, 15.0), (51.6, 15.5), (82.0, 14.5), (97.5, 15.2), (120.0, 14.0)):
        q = q_ratio(inc, n); kap = kappa_exact(inc, q)
        t, phi, lam = circular_track(inc, q, 40.3, 20000, L0=0.3)
        sig, s = sigma_track(phi, lam, t, kap)
        target = abs(1 / math.cos(math.radians(inc)) - q)
        print(f"    i={inc:6.1f} q={q:.5f} kappa={kap:8.4f}  sigma_ls={sig:.2e}  speed/target in [{s.min()/target:.6f}, {s.max()/target:.6f}]")

    print("(3) other orbits on a fixed map: closed form vs simulation (std of ln speed)")
    worst = 0.0
    for kap in (0.0, 1.0, 2.0, 5.0, 20.0):
        for inc, n in ((20.0, 15.0), (45.0, 15.0), (70.0, 15.0), (97.5, 15.2), (140.0, 15.0)):
            q = q_ratio(inc, n)
            t, phi, lam = circular_track(inc, q, 1.0, 400000)
            sig, _ = sigma_track(phi, lam, t, kap)
            cf = sigma_closed(inc, q, kap); worst = max(worst, abs(sig - cf))
    print(f"    max abs difference over 25 cases: {worst:.2e}")

    print("(4) SGP4 tracks (24 h, 10 s) of the fleet: sigma_ls on Mercator and on the map tuned to the satellite")
    print("    name       incl     q        kappa    Mercator  tuned    tuned, circular model")
    for name, inc, n, rec in fleet:
        q = q_ratio(inc, n, float(rec["ECCENTRICITY"])); kap = kappa_exact(inc, q)
        t, phi, lam = sgp4_subpoints(rec)
        s0, _ = sigma_track(phi, lam, t, 0.0); s1, _ = sigma_track(phi, lam, t, kap)
        print(f"    {name:9s} {inc:8.4f} {q:.5f} {kap:8.4f}  {s0:.4f}   {s1:.4f}   {sigma_closed(inc, q, kap):.1e}")

    print("(5) Snyder's satellite-tracking cylindrical map tuned to each satellite: std of ln|a w - q| over a uniform argument of latitude")
    u = (np.arange(200000) + 0.5) * (math.pi / 2 / 200000)
    for name, inc, n, rec in fleet:
        q = q_ratio(inc, n, float(rec["ECCENTRICITY"])); a = math.cos(math.radians(inc))
        w = 1 / (1 - (1 - a * a) * np.sin(u) ** 2)
        print(f"    {name:9s} {inc:8.4f}  {np.std(np.log(np.abs(a * w - q))):.4f}")
