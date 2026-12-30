"""Can a pseudocylindrical projection be tuned for uniform apparent speed?

Map: x = (3/2) lam g(phi), y = f(phi). Families of g around Kavrayskiy VII, each with f(phi) = phi and with
f(phi) = asin(sin phi / sin i_eff), which makes the north-south motion of a reference orbit linear in time:
  A(a)  g = (1 - a) g_K + a g_U,  g_K = sqrt(1/3 - (phi/pi)^2),
        g_U proportional to cos^2 phi / (|cos i_eff| + k cos^2 phi)   (equalizes the reference orbit's east-west rate)
  B(p)  g = sqrt(1/3) cos^p phi                                        (p = 0 equirectangular, p = 1 sinusoidal)
Metrics per orbit over 24 h at 10 s steps: sigma_ls = std(ln s) and CV = std(s)/mean(s), all steps.
Apparent speed over a step is the length of (dx, dy) over the time step: dx by the map's Jacobian at the mean latitude and
longitude of the step, applied to the differences of latitude and longitude, so steps across the antimeridian count; dy as
the difference of f over the step.
"""
import numpy as np
from numerics.tracks import satellite_from_elements, sample_track

I_REF, N_REF, DT = 97.4, 15.0, 10.0
I_EFF = np.deg2rad(min(I_REF, 180 - I_REF))
ORBITS = [("SSO 97.4", 560, 97.4, 100), ("LEO 51.6", 420, 51.6, 30), ("LEO 30.0", 500, 30.0, 200)]
TRACKS = [sample_track(satellite_from_elements(n, alt, inc, raan), 24 * 3600, DT) for n, alt, inc, raan in ORBITS]

g_K = lambda phi: np.sqrt(1 / 3 - (phi / np.pi) ** 2)
def g_U(phi):
    k = 1.0027379 / N_REF; c2 = np.cos(phi) ** 2
    return np.sqrt(1 / 3) * (c2 / (abs(np.cos(I_EFF)) + k * c2)) * (abs(np.cos(I_EFF)) + k)
f_id = lambda phi: phi
f_lin = lambda phi: np.arcsin(np.clip(np.sin(phi) / np.sin(I_EFF), -1, 1))

def speeds(g, f, tr, h=1e-5):
    phi = np.deg2rad(tr.lat_deg); lam = np.deg2rad(((tr.lon_deg + 180) % 360) - 180)
    dphi = np.diff(phi); dlam = ((np.diff(lam) + np.pi) % (2 * np.pi)) - np.pi
    pm = phi[:-1] + dphi / 2; lm = ((lam[:-1] + dlam / 2 + np.pi) % (2 * np.pi)) - np.pi
    gp = (g(pm + h) - g(pm - h)) / (2 * h)
    dx = 1.5 * (g(pm) * dlam + lm * gp * dphi); dy = f(phi[1:]) - f(phi[:-1])
    return np.hypot(dx, dy) / DT

def evaluate(g, f):
    out = []
    for tr in TRACKS:
        s = speeds(g, f, tr); s = s[np.isfinite(s) & (s > 0)]; out.append((np.std(np.log(s)), s.std() / s.mean()))
    return np.array(out)

def row(name, r):
    return (f"| {name} | " + " | ".join(f"{a:.3f} / {b:.3f}" for a, b in r) + f" | {r[:, 0].mean():.3f} / {r[:, 1].mean():.3f} |")

print("sigma_ls / CV\n")
print("| map | " + " | ".join(n for n, *_ in ORBITS) + " | mean |"); print("|---|---|---|---|---|")
print(row("Kavrayskiy VII", evaluate(g_K, f_id)))
print(row("Kavrayskiy VII, y linear in time", evaluate(g_K, f_lin)))
print(row("g_U, y linear in time", evaluate(g_U, f_lin)))
cand = []
for fname, f in (("y = phi", f_id), ("y linear in time", f_lin)):
    for a in np.linspace(0, 1, 21): cand.append((f"A(a={a:.2f}), {fname}", evaluate(lambda p, a=a: (1 - a) * g_K(p) + a * g_U(p), f)))
    for p in np.linspace(0, 2.5, 26): cand.append((f"B(p={p:.1f}), {fname}", evaluate(lambda q, p=p: np.sqrt(1 / 3) * np.cos(q) ** p, f)))
for label, key in (("lowest mean sigma_ls", lambda r: r[:, 0].mean()), ("lowest SSO sigma_ls", lambda r: r[0, 0]), ("lowest max sigma_ls", lambda r: r[:, 0].max())):
    n, r = min(cand, key=lambda t: key(t[1])); print(row(f"{label}: {n}", r))
print(f"\n{len(cand)} family members evaluated")
