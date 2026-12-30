"""Draw sigma_ls_vs_inclination.png: the curves from checks/sweep_fine_check.log, part 8a, the markers from reeval_sweep.md (first value
of each cell is sigma_ls), the bands from the elements of the fleet, fleet_2026-12-07.json (effective inclinations min(i, 180 - i))."""
from numerics import ROOT
import json, re
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

def table(lines, sep, value):
    names, rows = None, []
    for line in lines:
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if c[0] == sep: names = c[1:]
        elif names and len(c) == len(names) + 1 and re.fullmatch(r"[\d.]+", c[0]) and float(c[0]) <= 90:
            rows.append((float(c[0]), [value(v) for v in c[1:]]))
    return names, rows
names, marks = table(open(str(ROOT / "conformal/reeval_sweep.md"), encoding="utf-8"), "i [°]", lambda v: float(v.split("/")[0]))
fine = open(str(ROOT / "conformal/checks/sweep_fine_check.log"), encoding="utf-8").read().split("\n8a. ")[1].split("\n8b. ")[0]
names_fine, curve = table(fine.split("\n"), "i [deg]", float); assert names_fine == names
inc = [s["INCLINATION"] for s in json.load(open(str(ROOT / "conformal/fleet_2026-12-07.json")))]
groups = [([i for i in inc if i < 90], 44.1, "center", "nine orbits\nof the fleet"), ([180 - i for i in inc if i > 90], 81.6, "right", "three SSO\nof the fleet")]
style = {"Peirce": ("#1f4fd5", "-", 2.4), "Lee edge-up": ("#d5461f", "-", 2.4), "Lee vertex-up": ("#d5461f", "--", 1.4),
         "Kavrayskiy VII": ("#2a9d4a", "-", 2.0), "Mercator": ("#555555", "-", 1.6), "August": ("#8e44ad", ":", 1.6), "Lagrange": ("#0e9aa7", ":", 1.6)}
fig, ax = plt.subplots(figsize=(8.5, 5))
for j, n in enumerate(names):
    col, ls, lw = style[n]; ax.plot([r[0] for r in curve], [r[1][j] for r in curve], color=col, ls=ls, lw=lw)
    ax.plot([r[0] for r in marks], [r[1][j] for r in marks], color=col, ls="none", marker="o", ms=4, clip_on=False, zorder=3)
    ax.plot([], [], color=col, ls=ls, lw=lw, marker="o", ms=4, label=n)
for g, x, ha, text in groups:
    ax.axvspan(min(g), max(g), color="0.88", lw=0, zorder=0); ax.text(x, 0.975, text, ha=ha, va="top", fontsize=8, color="0.35")
ax.set_xlim(0, 90); ax.set_ylim(0, 1.0); ax.set_xticks(range(0, 91, 15))
ax.set_xlabel(r"effective inclination $\iota$ [deg]"); ax.set_ylabel(r"log-speed dispersion $\sigma_{\mathrm{ls}}$")
ax.set_title("Apparent-speed dispersion of a ground track by inclination (24 h, mean over six RAAN values)", fontsize=10)
ax.grid(alpha=0.25); ax.legend(fontsize=8, ncol=2, loc="upper left", frameon=False)
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.savefig(str(ROOT / "conformal/sigma_ls_vs_inclination.png"), dpi=140, bbox_inches="tight")
