"""Round 1: one scattered global search per objective; report the best few optima of each under all objectives."""
from numerics import ROOT
import numpy as np, sys, json, zlib
from numerics.conformal.opt4 import Problem, REF, describe, search
pb = Problem(str(ROOT / "conformal/fleet_2026-12-07.json"))
def line(tag, A): r = pb.all(A); return f"{tag:26s} " + " ".join(f"{k}={v:.3f}" for k, v in r.items()) + "  " + describe(A)
print("== references"); [print(line(n, A), flush=True) for n, A in REF.items()]
res = {}
for obj in ["area", "occ_mean", "occ_max", "trk_mean", "trk_max"]:
    out = search(pb.objective(obj), n_starts=60, seed=zlib.crc32(obj.encode()) % 1000, extra_starts=list(REF.values()))
    res[obj] = out
    print(f"== minimize {obj}: best 4 of {len(out)} starts (objective values: " + " ".join(f"{f:.3f}" for f, _ in out[:8]) + " ...)")
    for j, (f, A) in enumerate(out[:4]): print(line(f"  #{j+1}", A), flush=True)
open(str(ROOT / "conformal/opt4_round1.json"), "w").write(json.dumps({k: [{"value": float(f), "points": A.tolist()} for f, A in out] for k, out in res.items()}, indent=1) + "\n")
