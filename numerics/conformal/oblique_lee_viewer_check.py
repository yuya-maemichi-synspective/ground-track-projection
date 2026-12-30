"""Floating point: the forward map and the unfolding of viewers/oblique-lee.html against oblique_lee.ObliqueLee.
The JavaScript between "const L = " and "let P = makeProjection" of the viewer is run by Node.js on points written
by this program. Needs node on the PATH. Run from the top of the archive:

    uv run --locked python numerics/conformal/oblique_lee_viewer_check.py > numerics/conformal/oblique_lee_viewer_check.log

For four pairs (longitude of the meridian pair, turn of the plane): the representative of 5000 random points, and the
unfolded 24 h track at 10 s of the first satellite of fleet_2026-12-07.json. Bound 1e-10 on both.
"""
from numerics import ROOT
import json, os, subprocess, tempfile

import numpy as np
from numerics.conformal.oblique_lee import ObliqueLee, unit
from numerics.conformal.reeval import omm_sats
from numerics.tracks import sample_track

VIEWER = str(ROOT.parent / "viewers/oblique-lee.html")
JS = """
const fs = require("fs"); const ref = JSON.parse(fs.readFileSync(process.argv[2]));
const out = ref.cases.map(c => { const P = makeProjection(c.lon0, c.rot);
  return { w: ref.lat.map((la, i) => P.fwd(ref.lon[i], la)), z: P.unfold(ref.tlat.map((la, i) => [ref.tlon[i], la])), W: P.W, H: P.H }; });
process.stdout.write(JSON.stringify(out));
"""

if __name__ == "__main__":
    html = open(VIEWER).read()
    code = html[html.index("const L = "):html.index("let P = makeProjection")]
    rng = np.random.default_rng(7); lat = np.degrees(np.arcsin(rng.uniform(-1, 1, 5000))); lon = rng.uniform(-180, 180, 5000)
    tr = sample_track(omm_sats(str(ROOT / "conformal/fleet_2026-12-07.json"))[0], 24 * 3600, 10.0)
    cases = [(-35.0, -90.0), (-32.0, 0.0), (10.0, 30.0), (120.0, -60.0)]
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(tmp, "ref.json"), "w") as f:
            json.dump({"lat": lat.tolist(), "lon": lon.tolist(), "tlat": tr.lat_deg.tolist(), "tlon": tr.lon_deg.tolist(),
                       "cases": [{"lon0": a, "rot": b} for a, b in cases]}, f)
        with open(os.path.join(tmp, "run.js"), "w") as f:
            f.write(code + JS)
        res = json.loads(subprocess.run(["node", os.path.join(tmp, "run.js"), os.path.join(tmp, "ref.json")], capture_output=True, text=True, check=True).stdout)
    node = subprocess.run(["node", "--version"], capture_output=True, text=True).stdout.strip()
    print(f"Node.js {node}, NumPy {np.__version__}")
    ok = True
    for (lon0, rot), r in zip(cases, res):
        m = ObliqueLee(lon0, rot)
        w = np.array(r["w"]); z = np.array(r["z"])
        dw = np.abs(w[:, 0] + 1j * w[:, 1] - m.forward_vec(unit(lat, lon))).max()
        dz = np.abs(z[:, 0] + 1j * z[:, 1] - m.unfold_track(tr.lat_deg, tr.lon_deg)).max()
        good = dw < 1e-10 and dz < 1e-10; ok &= good
        print(f"{'PASS' if good else 'FAIL'}  meridian pair at {lon0:+.0f} deg, turn {rot:+.0f} deg: representative of 5000 points within {dw:.1e},"
              f" unfolded track of {len(z)} samples within {dz:.1e} (bound 1e-10); period block {r['W']:.4f} x {r['H']:.4f}")
    print("all checks pass" if ok else "a check fails")
    if not ok: raise SystemExit(1)
