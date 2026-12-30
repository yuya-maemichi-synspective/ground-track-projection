#!/usr/bin/env python3
r"""Three cone points in the closed band and one in the northern cap at s = 23/25, outside a neighbourhood of the band
points of the pole-triangle minimum: the projection bound of mode-bounds.md, section 5, with 40 modes, against
a number V_REF.

Statement enclosed.  Let the three band phases be ordered, U_1 <= U_2 <= U_3, with lam_1 = 0, lam_2 = theta and
lam_3 = psi after a rotation.  The projection bound with 40 modes, which does not depend on the cap point, exceeds
V_REF + 2^-SHIFT unless both
  - all three phases lie in [pi (PL/2048 - 1/2), pi (PH/2048 - 1/2)], and
  - (theta, psi) or (psi, theta) lies in the open rectangle (XA, XB) x (YA, YB) in units of 2 pi / 128.

The enclosure is that of check_three_band_077.py and three_band_077_cover.cpp of
ground-track-projection/formalization/attainment-gap, at the one anchor s = 9200/10000 with the slab width 0, on a
copy of the C++ source with the replacements CHANGES, each required to occur a stated number of times, and with V_REF
in the place of V_s(A_M) in the table of the anchor.  The replacements: 40 modes for 20; the margin; the loss in a band
phase; the Simpson term of the tables; and the hole.  For a box of phases inside the cube of the first condition a
vertex is bounded on the mesh of 128 nodes over the nodes that are not strictly inside the rectangle or its mirror
image, which bounds every cell of the mesh outside them by the lemma on the two angles; elsewhere as in three_band_077_cover.cpp.

What that program assumes, and how it holds at this s, with a = 1 / (2 sqrt(1 - s^2)) >= |dT/dU| and
b = s / (1 - s^2) >= |d2T/dU2| (mode-bounds.md, section 9): the term 2 n delta^2 of the cell integrals needs
b < 8; their Simpson term assumes |dT/dU| <= 1 and is replaced by (2 n delta A_UP)^4 / 2880 with A_UP >= a; the zonal
term 16 delta^2 is read here as (F2 / 8) * 4 * (L / 2) delta^2 <= 16 delta^2 with F2 = (1 + s) b + a^2 >= |f_3''| and
L = 2 artanh s + ln cosh artanh s the length of the range of f_3; the loss in a band phase needs the second derivative
of the finite sum with 40 modes to be at most PHASE: 40 (5/4) a^2 + H_40 (b + 2 a / pi) + a^2 / 8 + L b / 4 + L a / pi.
The driver encloses these in ball arithmetic and requires the inequalities.

    uv run --locked python formalization/minimizer-identity-920/identity_three_band_920.py [PL PH XA XB YA YB]   (from the top of the archive)
"""
import os, re, subprocess, sys, tempfile, time
from pathlib import Path
GAP = Path(os.environ.get("GROUND_TRACK_PROJECTION") or next(p for p in Path(__file__).resolve().parents if (p / "formalization").is_dir())) / "formalization" / "attainment-gap"
sys.path.insert(0, str(GAP))
import flint
import numpy as np
from flint import arb
import check_three_band_077 as base
import derived

ANCHOR, SHIFT, PHASE, A_UP, MODES = 9200, 14, 119, "1.28", 40
V_REF = arb("0.0270943")
HOLE = dict(PL=660, PH=897, XA=39, XB=46, YA=82, YB=89)

OUTSIDE = r'''    std::unordered_map<i64,i64> cache_out;
    i64 vertex_out(Triple index){
        i64 full=vertex(index);
        std::sort(index.begin(),index.end());
        auto [i,j,k]=index;
        i64 key=(i64(i)*(J+1)+j)*(J+1)+k;
        auto old=cache_out.find(key);
        if(old!=cache_out.end()) return old->second;
        const Pair &a=pair(i,j),&b=pair(i,k),&c=pair(j,k);
        i64 base=common_constant+single[i]+single[j]+single[k]+a.constant+b.constant+c.constant;
        i64 best=std::numeric_limits<i64>::max();
        for(int x=0;x<2*M;++x) for(int y=0;y<2*M;++y){
            bool in1=x>XA&&x<XB&&y>YA&&y<YB, in2=y>XA&&y<XB&&x>YA&&x<YB;
            if(in1||in2) continue;
            best=std::min(best,a.values[x]+b.values[y]+c.values[(x-y+2*M)%(2*M)]);
        }
        i64 out=std::max(full,base+best-(a.losses[3]+b.losses[3]+2*c.losses[3]));
        cache_out.emplace(key,out);
        return out;
    }
    void cover(Triple low,Triple high){'''

def changes(h):
    consts = "constexpr int " + ",".join(f"{k}={v}" for k, v in h.items()) + ";"
    return [
        ("constexpr int J=2048,M=64,N=20;", f"constexpr int J=2048,M=64,N={MODES};\n{consts}", 1),
        ("square(square(2*n*phase_step))", f"square(square(2*n*phase_step*{A_UP}))", 1),
        ("BS/1024", f"(BS>>{SHIFT})", 2),
        ("slab_loss(1200*square(", "slab_loss(1*square(", 1),
        ("I penalty=slab_loss+80*square(", f"I penalty=slab_loss+{PHASE}*square(", 1),
        ("    void cover(Triple low,Triple high){", OUTSIDE, 1),
        ("            for(int mask=0;mask<8;++mask){",
         "            bool inside=true;\n            for(int d=0;d<3;++d) inside=inside&&low[d]>=PL&&high[d]<=PH;\n            for(int mask=0;mask<8;++mask){", 1),
        ("minimum=std::min(minimum,vertex(point)-loss);", "minimum=std::min(minimum,(inside?vertex_out(point):vertex(point))-loss);", 1),
    ]

def main(argv):
    if not __debug__ or sys.byteorder != "little": raise RuntimeError("Use a little-endian Python with assertions enabled")
    h = dict(HOLE)
    if argv: h = dict(zip(HOLE, map(int, argv)))
    flint.ctx.prec = 96; start = time.monotonic(); s = arb(ANCHOR) / 10000
    a = 1 / (2 * (1 - s * s).sqrt()); b = s / (1 - s * s); L = 2 * s.atanh() + s.atanh().cosh().log()
    H = sum(arb(1) / n for n in range(1, MODES + 1)); F2 = (1 + s) * b + a * a
    c = MODES * arb(5) / 4 * a * a + H * (b + 2 * a / arb.pi()) + a * a / 8 + L * b / 4 + L * a / arb.pi()
    z = F2 / 8 * 4 * L / 2
    print("a", a.str(8), "b", b.str(8), "zonal factor", z.str(6), "second derivative in a phase", c.str(8), flush=True)
    assert a < arb(A_UP) and b < 8 and z < 16 and c < PHASE
    step = float(arb.pi()) / base.J
    print("hole:", h, "phases %.4f to %.4f rad, angles within (%.4f, %.4f) x (%.4f, %.4f) rad" % (
        step * h["PL"] - np.pi / 2, step * h["PH"] - np.pi / 2, *(2 * np.pi / 128 * h[k] for k in ("XA", "XB", "YA", "YB"))), flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        binary = derived.build(GAP / "three_band_077_cover.cpp", changes(h), work)
        common = work / "common"; base.common_tables(common)
        sine = [(arb.pi() * (arb(i) / base.J - arb(1) / 2)).sin() for i in range(base.J + 1)]
        t = [(s * x).atanh() for x in sine]; w = [-v.cosh().log() for v in t]
        data = work / "anchor"
        with data.open("wb") as out:
            for row in (t, w, [x.exp() for x in t], [(-x).exp() for x in t], [V_REF]):
                base.intervals(row).tofile(out)
        r = subprocess.run([str(binary), str(common), str(data), str(ANCHOR), "0"], text=True, capture_output=True)
    print(r.stdout.strip(), r.stderr.strip()[:300], flush=True)
    counts = {k: int(v) for k, v in re.findall(r"(\w+)=(\d+)", r.stdout)}
    ok = r.returncode == 0 and counts.get("unresolved", 1) == 0 and counts.get("min_units", 0) > (1 << (30 - SHIFT))
    print(f"runtime_seconds={time.monotonic() - start:.1f}"); print("PASS" if ok else "FAIL"); return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
