#!/usr/bin/env python3
r"""Two cone points in the closed band and one in each cap at s = 23/25: the bounds of mode-bounds.md,
section 4, against a number V_REF.

Statement enclosed: for s = 23/25, all band phases, all longitude differences and all positions of the two cap points,
the larger of the first bound and the bound of the lemma on two modes with 24 modes exceeds V_REF + 2^-17.

The enclosure is that of check_two_cap_077.py and two_cap_077_cover.cpp of
ground-track-projection/formalization/attainment-gap, at the one anchor s = 9200/10000 with the slab width 0, on a
copy of the C++ source with one replacement, required to occur once, and with V_REF in the place of V_s(A_M) in the table
of the anchor.

What that program assumes, and how it holds at this s, with a = 1 / (2 sqrt(1 - s^2)) >= |dT/dU| and
b = s / (1 - s^2) >= |d2T/dU2| (mode-bounds.md, section 9):

- the error of the cell integrals of e^{-2n(t_i - T)}: the term 2 n delta^2 for the linear interpolant of T needs
  b < 8; the Simpson term (2 n delta)^4 / 2880 assumes |dT/dU| <= 1, and the replacement puts (2 n delta A_UP)^4 / 2880
  with A_UP >= a;
- the zonal term 16 delta^2 needs |f_2''| <= (1/2 + s) b + a^2 < 17;
- the loss 120 (sum of squared sides) delta^2 / 8 needs the second derivative of the finite sum with 40 modes in a
  band phase to be at most 120: 40 (5/4) a^2 + H_40 (b + 2 a / pi) + a^2 / 8 + L b / 4 + L a / pi with
  L = artanh s + ln cosh artanh s and H_40 the harmonic number.
The driver encloses a, b and the two sums in ball arithmetic and requires the four inequalities.

V_REF is the number 0.0270943; identity_reference_920.py encloses the variance of one p2 configuration at this s
below it.

    Negative control: identity_two_cap_920.py with one line changed, to `OLD, NEW = "I x=2*n*dd;", f"I x=2*n*d*{A_UP};"`.  uv run --locked python formalization/minimizer-identity-920/controls/two_cap_no_match.py   (from the top of the archive)
"""
import os, re, subprocess, sys, tempfile, time
from pathlib import Path
GAP = Path(os.environ.get("GROUND_TRACK_PROJECTION") or next(p for p in Path(__file__).resolve().parents if (p / "formalization").is_dir())) / "formalization" / "attainment-gap"
sys.path.insert(0, str(GAP))
import flint
from flint import arb
import check_two_cap_077 as base

ANCHOR = 9200
A_UP = "1.28"
V_REF = arb("0.0270943")
OLD, NEW = "I x=2*n*dd;", f"I x=2*n*d*{A_UP};"

def main():
    if not __debug__ or sys.byteorder != "little": raise RuntimeError("Use a little-endian Python with assertions enabled")
    flint.ctx.prec = 96; start = time.monotonic(); s = arb(ANCHOR) / 10000
    a = 1 / (2 * (1 - s * s).sqrt()); b = s / (1 - s * s); L = s.atanh() + s.atanh().cosh().log()
    H40 = sum(arb(1) / n for n in range(1, 41))
    f2 = (arb(1) / 2 + s) * b + a * a
    c = 40 * arb(5) / 4 * a * a + H40 * (b + 2 * a / arb.pi()) + a * a / 8 + L * b / 4 + L * a / arb.pi()
    print("a", a.str(8), "b", b.str(8), "bound of |f_2''|", f2.str(8), "second derivative in a phase", c.str(8), flush=True)
    assert a < arb(A_UP) and b < 8 and f2 < 17 and c < 120
    src = (GAP / "two_cap_077_cover.cpp").read_text(); assert src.count(OLD) == 1
    flags = ["-std=c++17", "-O3", "-fno-fast-math", "-ffp-contract=off"]
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp); cpp = tmp / "cover.cpp"; cpp.write_text(src.replace(OLD, NEW)); exe = tmp / "cover"
        subprocess.run(["c++", *flags, str(cpp), "-o", str(exe)], check=True)
        common = tmp / "common"; base.common_tables(common)
        sine = [(arb.pi() * (arb(i) / base.J - arb(1) / 2)).sin() for i in range(base.J + 1)]
        t = [(s * x).atanh() for x in sine]; w = [-v.cosh().log() for v in t]
        data = tmp / "anchor"
        with data.open("wb") as out:
            for row in (t, w, [x.exp() for x in t], [(-x).exp() for x in t], [V_REF]):
                base.intervals(row).tofile(out)
        r = subprocess.run([str(exe), str(common), str(data), str(ANCHOR), "0"], text=True, capture_output=True)
    print(r.stdout.strip(), r.stderr.strip()[:400], flush=True)
    counts = dict((k, int(v)) for k, v in re.findall(r"(\w+)=(\d+)", r.stdout))
    ok = r.returncode == 0 and counts.get("unresolved", 1) == 0 and counts.get("min_units", 0) >= (1 << 17)
    print(f"runtime_seconds={time.monotonic() - start:.1f}"); print("PASS" if ok else "FAIL"); return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
