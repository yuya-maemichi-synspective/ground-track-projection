#!/usr/bin/env python3
r"""Four cone points in the closed band at s = 23/25: the truncation to four modes against a number V_REF.

Statement enclosed: for s = 23/25, all four band phases and all longitudes,

    Var f_4 + sum_{n<=4} ||B_n||^2 / (8 n^2)  >  V_REF + MARGIN.

The enclosure is that of crosscheck_four_band_077.py and crosscheck_four_band_077.cpp of
ground-track-projection/formalization/attainment-gap (mercator-limit.md, section 6, second proof), at the one
anchor s = 920/1000 with no slab in s.  That program accepts a box when its vertices exceed
1/256 + CPHASE (sum of squared sides) / 8 above the table entry V_s(A_M); here the entry is V_REF + MARGIN - 1/256, the slab width is 0 and the constant in s, which that program requires to be positive, is 1 and multiplies 0.

CPHASE bounds the second derivative of the finite sum in a band phase at this s, by the steps of the lemma of
section 5 with a = 1 / (2 sqrt(1 - s^2)) and the bound s / (1 - s^2) of section 7 for the second derivative of T:
modes 4 (5/4) a^2 + (25/12) (b + 2 a / pi), zonal a^2 / 8 + L b / 4 + L a / pi with L = 2 artanh s + ln cosh artanh s.
The driver encloses this sum in ball arithmetic and requires it to be below CPHASE.

V_REF is the number 0.0270943; identity_reference_920.py encloses the variance of one p2 configuration at this s
below it.

    Negative control: identity_four_band_920.py with 4 lines changed, the first to `V_REF = arb("0.0345")`.  uv run --locked python formalization/minimizer-identity-920/controls/four_band_ref_0345.py   (from the top of the archive)
"""
import os, struct, subprocess, sys, tempfile, time
from pathlib import Path
GAP = Path(os.environ.get("GROUND_TRACK_PROJECTION") or next(p for p in Path(__file__).resolve().parents if (p / "formalization").is_dir())) / "formalization" / "attainment-gap"
sys.path.insert(0, str(GAP))
import flint
from flint import arb
import crosscheck_four_band_077 as base

ANCHOR = 920
CPHASE = "30.4"
V_REF = arb("0.0345")
MARGIN = arb(2) ** -12

def phase_constant(s):
    a = 1 / (2 * (1 - s * s).sqrt()); b = s / (1 - s * s); L = 2 * s.atanh() + s.atanh().cosh().log()
    return 4 * arb(5) / 4 * a * a + arb(25) / 12 * (b + 2 * a / arb.pi()) + a * a / 8 + L * b / 4 + L * a / arb.pi()

def main():
    start = time.monotonic(); s = arb(ANCHOR) / 1000
    c = phase_constant(s); print("phase constant", c.str(8), "used", CPHASE, flush=True)
    assert c < arb(CPHASE)
    flat = base.tables(s)
    print("V_s(A_M) at this s", flat[2].str(10), "; entry used: V_REF + MARGIN - 1/256 with V_REF =", V_REF.str(10), "MARGIN = 2^-12", flush=True)
    flat[2] = V_REF + MARGIN - arb(1) / 256
    doubles, worst = base.to_doubles(flat); assert worst < 2.0 ** -45, worst
    with tempfile.TemporaryDirectory() as d:
        exe = Path(d) / "cover"; table = Path(d) / "t.bin"
        src = base.SOURCE.read_text(); old = "unresolved++;"; assert src.count(old) == 1
        cpp = Path(d) / "cover.cpp"; cpp.write_text(src.replace(old, 'unresolved++; std::printf("stopped at the first unresolved box\\n"); return 1;'))
        subprocess.run(base.COMPILE + [str(cpp), "-o", str(exe)], check=True)
        table.write_bytes(struct.pack(f"<{len(doubles)}d", *doubles))
        r = subprocess.run([str(exe), str(table), str(ANCHOR), "0", CPHASE, "1"], capture_output=True, text=True, check=False)
    print(r.stdout.strip(), r.stderr.strip()[:300], f"returncode={r.returncode}", f"table_error<{worst:.1e}", flush=True)
    ok = r.returncode == 0 and "unresolved=0 " in r.stdout
    print(f"runtime_seconds={time.monotonic() - start:.1f}"); print("PASS" if ok else "FAIL"); return 0 if ok else 1

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    sys.exit(main())
