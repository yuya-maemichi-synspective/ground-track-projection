#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.3"]
# ///
"""Two cone points in the closed band and one in each cap on 77/100 <= s <= 311/400 (mercator-limit.md, section 4).

The enclosure is that of check_two_cap_077.py with two_cap_077_cover.cpp; both are imported or read and left as they
are.  The copy of the C++ source that is compiled differs in these points:

- a third lower bound at a vertex, which couples the cap coefficients of the first three modes
  (two_cap_three_modes_fragment.cpp), taken on the cells of the longitude difference where the bound of the lemma on
  two modes is below 0.002;
- 40 modes in the projection bound where check_two_cap_077.py has 24, and 2048 cells of the longitude difference
  after 32, 128 and 512;
- the margin 2^-15 where check_two_cap_077.py has 2^-17;
- the bounds 49 and 740 of the second derivatives of the finite sum in a band phase and in s, which hold for
  77/100 <= s <= 779/1000, where check_two_cap_077.py has 120 and 1100.

The anchors of s are 0.7700 to 0.7775 in steps of 1/2000.  Two covers run at a time.  check_two_cap_gram.py runs
main() of this file with other anchors, another margin and one round of the coupling of the two caps.

    uv run check_two_cap_three_modes.py > check_two_cap_three_modes.log
"""

import re
import subprocess
import sys
import tempfile
import time
import traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import flint
import numpy as np
from flint import arb

import check_two_cap_077 as base
import derived

HERE = Path(__file__).resolve().parent
ANCHORS = list(range(7700, 7776, 5))  # in units of 1/10000
SHIFT = 15  # the margin is 2^-SHIFT
ROUNDS = 0  # rounds of the coupling of the two caps; 0 is the bound with q_n alone
PHASE, INCLINATION = 49, 740
MODES, ANGLES = 40, 2048

STORE = """
            for(int n=0;n<3;n++){
                const auto &tab=cap?modes[n].south:modes[n].north;
                I li=tab[i],rj=tab[j];
                require(modes[n].gamma.l>0);
                three[cap].q[n]=modes[n].gamma.l;
                three[cap].l[n]=(li.l+li.h)/2;three[cap].r[n]=(rj.l+rj.h)/2;
                three[cap].rad[n]=(li.h-li.l)+(rj.h-rj.l);
                three[cap].rho[n]=modes[n].off.l/(8.*(n+1)*(n+1))/modes[n].gamma.h*(1-1e-12);
            }
"""
USE = """            if(gap<best && gap<LEVEL3)
                gap=std::max(gap,down(plain+two_caps(three[0],three[1],k,cells,{rounds})));
"""


HOLE = [
    # a vertex has a second value, for the cells of lam_bc outside the hole; a rectangle inside the hole uses it
    ("double value(int i,int j){", "double value(int i,int j,bool hole=false){", 1),
    ("int key=i*(J+1)+j;", "int key=(i*(J+1)+j)*2+hole;", 1),
    ("bound=std::max(bound,v.angular(count,bound));", "bound=std::max(bound,v.angular(count,bound,hole));", 1),
    (
        "double angular(int cells,double band_lower) const{",
        "double angular(int cells,double band_lower,bool hole) const{",
        1,
    ),
    (
        "            double plain=down(std::min(at[k],at[k+stride])-loss);",
        (
            "            if(hole && k>=HOLE_T0 && k+stride<=HOLE_T1) continue;   // a cell of lam_bc inside the hole\n"
            "            double plain=down(std::min(at[k],at[k+stride])-loss);"
        ),
        1,
    ),
    (
        "            double corner=std::min({value(bl,cl),value(bh,cl),value(bl,ch),value(bh,ch)});",
        (
            "            bool hole=bl>=J/2 && bh<=J/2+HOLE_W && cl>=J/2-HOLE_W && ch<=J/2+HOLE_W;\n"
            "            double corner=std::min({value(bl,cl,hole),value(bh,cl,hole),value(bl,ch,hole),value(bh,ch,hole)});"
        ),
        1,
    ),
]


def changes(shift, rounds, hole=None):
    """The replacements in two_cap_077_cover.cpp, each with the number of its occurrences.

    hole = (w, k0, k1): band phases within w cells of the equator, lam_bc between k0 pi/32 and k1 pi/32."""
    fragment = (HERE / "two_cap_three_modes_fragment.cpp").read_text()
    extra = []
    if hole is not None:
        w, k0, k1 = hole
        define = f"\n#define HOLE_W {w}\n#define HOLE_T0 ({k0}*M/32)\n#define HOLE_T1 ({k1}*M/32)\n"
        extra = [("constexpr i64 BS=1LL<<30, CS=1LL<<20;", "constexpr i64 BS=1LL<<30, CS=1LL<<20;" + define, 1), *HOLE]
    return [
        *extra,
        (
            "constexpr int J=4096,M=512,N=24,R=4096,P=256;",
            f"constexpr int J=4096,M={ANGLES},N={MODES},R=4096,P=256;",
            1,
        ),
        ("TARGET=1.0/131072;", f"TARGET=1.0/{1 << shift};", 1),
        ("slab_loss((1100*square(", f"slab_loss(({INCLINATION}*square(", 1),
        ("double allowance=(120*square(", f"double allowance=({PHASE}*square(", 1),
        ("struct Vertex{\n", fragment + "struct Vertex{\n    array<Three,2> three;\n", 1),
        (
            "                          I(1)/modes[0].gamma,I(1)/modes[1].gamma};\n",
            "                          I(1)/modes[0].gamma,I(1)/modes[1].gamma};" + STORE,
            1,
        ),
        (
            "            best=std::min(best,std::max(band_lower,gap));",
            USE.format(rounds=rounds) + "            best=std::min(best,std::max(band_lower,gap));",
            1,
        ),
        ("for(int count:{32,128,512}){", f"for(int count:{{32,128,512,{ANGLES}}}){{", 1),
        ("if(bound>(count==32?.002:.00065)) break;", "if(bound>(count==32?.002:count==128?.0012:.0008)) break;", 1),
    ]


def run(anchors, shift, rounds, hole=None):
    if not __debug__ or sys.byteorder != "little":
        raise RuntimeError("Use a little-endian Python with assertions enabled")
    flint.ctx.prec = 96
    start = time.monotonic()
    derived.banner(np, flint)
    print(
        f"kappa=2 modes={MODES} coupled_modes=3 cap_coupling_rounds={rounds} phase_cells={base.J} "
        f"angle_cells={ANGLES} margin=2^-{shift} second_derivatives={PHASE},{INCLINATION}",
        flush=True,
    )
    if hole is not None:
        print(
            f"hole: band phases within {hole[0]} cells of the equator, lam_bc in [{hole[1]} pi/32, {hole[2]} pi/32]",
            flush=True,
        )
    units = 1 << (34 - shift)  # the margin in the units 2^-34 of the log
    totals = {"leaves": 0, "vertices": 0, "angular_cells": 0}
    minimum = None
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        binary = derived.build(HERE / "two_cap_077_cover.cpp", changes(shift, rounds, hole), work)
        base.M = ANGLES  # the cosine table of check_two_cap_077.py has 2 M entries
        common = work / "common"
        base.common_tables(common)
        sine = [(arb.pi() * (arb(i) / base.J - arb(1) / 2)).sin() for i in range(base.J + 1)]

        def cover(i):
            k = anchors[i]
            neighbours = [anchors[m] for m in (i - 1, i + 1) if 0 <= m < len(anchors)]
            width = max(abs(k - m) for m in neighbours)
            data = work / f"anchor{k}"
            base.anchor_table(data, k, sine)
            result = subprocess.run(
                [str(binary), str(common), str(data), str(k), str(width)],
                check=True, text=True, stdout=subprocess.PIPE,
            )  # fmt: skip
            return result.stdout

        with ThreadPoolExecutor(2) as pool:
            for line in pool.map(cover, range(len(anchors))):
                print(line, end="", flush=True)
                counts = {name: int(value) for name, value in re.findall(r"(\w+)=(\d+)", line)}
                assert counts["unresolved"] == 0 and counts["min_units"] >= units
                for name in totals:
                    totals[name] += counts[name]
                minimum = counts["min_units"] if minimum is None else min(minimum, counts["min_units"])
    print(
        f"anchor_leaves={totals['leaves']} vertices={totals['vertices']} "
        f"angular_cells={totals['angular_cells']} minimum={minimum}/2^34",
        flush=True,
    )
    print(
        f"closed_slabs={len(anchors) - 1} uniform_gap=1/{1 << shift} unresolved=0 "
        f"runtime_seconds={time.monotonic() - start:.3f}",
        flush=True,
    )


def main(anchors, shift, rounds, hole=None):
    try:
        run(anchors, shift, rounds, hole)
    except Exception:  # noqa: BLE001  any failure is reported as FAIL, as in the imported program
        traceback.print_exc()
        print("FAIL", flush=True)
        return 1
    print("PASS", flush=True)
    return 0


if __name__ == "__main__":
    assert ANCHORS[0] == 7700 and ANCHORS[-1] == 7775
    sys.exit(main(ANCHORS, SHIFT, ROUNDS))
