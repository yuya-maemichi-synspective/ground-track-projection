"""Adapt the original three-band scan to the exact decimal exception of statement 4.

Keep labels at interpolation corners and exploit the common diagonal of the
angular triangles. The original driver and its controls stay unchanged.
"""
import identity_three_band_920 as base
from flint import arb, ctx

def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 96
    pi = arb.pi()
    assert (arb(660)/2048-1/arb(2))*pi > arb("-0.5584")
    assert (arb(897)/2048-1/arb(2))*pi < arb("-0.1948")
    assert 79*pi/128 > arb("1.9144") and 91*pi/128 < arb("2.2580")
    assert 165*pi/128 > arb("4.0252") and 177*pi/128 < arb("4.3688")
    # Upper curvature of the projection itself (see the validation note).
    v,b,W = arb("1.28"),arb(6),arb("4.2")
    assert arb(1)/((-(arb(1)/2)).exp()/(pi*arb(12).sqrt())).sqrt() < arb("4.3")
    C = v*v/8+W*b/4+W*v/pi
    for n in range(1,41):
        C += v*v+3*b/(4*n)+3*v*arb("4.3")*arb(n).sqrt().sqrt()/(2*pi*n)
    print("projected phase curvature at most", C)
    assert C < base.PHASE
    edits = [
        ("std::sort(index.begin(),index.end());", "", 1),
        ("2*c.losses[3]", "c.losses[3]", 1),
    ]
    for a,b in ("ij","ik","jk"):
        edits.append((f"pair({a},{b})",f"pair(std::min({a},{b}),std::max({a},{b}))",1))
    base.OUTSIDE = base.derived.substitute(base.OUTSIDE,edits)
    import contextlib, io
    base.base.M = 128
    original = base.changes
    def refined(h):
        return original(h) + [
            ("J=2048,M=64,N=40", "J=2048,M=128,N=40", 1),
            ("grids{16,32,64,128}", "grids{16,32,64,256}", 1)]
    base.changes = refined
    # The original banner assumes 128 nodes. Print the exact grid here.
    print("phase nodes 660..897 of 2048, angle nodes (79,91) x (165,177) of 256 or transpose")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        status = base.main([660,897,79,91,165,177])
    for line in buf.getvalue().splitlines():
        if not line.startswith("hole:"):
            print(line)
    return status

if __name__ == "__main__":
    raise SystemExit(run())
