"""Independent interval check at s=157/200, sin(latitude)/s=17/50."""
from flint import arb, ctx


def li2_on_unit_interval(z):
    # The exact argument lies in [0,1]. Li_2 is increasing there.
    def endpoint(x):
        if x >= 1:
            return arb.pi()**2 / 6
        if x <= 0:
            return arb(0)
        return x.polylog(2)

    return endpoint(z.lower()).union(endpoint(z.upper()))


def main():
    ctx.prec = 120
    n = 8192
    pi = arb.pi()
    s = arb(157) / 200
    t = (s * 17 / 50).atanh()
    mean, second, az = arb(0), arb(0), arb(0)
    for j in range(n):
        left = pi * (2*j - n) / (2*n)
        right = pi * (2*j + 2 - n) / (2*n)
        track = (s * left.union(right).sin()).atanh()
        d = abs(track - t)
        f = (track + 3*d) / 4 - track.cosh().log()
        mean += f
        second += f**2
        az += li2_on_unit_interval((-6*d).exp())
    variance = second/n - (mean/n)**2 + az/(8*n)
    q = s / (1 + (1-s**2).sqrt())
    gap = variance - (q**4).polylog(2)/2
    print("Arb precision", ctx.prec, "phase panels", n)
    print("F_s(t) - V_s(A_M) lower bound:", gap.lower())
    print("F_s(t) - V_s(A_M) upper bound:", gap.upper())
    assert gap.is_finite() and gap < 0
    print("PASS: fixed competitor is strictly below Mercator.")


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    main()
