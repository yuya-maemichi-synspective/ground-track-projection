"""The cap coefficient c_n(t) = E[exp(-n|T - t|) exp(-n(beta - T))], T = artanh(s sin U), U uniform on
[-pi/2, pi/2], beta = artanh s, at s = 23/25: its first two derivatives and the bounds behind the tail of the modes
n > 10 in formalization/minimizer-identity-920/identity_local_920.py.

c_n comes from a quadrature of the integrand as written, split at T = t; the derivatives come from central
differences of that quadrature.  They are compared with
    c_n' = n (B_n - A_n),   c_n'' = n^2 c_n - 2 n rho^n p,   rho = exp(-(beta - t)),
A_n and B_n the parts of c_n with T < t and T > t and p the density of T at t, and with the bounds
    0 <= c_n <= rho^n,   |c_n'| <= n c_n,   |c_n''| <= (n^2 + 2 n p) rho^n.
Then the six kinds of entries of the Hessian of the mode n, for three band points and |zeta| <= 1, p <= 1/2,
against (3/4) rho^n, and the radius (9/4) rho^11 / (1 - rho) on the box of minimizers-at-23-25.md section 2.

mpmath at 40 digits; no ball arithmetic.  Needs mpmath.
"""
import sys

from mpmath import mp, mpf

mp.dps = 40
S = mpf(23) / 25
BETA = mp.atanh(S)
T0 = -mp.atanh(S * mpf(3677) / 10000)
H = mpf(10) ** -9


def parts(n, t):
    """(A_n, B_n): the parts of c_n with T < t and with T > t"""
    a = mp.asin(mp.tanh(t) / S)

    def f(u):
        big_t = mp.atanh(S * mp.sin(u))
        return mp.exp(-n * abs(big_t - t) - n * (BETA - big_t))

    return mp.quad(f, [-mp.pi / 2, a]) / mp.pi, mp.quad(f, [a, mp.pi / 2]) / mp.pi


def c(n, t):
    return sum(parts(n, t))


def density(t):
    x = mp.tanh(t)
    return (1 - x * x) / (S * mp.cos(mp.asin(x / S))) / mp.pi


def main():
    ok = True
    worst1 = worst2 = mpf(0)
    slack = {"c": mpf(0), "c1": mpf(0), "c2": mpf(0), "entry": mpf(0)}
    points = [T0 - mpf("0.002"), T0, T0 + mpf("0.002"), mpf(-1), mpf(0), mpf("0.5")]
    for t in points:
        p = density(t)
        rho = mp.exp(-(BETA - t))
        for n in (1, 2, 3, 5, 10, 11, 12, 20):
            a_n, b_n = parts(n, t)
            cn = a_n + b_n
            d1 = (c(n, t + H) - c(n, t - H)) / (2 * H)
            d2 = (c(n, t + H) - 2 * cn + c(n, t - H)) / H**2
            f1 = n * (b_n - a_n)
            f2 = n * n * cn - 2 * n * rho**n * p
            worst1 = max(worst1, abs(d1 - f1) / rho**n)
            worst2 = max(worst2, abs(d2 - f2) / rho**n)
            ok &= 0 <= cn <= rho**n and abs(f1) <= n * cn and abs(f2) <= (n * n + 2 * n * p) * rho**n
            slack["c"] = max(slack["c"], cn / rho**n)
            slack["c1"] = max(slack["c1"], abs(f1) / (n * rho**n))
            slack["c2"] = max(slack["c2"], abs(f2) / ((n * n + 2 * n * p) * rho**n))
            if p <= mpf(1) / 2:
                k = mpf(1) / (4 * n * n)
                entries = [k * abs(f2), k * n * abs(f1), k * n * n * cn, k * n * abs(f1), k * n * n * cn,
                           k * n * (n - 1) * 3 * cn]
                slack["entry"] = max(slack["entry"], max(entries) / rho**n)
        print(f"t = {float(t):+.6f}  p = {float(p):.6f}  rho = {float(rho):.6f}")
    print(f"formula for c_n' against central differences, largest difference / rho^n: {float(worst1):.2e}")
    print(f"formula for c_n'' against central differences, largest difference / rho^n: {float(worst2):.2e}")
    print("largest c_n / rho^n: {:.6f}".format(float(slack["c"])))
    print("largest |c_n'| / (n rho^n): {:.6f}".format(float(slack["c1"])))
    print("largest |c_n''| / ((n^2 + 2 n p) rho^n): {:.6f}".format(float(slack["c2"])))
    print("largest entry of a mode / rho^n, where p <= 1/2: {:.6f} (bound 3/4, the program uses 9/4)".format(float(slack["entry"])))
    rho = mp.exp(-(BETA - (T0 + mpf("0.002"))))
    tail = mpf(9) / 4 * rho**11 / (1 - rho)
    print(f"on the box: rho = {float(rho):.6f}, (9/4) rho^11 / (1 - rho) = {float(tail):.3e}")
    ok &= worst1 < mpf(10) ** -10 and worst2 < mpf(10) ** -10 and slack["entry"] <= mpf(3) / 4
    ok &= rho < mpf("0.144") and tail < mpf("1.5e-9")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
