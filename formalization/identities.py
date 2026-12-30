"""Exact checks of polynomial identities used in configuration-theory.md and occupancy-covariance-kernel.md (sympy).

Each identity is reduced to a polynomial that must vanish identically, where needed modulo the constraints named in
the comment.  Logarithms and the expectation M are treated as independent symbols.  Exits nonzero if any check fails.
"""
import sys
import sympy as sp

R = sp.Rational
results = []
def check(name, expr):
    z = sp.simplify(sp.expand(expr)) == 0; results.append(z); print(f"{'ok    ' if z else 'FAILED'}  {name}")

# --- configuration-theory.md, section 3: Lambda from the second derivatives at the equator
h0, h2, M, s, P90, P180, l2, ls, pi = sp.symbols("h0 h2 M s P90 P180 ln2 lns pi")
kappa = -2 + 4 * h0 * (2 * (2 * l2 + ls) - M)                                   # ln(4 s) = 2 ln 2 + ln s
K11_90 = -2 * h0 * M + 2 * h0 * l2 + P90 - 1                                    # 4 h0 ln|1 - i| = 2 h0 ln 2
K11_180 = -2 * h0 * M + 4 * h0 * l2 + P180 - 1
Lam = R(1, 4) * (kappa + 2 * (K11_180 + P180) + 4 * (K11_90 - P90))
check("Lambda = -2 + 2 h0 (ln(16 s) - 2 M) + P180", Lam - (-2 + 2 * h0 * (4 * l2 + ls - 2 * M) + P180))

# --- section 4: circulant blocks and their eigenvalues
L = sp.Symbol("Lambda")
circ = lambda row: sp.Matrix(4, 4, lambda j, l: row[(l - j) % 4])
lat = circ([(4 * L + 4 * P90 - 2 * P180) / 16, P90 / 8, P180 / 8, P90 / 8])
lon = circ([(3 - 2 * P90 - P180) / 8, -(1 - P90) / 8, -(1 - P180) / 8, -(1 - P90) / 8])
for blk, name, vals in ((lat, "latitude", [(L + 2 * P90) / 4, (L + P90 - P180) / 4, (L + P90 - P180) / 4, L / 4]), (lon, "longitude", [0, (2 - P90 - P180) / 4, (2 - P90 - P180) / 4, (1 - P90) / 2])):
    for v, lam in zip(([1, 1, 1, 1], [1, 0, -1, 0], [0, 1, 0, -1], [1, -1, 1, -1]), vals):
        check(f"{name} block: eigenvector {v}", sum(abs(x) for x in sp.expand(blk * sp.Matrix(v) - lam * sp.Matrix(v))))
check("latitude diagonal entry: (kappa + 4 K11(90) + 2 K11(180)) / 16 = (4 Lambda + 4 P90 - 2 P180) / 16", (kappa + 4 * K11_90 + 2 * K11_180) / 16 - (4 * Lam + 4 * P90 - 2 * P180) / 16)

# --- section 5: expansions with h(x) = h0 + h2 x^2 / 2 and f0 = x - x^2 / 2 (terms through t^4)
t, x = sp.symbols("t x", positive=True)
dens = 2 * (h0 + h2 * x**2 / 2); f0 = x - x**2 / 2; d = t - x
E = lambda g: sp.integrate(sp.expand(g * dens), (x, 0, t))
trunc = lambda e: sum(sp.expand(e).coeff(t, k) * t**k for k in range(5))
zonal = trunc(2 * (E(f0 * d) - M * E(d)) + E(d * d) - E(d) ** 2)
check("zonal change: -2 M h0 t^2 + (4/3) h0 t^3 - [h0^2 + (h0 + M h2)/6] t^4", zonal - (-2 * M * h0 * t**2 + R(4, 3) * h0 * t**3 - (h0**2 + (h0 + M * h2) / 6) * t**4))
g = lambda r: l2 * r - r**2 + R(4, 6) * r**3                                    # g(r) - g(0) with derivatives ln 2, -2, 4, 0 at 0
cross = trunc(2 * sp.integrate(sp.expand(dens * (g(t) - g(x))), (x, 0, t)))
check("cross-ring change: 2 h0 ln2 t^2 - (8/3) h0 t^3 + (2 h0 + h2 ln2 / 6) t^4", cross - (2 * h0 * l2 * t**2 - R(8, 3) * h0 * t**3 + (2 * h0 + h2 * l2 / 6) * t**4))
check("cubic terms cancel: zonal + (1/2) cross", sp.expand(zonal + cross / 2).coeff(t, 3))
G_parts = (-24 * h0**2 - 4 * h0 - 4 * M * h2) + 2 * h2 * (2 * l2 + ls - 2) + (2 * h0 + 2 * h2 * l2 - 2 * (2 * s / pi - 4 * s**3 / (3 * pi))) + (24 * h0 + 2 * h2 * l2)
Gam = -24 * h0**2 + 22 * h0 + h2 * (2 * (4 * l2 + ls) - 4 - 4 * M) - 4 * s / pi + 8 * s**3 / (3 * pi)
check("Gamma = sum of its four parts", G_parts - Gam)
check("t^4 coefficients: 24 (zonal + cross / 2) = zonal part + cross part of Gamma", 24 * sp.expand(zonal + cross / 2).coeff(t, 4) - ((-24 * h0**2 - 4 * h0 - 4 * M * h2) + (24 * h0 + 2 * h2 * l2)))
Mc = sp.solve(sp.Eq(2 * (4 * l2 + ls) - 4 * M, 2 * pi * s - 2 * s**2), M)[0]     # Lambda = 0 with h0 = 1 / (pi s)
check("critical form of Gamma", Gam.subs(M, Mc) - (-24 * h0**2 + 22 * h0 + h2 * (2 * pi * s - 2 * s**2 - 4) - 4 * s / pi + 8 * s**3 / (3 * pi)))
check("3 pi^2 s^3 Gamma_critical = polynomial G3 of smt/gamma_*.smt2",
      sp.cancel(3 * pi**2 * s**3 * (-24 * h0**2 + 22 * h0 + h2 * (2 * pi * s - 2 * s**2 - 4) - 4 * s / pi + 8 * s**3 / (3 * pi)).subs({h0: 1 / (pi * s), h2: (1 / s**2 - 2) / (pi * s)}))
      - (-72 * s + 66 * pi * s**2 + 3 * pi * (1 - 2 * s**2) * (2 * pi * s - 2 * s**2 - 4) - 12 * pi * s**4 + 8 * pi * s**6))

# --- section 6: on the branch Lambda = -Gamma t^2 / 6
Gm, tt = sp.symbols("Gamma t")
Lb = -Gm * tt**2 / 6
check("curvature on the branch: Lambda + Gamma t^2 / 2 = -2 Lambda", Lb + Gm * tt**2 / 2 + 2 * Lb)
check("variance difference: Lambda t^2 / 2 + Gamma t^4 / 24 = -3 Lambda^2 / (2 Gamma)", sp.cancel(Lb * tt**2 / 2 + Gm * tt**4 / 24 + 3 * Lb**2 / (2 * Gm)))

# --- section 2: unit vectors in the plane; reduce modulo x_j^2 + y_j^2 = 1
def reduce_unit(e, xs, ys):
    e = sp.expand(e)
    for a, b in zip(xs, ys): e = sp.expand(sp.rem(e, a**2 + b**2 - 1, b))
    return e
for n in (3, 4):
    xs, ys = sp.symbols(f"x1:{n + 1}"), sp.symbols(f"y1:{n + 1}")
    c = {(j, l): xs[j] * xs[l] + ys[j] * ys[l] for j in range(n) for l in range(j + 1, n)}
    check(f"{n} unit vectors: 2 sum c_jl + {n} = |sum u_j|^2", reduce_unit(2 * sum(c.values()) + n - sum(xs) ** 2 - sum(ys) ** 2, xs, ys))
a, b, dd = sum(v**2 for v in xs), sum(u * v for u, v in zip(xs, ys)), sum(v**2 for v in ys)
check("4 unit vectors: trace of M = 4", reduce_unit(a + dd - 4, xs, ys))
check("4 unit vectors: tr M^2 = 4 + 2 sum c_jl^2", reduce_unit(a**2 + 2 * b**2 + dd**2 - 4 - 2 * sum(v**2 for v in c.values()), xs, ys))
aa, bb = sp.symbols("a b")
check("trace 4: a^2 + 2 b^2 + d^2 - 8 = (a - d)^2 / 2 + 2 b^2 with d = 4 - a", aa**2 + 2 * bb**2 + (4 - aa) ** 2 - 8 - ((2 * aa - 4) ** 2 / 2 + 2 * bb**2))
F0, F1, Fm = sp.symbols("F0 F1 Fm1"); cc = sp.Symbol("c"); a2 = Fm - F0 + F1; Pi = F0 + F1 * cc + a2 * cc**2
check("Hermite minorant: Pi(-1) = F(-1)", Pi.subs(cc, -1) - Fm)
check("Hermite minorant: Pi(0) = F(0), Pi'(0) = F'(0)", (Pi.subs(cc, 0) - F0) ** 2 + (sp.diff(Pi, cc).subs(cc, 0) - F1) ** 2)
check("lower bound: 6 F(0) - 2 F'(0) + 2 a2 = 4 F(0) + 2 F(-1)", 6 * F0 - 2 * F1 + 2 * a2 - (4 * F0 + 2 * Fm))

# --- occupancy-covariance-kernel.md, section 9
p, w = sp.symbols("p w")
check("antipodal bound: (1 - p) w - p w + p^2 = (p - w)^2 + w (1 - w)", (1 - p) * w - p * w + p**2 - ((p - w) ** 2 + w * (1 - w)))
print(f"sympy {sp.__version__}: {sum(results)} of {len(results)} identities hold")
sys.exit(0 if all(results) else 1)
