"""Floating point: for the polar orbit, E[r_a^n r_b^n] with r_c = exp(-|T - c|) and T of density sech(T)/pi, against
the closed form, for a <= b and gd the Gudermannian,
    (1/pi) [ e^{-n(a+b)} J_{2n}(e^a) + e^{-n(b-a)} (gd b - gd a) + e^{n(a+b)} J_{2n}(e^{-b}) ],
    J_m(X) = int_0^X 2 x^m / (1 + x^2) dx,   J_0 = 2 arctan X,   J_m + J_{m+2} = 2 X^{m+1} / (m + 1)."""
import numpy as np
from scipy.integrate import quad
def J(m, X): return quad(lambda x: 2 * x**m / (1 + x * x), 0, X, epsabs=1e-14, epsrel=1e-14)[0]
def gd(t): return 2 * np.arctan(np.tanh(t / 2))
def closed(n, a, b):
    return (np.exp(-n * (a + b)) * J(2 * n, np.exp(a)) + np.exp(-n * (b - a)) * (gd(b) - gd(a)) + np.exp(n * (a + b)) * J(2 * n, np.exp(-b))) / np.pi
def direct(n, a, b):
    f = lambda T: np.exp(-n * (abs(T - a) + abs(T - b))) / np.cosh(T) / np.pi
    return sum(quad(f, lo, hi, epsabs=1e-14, epsrel=1e-14)[0] for lo, hi in ((-40, a), (a, b), (b, 40)))
rng = np.random.default_rng(0); worst = 0
for k in range(200):
    a, b = np.sort(rng.uniform(-2.5, 2.5, 2)); n = int(rng.integers(1, 9)); worst = max(worst, abs(closed(n, a, b) - direct(n, a, b)))
print("largest difference over 200 random (n, a, b), n <= 8, |a|, |b| <= 2.5: %.1e" % worst)
X = 0.7; print("recurrence J_m + J_{m+2} - 2 X^{m+1}/(m+1) at X = 0.7, m = 0..5:", ["%.0e" % abs(J(m, X) + J(m + 2, X) - 2 * X**(m + 1) / (m + 1)) for m in range(6)])
