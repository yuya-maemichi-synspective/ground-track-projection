"""Floating point: |d^2 T / dU^2| for T = artanh(s sin U) against s / (1 - s^2), and its part with x^2 < c against
s / (8 (1 - s^2)), where x = s |sin U| and c = 2 s^2 - 1. 125 values of s from 0.01 to 1 - 1e-7, 400001 phases each."""
import numpy as np
S = np.concatenate((np.linspace(0.01, 0.99, 99), 1 - np.logspace(-2, -7, 26)))
whole = part = 0.0
for s in S:
    x = s * np.sin(np.linspace(0, np.pi / 2, 400001)); c = 2 * s * s - 1
    v = x * np.abs(c - x * x) / (1 - x * x) ** 2
    whole = max(whole, v.max() * (1 - s * s) / s)
    if c > 0: part = max(part, v[x * x < c].max() * 8 * (1 - s * s) / s)
print("values of s: %d" % len(S))
print("largest sup |d2T/dU2| (1 - s^2) / s: %.12f" % whole)
print("largest sup over x^2 < c of |d2T/dU2| * 8 (1 - s^2) / s: %.6f" % part)
