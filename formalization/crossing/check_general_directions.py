"""Floating-point check of equation (2) on non-null directions.

Imports occupancy_symmetry_branch_stable.py from this directory.
"""
import numpy as np
from scipy.special import roots_legendre

from occupancy_symmetry_branch_stable import B as mixed_chart
from occupancy_symmetry_branch_stable import L as shift_chart
from occupancy_symmetry_branch_stable import value


def fourth_derivative(z):
    return z * (1 + z) / (1 - z)**3


def direct_coefficient(s, rho, c, B, cap, tilt):
    nodes, weights = roots_legendre(160)
    x = s * np.sin(np.pi * (1 + nodes) / 4)
    R = (1 - x) / (1 + x)

    def mean(values):
        return weights @ values / 2

    p, q = rho**2, c**2
    h = 1 / (np.pi * s)
    h2 = h * (1 / s**2 - 2)
    M, G = mean(np.log1p(x)), -mean(np.log1p(-x*x)) / 2
    gamma = -24*h*h - 4*h + 4*h2*(2*np.log(4*s) - M - 4)
    theta = np.arccos(c)
    z, w = rho*np.exp(1j*(theta - np.pi)), np.exp(2j*theta)
    l1, l3 = -np.log(abs(1-w)), (w/(1-w)**2).real
    m = 1j*cap if tilt else cap

    diagonal = B**4*gamma/192
    equatorial_zonal = B**4*(-h/6 - h*h - M*h2/6)/8
    cross_zonal = B**4*(h2*G-h)/24
    cross_outer = (fourth_derivative(z)*(B-m)**4
                   + mean(fourth_derivative(z*R))*(B+m)**4).real/48
    cross_strip = (h/6*(z/(1-z)**2*(-B**4 + 2*m*B**3 - 3*m*m*B*B)).real
                   + h2*B**4*np.log(abs(1-z)**2)/24)
    if tilt:
        equatorial_azimuthal = B**4*(-h*l3/2 - h2*l1/24)
        caps = cap**4*fourth_derivative(p)/6
    else:
        equatorial_azimuthal = B**4*(mean(fourth_derivative(w*R)).real/6
                                     - h*l3/6 - h2*l1/24)
        caps = cap**4*mean(fourth_derivative(p/R)+fourth_derivative(p*R))/12
    return sum([diagonal, equatorial_zonal, equatorial_azimuthal, cross_zonal,
                cross_outer, cross_strip, caps])


def compare(tilt, B, cap):
    s, rho, c = 0.27, 0.44, 0.59
    chart = mixed_chart if tilt else shift_chart
    expected = direct_coefficient(s, rho, c, B, cap, tilt)

    def variance(a):
        coordinates = np.array([a*B, -np.log(rho), np.arccos(c), a*cap])
        return value(s, coordinates, 160, chart)

    base = variance(0)
    def quartic_estimate(a):
        return ((variance(2*a)-base) - 4*(variance(a)-base))/(12*a**4)

    coarse, fine = quartic_estimate(0.008), quartic_estimate(0.004)
    extrapolated = (4*fine-coarse)/3
    name = "mixed tilt" if tilt else "latitude shift"
    print(f"{name:14s} {B:6.2f} {cap:6.2f} {expected:14.8f} "
          f"{extrapolated:14.8f} {abs(extrapolated-expected):10.2e}")
    assert abs(extrapolated-expected) < 2e-5


if __name__ == "__main__":
    print("chart               B    cap        formula       variance   abs diff")
    for tilt in (True, False):
        for B, cap in [(0.65, 1.0), (0.65, -1.0), (0.0, 1.0), (1.0, 0.0)]:
            compare(tilt, B, cap)
