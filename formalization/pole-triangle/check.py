"""Binary64 comparisons for the pole–triangle reduction. Run with uv run --locked python check.py."""
import platform

import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.special import roots_legendre, spence

from reference import pilot_gap_search as pilot


def evaluate(s, t, order=96):
    """Return the reduced variance and its derivative in the parallel ordinate."""
    beta = np.arctanh(s)
    nodes, weights = roots_legendre(order)
    half_pi = np.pi / 2
    cuts = [-half_pi, half_pi]
    if abs(t) < beta:
        crossing = np.arcsin(np.tanh(t) / s)
        cuts.insert(1, crossing)
    else:
        crossing = np.copysign(half_pi, t)
    terms = []
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        # Cosine grading, with distances to the panel ends computed directly.
        angle = (nodes + 1) * np.pi / 4
        left = (hi - lo) * np.sin(angle)**2
        right = (hi - lo) * np.cos(angle)**2
        u = lo + left
        w = weights * np.sin(2 * angle) * (hi - lo) / 4
        track = np.arctanh(s * np.sin(u))
        du = -right if crossing == hi else left
        # Use the sine difference identity near a turning latitude.
        cosine = np.cos(crossing + du / 2)
        if abs(crossing) == half_pi:
            cosine = -np.sign(crossing) * np.sin(du / 2)
        delta = 2 * s * cosine * np.sin(du / 2)
        tanh_difference = delta / (1 - s**2 * np.sin(u) * np.sin(crossing))
        difference = np.arctanh(tanh_difference)
        if abs(t) > beta:
            difference += np.copysign(beta, t) - t
        distance = np.abs(difference)
        epsilon = -np.sign(difference)
        f = track / 4 + 3 * distance / 4 - np.log(np.cosh(track))
        one_minus = -np.expm1(-6 * distance)
        azimuthal = spence(one_minus) / 8
        terms.append((w, f, azimuthal, epsilon, np.log(one_minus)))
    w, f, azimuthal, epsilon, log_term = np.concatenate(terms, axis=1)
    centered = f - w @ f
    value = w @ (centered**2 + azimuthal)
    slope = w @ (epsilon * (1.5 * centered + 0.75 * log_term))
    return value, slope


def main():
    print("Python", platform.python_version(), "NumPy", np.__version__, "SciPy", scipy.__version__)
    print("s       t(root)       latitude      variance      |V-Vpilot|  |t-tpilot|")
    for s in (0.64, 0.70, 0.76, 0.78, 0.80, 0.85, 0.90, 0.95, 0.98):
        root = brentq(lambda t: evaluate(s, t)[1], 0., 0.5 * np.arctanh(s))
        value, slope = evaluate(s, root)
        ref_value, ref_root = pilot.triangle(s)
        print(f"{s:.2f}  {root:12.9f}  {np.degrees(np.arcsin(np.tanh(root))):11.7f}  "
              f"{value:12.9f}   {abs(value-ref_value):.2e}    {abs(root-ref_root):.2e}")
        assert abs(value-ref_value) < 1e-10 and abs(root-ref_root) < 3e-7
        assert abs(slope) < 1e-10

    print("s=0.85   t/beta   |V-general kernel|   |slope-central difference|")
    s = .85
    beta = np.arctanh(s)
    for factor in (-1.4, -1., -.45, 0., .45, 1., 1.4):
        t = factor * beta
        value, slope = evaluate(s, t)
        general = pilot.variance(s, [-25, t, t, t], [0, 0, 2*np.pi/3, 4*np.pi/3])
        h = 1e-5
        fd = (evaluate(s, t+h)[0] - evaluate(s, t-h)[0]) / (2*h)
        print(f"         {factor:6.2f}        {abs(value-general):.3e}             {abs(slope-fd):.3e}")
        assert abs(value-general) < 1e-9
        if abs(factor) != 1:
            assert abs(slope-fd) < 5e-8
        else:
            # The derivative is continuous, but finite differences converge
            # slowly at a band edge. Cross-check the phase integral at higher order.
            refined = evaluate(s, t, 240)[1]
            print(f"         edge slope {refined:+.9f}, |96-240|={abs(slope-refined):.3e}")
            assert abs(slope-refined) < 5e-7
            assert abs(slope-fd) < .05
    print("PASS. Floating-point checks only.")


if __name__ == "__main__":
    main()
