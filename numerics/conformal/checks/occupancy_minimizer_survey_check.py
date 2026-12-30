"""Floating point: the minima of the three families of the notes at the inclinations of the survey of local minima of
local-minima-survey.md, section 1, each from the evaluation of its own note: the minimizer of the equatorial-pair
family, with the latitude of its cap points; the minimum of the pole-triangle family, with the latitude of its
parallel; the minimum of the two-ring family, with the latitude of its rings; the configuration with two cone points
at the poles and two antipodal on the equator; and Mercator. Then the largest second derivative of T = artanh(s sin U) in
the phase on a grid, against s / (1 - s^2). For comparison with the values that descents over all
p2 configurations reach. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_minimizer_survey_check.py.

    uv run --locked python conformal/checks/occupancy_minimizer_survey_check.py > conformal/checks/occupancy_minimizer_survey_check.log
"""
import numpy as np
from numerics.conformal.checks import occupancy_equatorial_pair_check as ep
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks import occupancy_tworing as tr

if __name__ == "__main__":
    for s in (0.80, 0.866025, 0.92, 0.96, 0.99, 1.0):
        line = [f"s = {s}: Mercator " + ("infinite" if s == 1 else f"{pt.mercator(s):.6f}")]
        if s < 1:
            rho, c, v_pair_min = ep.minimum(s); line.append(f"equatorial pair {v_pair_min:.6f}, cap points at {np.degrees(np.arcsin((1 - rho * rho) / (1 + rho * rho))):.2f} deg")
            Et, t = pt.minimum(s); line.append(f"pole-triangle {Et:.6f}, parallel at {np.degrees(np.arcsin(np.tanh(t))):.2f} deg")
            line.append(f"poles and equator {ep.family(s, 1e-9, 0.0):.6f}")
        roots = tr.stationary_points(s); value = lambda t, s=s: np.atleast_1d(tr.two_ring_variance(s, t))[0]; best = min(roots, key=value)
        line.append(f"two-ring {value(best):.6f}, rings at {tr.latitude(best):.2f} deg")
        print("; ".join(line), flush=True)
    for s in (0.77, 0.779, 0.92):
        U = np.linspace(-np.pi / 2, np.pi / 2, 2000001); x = s * np.sin(U)
        d2 = np.abs(x * (2 * s * s - 1 - x * x) / (1 - x * x) ** 2)
        print(f"s = {s}: largest |d2T/dU2| on {len(U)} phases {d2.max():.6f} at U = {np.degrees(U[d2.argmax()]):.1f} deg; s/(1 - s^2) = {s / (1 - s * s):.6f}; s^3/(1 - s^2)^2 = {s**3 / (1 - s * s) ** 2:.4f}")
