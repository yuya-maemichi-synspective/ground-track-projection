# Programs for `frozen/equatorial-pair-symmetry-breaking.md` §3

This directory holds the programs for `frozen/equatorial-pair-symmetry-breaking.md` §3, the loss of the last reflection symmetry on the branch of stationary points from the second degeneracy. They work in ball arithmetic at 288 bits (Arb, through python-flint) and are separate from the programs of `formalization/crossing/`.

| file | role |
|---|---|
| `gradient.py` | the first variations of the variance on the three pieces of the phase, with the logarithm at a cone point removed by an identity; the check of the holomorphy and of the bound of the integrand on complex rectangles of the parameters; the Gauss–Legendre rule with its error |
| `event.py` | derivatives by difference formulas with Cauchy remainders; the seven equations of the point and the contraction on a box of radius $10^{-32}$; the eigenvalues of the two blocks of the Hessian by the signs of pivots; the constants of the reduction |
| `continuation.py`, `predictor.json` | the curve of stationary points from the second degeneracy to the point, as the unique solution within $10^{-21}$ of a recorded polynomial, by Chebyshev interpolation of the residual and of its Jacobian with error bounds on an ellipse; `--generate` proposes a new polynomial |
| `replay.py`, `certificate.log` | the whole validated run and its recorded output |
| `floating.py`, `floating.log` | the same quantities and four stationary points off the symmetry in binary64, with no enclosure; needs SciPy |

    cd frozen/secondary-mixed-tilt
    python3 -u replay.py
    python3 -u floating.py

`replay.py` must end with `PASS: isolated event, local reduction and connection to s2.` It needs python-flint 0.9.0 and NumPy, which only proposes the shifts of the eigenvalue check; `requirements.txt` lists the versions of the recorded run. Run of 2026-12-05 with Python 3.13.18, python-flint 0.9.0, NumPy 2.5.3 and SciPy 1.18.1: `replay.py` takes 52 s on two processes and its output is identical to `certificate.log`; `floating.py` takes 1 s and agrees with `floating.log` to 6 digits. `numerics/conformal/checks/occupancy_secondary_tilt_check.py`, written separately on mpmath at 50 digits with its own quadrature, reproduces the eigenvalues and the constants to 10 digits or more and finds the stationary points on the three branches near the point; it computes no enclosure, so the enclosures of `frozen/equatorial-pair-symmetry-breaking.md` §3 rest on the one program.
