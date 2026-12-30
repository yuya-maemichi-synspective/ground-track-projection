# Local minima above 51.17°: a numerical survey

Appendix to `report.md` §5, 2026-12-10. The local minima of the variance over p2 configurations that descents find at five inclinations above 51.17° and for the polar orbit, and the stationary points near the minimum of the polar orbit. The searches use floating point. Separate enclosures are available for the two-ring minimum for the polar orbit and the pole–triangle minimum at $s=23/25$ (`minimizers-at-23-25.md`). The question of the minimizer above 51.17° is stated in `open-questions.md` §2.

## 1. The lowest local minima at six inclinations

From 120 descents over p2 configurations at each of five effective inclinations $ι$, with $s = \sin ι$, and 240 for the polar orbit (§3), the three lowest among the end points of the descents that have distinct cone points and lie within 0.1° of a stationary point of the variance on the sphere are, by value:

| $s$ | $ι$ | lowest | second | third |
|---|---|---|---|---|
| 0.80 | 53.13° | 0.027007, the minimizer of the equatorial-pair family, cap points at ±70.12° | 0.027269, pole–triangle, parallel at 15.81° | 0.030816, two cone points at the poles and two on the equator, a saddle at this inclination (`equatorial-pair-family.md` §9) |
| 0.866025 | 60.00° | 0.026341, pole–triangle, parallel at 17.80° | 0.029120, equatorial pair, cap points at ±78.03° | 0.029858, two cone points at the poles and two on the equator, a saddle at this inclination (`equatorial-pair-family.md` §9) |
| 0.92 | 66.93° | 0.027094, pole–triangle, parallel at 19.77° | 0.032676, two at the poles and two on the equator | 0.037202, two-ring at ±31.71° |
| 0.96 | 73.74° | 0.030898, pole–triangle, parallel at 21.70° | 0.035485, two-ring at ±34.00° | 0.041980, two at the poles and two on the equator |
| 0.99 | 81.89° | 0.034280, two-ring at ±35.47° | 0.044359, pole–triangle, parallel at 24.02° | none found |
| 1 | 90° | 0.033908, two-ring at ±35.90° | none found | |

Every named value is the minimum of its family as the note on that family evaluates it (§4). The descents run in the Mercator ordinates and longitudes $(t_j, λ_j)$ of the cone points, and at the lowest end point of each entry of the table the components of the gradient in these coordinates are at most $3 \times 10^{-7}$. Both derivatives in a cone point tend to 0 in these coordinates as the point tends to a pole, whatever the slope on the sphere, so the end points are tested in the tangent planes of the sphere at the four cone points as well (§4): each end point of the table has a stationary point within 0.1° in every cone point, and the Hessian there has one negative eigenvalue at the two entries named as saddles and none at the others.

One descent at $s = 0.80$ ends at a configuration that is not stationary, with a cone point at a pole, two at latitude 0.52° and one at 77.29°, and the variance 0.030688. In the tangent plane at the pole the gradient in the cone point there has the length 0.0118 per radian, and a descent in tangent planes from this configuration ends at the minimizer of the equatorial-pair family, 0.027007. Of the 590 end points at the five inclinations below 90° whose cone points are at least 2° apart, it is the only one that is not stationary.

The lowest minimum passes from the equatorial pair to the pole–triangle family and then to the two-ring family, as in `pole-triangle-family.md` §7, where the minima of the families are equal at 53.71° and at 77.17°. At 60.00° and 66.93° the Hessian of the lowest minimum, modulo rotation, has the eigenvalues 0.0258 (twice), 0.0919 (twice), 0.2703 (twice), 0.2944 and 0.0289 (twice), 0.0990 (twice), 0.3042, 0.3127 (twice), and the lowest saddle found from 80 rigid rotations of the minimum lies 0.0203 and 0.0164 above it.

## 2. The polar orbit

All four cone points are in the band, so $\mathcal{V}_1 = \operatorname{Var} f + \frac{1}{8} \sum_{n ≥ 1} \lVert \mathsf{B}_n \rVert^2 / n^2$ (`mode-bounds.md` §6), with $T$ of density $\frac{1}{π} \operatorname{sech} T$. All 240 descents end at the minimum of the two-ring family $\mathcal{C}_{\mathrm{r}}$, whose variance $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1$ lies between 0.0339079474869961064 and 0.0339079474869961196, with rings between 35.9032529° and 35.9032530° (`two-ring-family.md` §7, computer-assisted); the smallest value found is 0.0339079475, equal to it in the ten decimals printed. Its Hessian modulo rotation has the eigenvalues 0.0042 (twice, a tilt of the configuration about an equatorial axis), 0.0326 (the two rings turn against each other), 0.0608 (the rings move to the poles or to the equator), 0.1220 (twice) and 0.2597 (all four points move north); `two-ring-family.md` §8 proves the lower bound 0.0002. The other stationary points found, from 60 rigid rotations of the minimum:

| $\mathcal{V}_1 - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1$ | negative eigenvalues | latitudes | longitudes |
|---|---|---|---|
| 0.002375 | 1 | −52.35°, 0°, 0°, 52.35° | 0°, 231.3°, 128.7°, 0° |
| 0.013472 | 1 | ±39.73° twice | 180°, 325.4°; 145.4°, 0° |
| 0.015635 | 2 | −43.50°, 0°, 0°, 43.50° | 0°, 90°, 270°, 180° |
| 0.053140 and above | 4 or 5 | | |

Rigid rotations of the minimum cost little: over 4000 random rotations $\mathcal{V}_1 - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1$ has the median 0.0035 and the maximum 0.060, and a tilt by 5°, 10°, 20° about an equatorial axis costs 0.00007, 0.0003, and 0.0011 to 0.0017. With $q = v^{\mathsf{T}} H_0 v$ for a displacement $v$ in the coordinates $(t_j, λ_j)$ and the Hessian $H_0$ at the minimum, the ratio of $\mathcal{V}_1 - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1$ to $\frac{q}{2}$ over 400 random directions lies between 0.957 and 1.047 at $q = 2 \times 10^{-5}$, between 0.789 and 1.283 at $5 \times 10^{-4}$ and between 0.691 and 1.608 at $2 \times 10^{-3}$. The Hessian does not stay positive definite on boxes aligned with the eigenvectors of $H_0$: on the box with half-widths $1.2 \sqrt{2δ/λ_i}$ its smallest eigenvalue over 150 points is $-0.0002$ for $δ = 10^{-4}$ and $-0.0047$ for $δ = 3 \times 10^{-4}$; the tilt is a rotation, and a straight displacement along its eigenvector leaves the set of rotated configurations. The truncation to $N$ modes loses 0.00248, 0.00079, 0.00038, 0.00015, 0.000038 at the minimum for $N$ = 4, 8, 12, 20, 40.

The modes of the polar orbit and the second derivatives of its zonal part are elementary (`mode-bounds.md` §8).

## 3. Evaluation

The programs of `numerics/minimizer_identity/` are binary64. `polar/polar_variance.py` evaluates $\mathcal{V}_1$ and its truncations by Gauss–Legendre quadrature on the pieces of the phase between the cone points, and `anchor/variance.py` the variance for $0 < s ≤ 1$; the descents are BFGS in the coordinates $(t_j, λ_j)$ from random p2 configurations, the other stationary points are found by Gauss–Newton on the gradient from rigid rotations of a minimum, and the Hessians are taken by differences, for $s < 1$ in a tangent chart of the four points on the sphere.

## 4. Validation

Runs of 2026-12-10 with Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, in `numerics/minimizer_identity/`: the 17 runs behind the logs of `polar/` and `anchor/` other than `anchor_end_points_check.log` give output identical to the logs, apart from the line of `polar_descents_check.log` with the time of one evaluation; `y0.npy`, `Q.npy` and `lam.npy` are identical byte for byte. The longest of these runs take 674 s and 536 s (`anchor_local.py` at the two inclinations) on two cores.

- **The families,** `numerics/conformal/checks/occupancy_minimizer_survey_check.py`: the minimum of each of the three families from the evaluation of its own note, with the configuration of two cone points at the poles and two on the equator, at the six inclinations of the table of §1. Every named entry of the table agrees with it to the six decimals given, and so do the ring, parallel and cap latitudes to 0.01°. At $s$ = 0.92, 0.96 and 0.99 the minimizer of the equatorial-pair family has its cap points at the poles, with the variance 0.032676, 0.041980 and 0.071262 of that configuration.
- **Stationarity of the end points,** `anchor/anchor_end_points_check.py`, run on 2026-12-29 with the same versions: the 120 descents at each of the five inclinations, repeated, give the five logs of `anchor/anchor_survey.py`, 600 end points in all. Ten of them have two cone points closer than 2° and are not tested. At the other 590 the gradient is taken by central differences in the tangent planes at the four cone points, in which a pole is an interior point: 166 have a cone point within 0.1° of a pole, and 589 have a stationary point, with a gradient below $10^{-8}$, within 0.1° in every cone point. The exception is the end point with the variance 0.030688 of §1: its gradient is below $3 \times 10^{-7}$ in the coordinates $(t_j, λ_j)$ and has the length 0.0118 per radian in the tangent plane at the pole, and central differences with the steps $10^{-4}$ and $10^{-5}$ agree within $10^{-8}$. The descent from it ends at the variance of the minimizer of the equatorial-pair family within $10^{-8}$, with the latitudes of that minimizer and its distances between cone points within 0.01°. For the polar orbit the gradient at the minimum is below $10^{-7}$ in the tangent planes, and the first three rows of the table of §2, tested from the digits printed in the log, have a stationary point within 0.1° with the value and the number of negative eigenvalues of the table.
- **The polar orbit:** the minimum of the two-ring family from `polar/polar_variance.py` agrees with the 40 digits of `two-ring-family.md` §11 to $2 \times 10^{-14}$.
