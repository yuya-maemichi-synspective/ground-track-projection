# Machine checks of the algebraic steps

Solver and proof-assistant checks for the finite, exact part of the proofs in `kernel-diagonal.md`, `configuration-theory.md`, `two-ring-family.md`, `occupancy-covariance-kernel.md`, `mode-bounds.md`, `mercator-limit.md`, `identification.md`, `two-cap-projection.md`, `three-band-exterior.md`, `four-band-exclusion.md` and `minimizers-at-23-25.md`. The analytic steps of the notes are ordinary proofs and are not checked here. Results recorded on 2026-12-04 are in `result.txt`, with the output of `run.py` from 2026-12-19 and of `attainment_inputs.py` from 2026-12-10.

## Diagonal note: the count of stationary points

The count of stationary points (`kernel-diagonal.md` §7) rests on $S_s''(ω) < 0$, proved through

$$ζ\,(1 - s^2 ξ^2)^2\,S_s''(ω) = \sum_{k=0}^{4} B_k \binom{4}{k} s^k (1 - s)^{4-k}, \qquad B_k < 0.$$

In the files the note's $ξ = \sin ω$, $ζ = \cos ω$, $m = 2ω/π$, $ϱ = 1/π$ are the real variables `u`, `v`, `m`, `r`.

| step of `kernel-diagonal.md` §7 | artifact | statement checked | status |
|---|---|---|---|
| Bernstein expansion of $S_s''$ | `expansion.py` | polynomial identity modulo $u^2 + v^2 = 1$, exact | holds (sympy) |
| $B_0 < 0$ | `smt/b0.smt2` | premises and $B_0 ≥ 0$ unsatisfiable | unsat |
| $B_1 < 0$ | `smt/b1.smt2` | same for $B_1$ | unsat |
| $B_2 < 0$ | `smt/b2.smt2` | same for $B_2$ | unsat |
| $B_3 < 0$ | `smt/b3.smt2` | same for $B_3 / v$, on $ω ≤ π/4$ and on $ω ≥ π/4$ | unsat, unsat |
| $B_4 < 0$ | `smt/b4.smt2` | same for $2 B_4 / v^3$, on $ω ≤ π/4$ and on $ω ≥ π/4$ | unsat, unsat |

Before each of these, the premises alone are checked to be satisfiable, so that no result is vacuous.

### Premises

The solver sees real variables and polynomial constraints only. Each premise is a fact about $ω ∈ (0, π/2)$ proved in the note or immediate:

| premise | source |
|---|---|
| $0 < u, v < 1$, $u^2 + v^2 = 1$ | $u = \sin ω$, $v = \cos ω$ |
| $7/22 < r < 1/3$ | $3 < π < 22/7$ |
| $2ru ≤ m ≤ u$ | $\sin ω ≤ ω$; concavity of sine |
| $2u^2 ≤ 1$ (`b3`, $ω ≤ π/4$) | $\sin ω ≤ 1/\sqrt{2}$ |
| $2u^2 ≥ 1$, $2m ≥ 1$, $m ≥ 1 - v$ (`b3`, $ω ≥ π/4$) | $\sin ω ≥ 1/\sqrt{2}$; $ω ≥ π/4$; concavity of cosine |
| $4m ≤ 3u$ (`b4`, $ω ≤ π/4$) | $m/u$ increasing with value $1/\sqrt{2} < 3/4$ at $π/4$ |
| $2m^2 ≥ u^2$, $2v^2 ≤ 1$ (`b4`, $ω ≥ π/4$) | $m/u ≥ 1/\sqrt{2}$; $\cos ω ≤ 1/\sqrt{2}$ |

Of the premises of the first three rows, each case states those that the theorem of the same name in `lean/PolynomialInequalities.lean` takes as hypotheses: `b0` only $0 < u$ and $7/22 < r$; `b1` all but $u^2 + v^2 = 1$; `b2` all; `b3` all but $u < 1$, $v < 1$ for $ω ≤ π/4$ and all but $2ru ≤ m$ for $ω ≥ π/4$; `b4` all but $u < 1$, $m ≤ u$ for $ω ≤ π/4$ and all but $u < 1$, $v < 1$ for $ω ≥ π/4$.

The two phase regions cover $(0, π/2)$. That the premises hold for the trigonometric quantities is outside what the solver checks; `lean/Diagonal.lean` proves it (`phasePremises_real`).

## Configuration note and pair terms

Polynomial identities are checked exactly with sympy (`identities.py`, 28 identities), with logarithms and the expectation $M$ as independent symbols. Polynomial inequalities are SMT problems.

| step | artifact | statement checked | status |
|---|---|---|---|
| `configuration-theory.md` §2, three points: $\sum c_{jl} ≥ -\frac{3}{2}$ | `identities.py`; `smt/triangle3.smt2` | $2 \sum c_{jl} + 3 = \lvert \sum \mathbf{u}_j \rvert^2$ modulo unit length; the inequality directly | holds; unsat |
| §2, four points: $\sum c_{jl} ≥ -2$ | `identities.py` | $2 \sum c_{jl} + 4 = \lvert \sum \mathbf{u}_j \rvert^2$ modulo unit length | holds |
| §2, four points: $\sum c_{jl}^2 ≥ 2$ | `identities.py`; `smt/frame4_trace.smt2` | $\operatorname{tr} \mathbf{M} = 4$ and $\operatorname{tr} \mathbf{M}^2 = 4 + 2 \sum c_{jl}^2$ modulo unit length; trace 4 implies $\operatorname{tr} \mathbf{M}^2 ≥ 8$ | holds; unsat |
| §2, Hermite minorant and the value of the bound | `identities.py` | interpolation conditions of $Π$; $6\mathcal{F}(0) - 2\mathcal{F}'(0) + 2a_2 = 4\mathcal{F}(0) + 2\mathcal{F}(-1)$ | holds |
| §3, $Λ$ from the second derivatives at the equator | `identities.py` | $\frac{1}{4}[κ + 2(\partial^2_{t_a} + \partial_{t_a}\partial_{t_b})K(π) + 4(\partial^2_{t_a} - \partial_{t_a}\partial_{t_b})K(\frac{π}{2})] = Λ$ | holds |
| §3, $\mathcal{J}''' > 0$ | `smt/jppp.smt2` | $(1 + s)^3 > 2 s^3$ on $0 < s ≤ 1$ | unsat |
| §4, the two circulant blocks | `identities.py` | the four eigenvectors with their eigenvalues, for each block; the diagonal entry of the latitude block | holds |
| §5, expansions | `identities.py` | zonal change and cross-ring change through $t^4$, cancellation of the cubic terms, $Γ$ as the sum of its four parts | holds |
| §6, critical form of $Γ$ | `identities.py` | substitution of $Λ = 0$; $3π^2 s^3 Γ$ as the polynomial used in the SMT files | holds |
| §6, $Γ(s_-) < 0$ | `smt/gamma_lower.smt2`, `smt/gamma_lower_terms.smt2` | sign of the critical form on $0.09 < s < 0.10$; each grouped term of the proof negative | unsat, unsat |
| §6, $Γ(s_+) > 0$ | `smt/gamma_upper.smt2`, `smt/gamma_upper_premises.smt2`, `smt/gamma_upper_bound.smt2` | sign of the critical form on $0.69 < s < 0.70$; the premises of the bound in the proof; the bound 2.1984 from those premises | unsat, unsat, unsat |
| §6, on the branch | `identities.py` | curvature $-2Λ$ and variance difference $-3Λ^2/(2Γ)$ from $Λ = -\frac{1}{6} Γ t^2$ | holds |
| `occupancy-covariance-kernel.md` §9, antipodal mixed derivative | `identities.py`; `smt/antipodal.smt2` | $(1 - p)w - pw + p^2 = (p - w)^2 + w(1 - w)$; positivity from $e ≥ (1 - p) w$ | holds; unsat |

In the files for §6, $π$ is a real variable `p` with $3.14159 < p < 3.14160$. The brackets $0.09 < s_- < 0.10$ and $0.69 < s_+ < 0.70$ are premises here; they are established by interval arithmetic in `numerics/conformal/checks/occupancy_square_brackets.py`.

The two four-point inequalities stated directly for four unit vectors (six real variables with three quadratic constraints) return `unknown` after 120 s with `qfnra-nlsat`. They are therefore split as above into an exact identity and an inequality in at most three variables.

## Two-ring family note: one stationary point between 19.47° and 43.98°

`crossing/` holds the interval-arithmetic part of the second theorem on the number of stationary points in `two-ring-family.md` §6: for $\frac{1}{3} ≤ s ≤ s_+$, $\mathcal{G}_s > 0$ on $\frac{1}{4} ≤ ω ≤ \frac{9}{8}$ and $\mathcal{G}_s' < 0$ on $\frac{9}{8} ≤ ω ≤ \frac{3}{2}$. The phases below $\frac{1}{4}$ and above $\frac{3}{2}$ are covered by estimates proved in the note.

| file | role |
|---|---|
| `crossing/single-crossing-certificate.json` | the partition: 1534 rectangles for the sign of $\mathcal{G}_s$ and 38 for the sign of $\mathcal{G}_s'$, with the lower bound found on each |
| `crossing/single_crossing_certificate.py` | generator: bisects until the enclosure decides the sign; `endpoint` checks the rational arithmetic of the two estimates, `all --json FILE` regenerates the partition |
| `crossing/verify_partition.py` | exact coverage of the two domains by the rectangles |
| `crossing/check_certificate.py` | checker written separately from the generator: coverage by areas and pairwise disjointness, enclosure of the sign on every recorded rectangle with its own evaluation (30 digits, 48 panels, $\mathcal{G}_s(0)$ by the midpoint rule with remainder), and the rational arithmetic of the estimates |
| `crossing/result.txt` | output of the checker, run of 2026-12-04 with mpmath 1.3.0 |

In the generator the normalized slope is `Q`, its value at $ω = 0$ is `Q0`, and `evalDiff` and `evalD` enclose $\mathcal{G}_s(ω) - \mathcal{G}_s(0)$ and $\mathcal{G}_s'(ω)$. Both programs need mpmath only:

    uv run --locked python crossing/single_crossing_certificate.py all
    uv run --locked python crossing/check_certificate.py

The first takes about 25 s and the second about 30 s. The result is relative to the interval arithmetic of mpmath and to the two programs; the formulas they enclose, the two estimates and the unimodality of $\mathcal{G}_s(0)$ are proved in the note. `numerics/conformal/checks/occupancy_tworing_phase_check.py` checks that floating-point values of the formulas of the note lie inside the enclosures of the checker.

## Two-ring family note: two stationary points above 43.98°

`crossing/` also holds the interval-arithmetic part of the third theorem on the number of stationary points in `two-ring-family.md` §6, for $\frac{69}{100} ≤ s ≤ 1$: $\mathcal{G}_s'/ω > 0$ on $0 ≤ ω ≤ \frac{3}{4}$, $\mathcal{G}_s > 0$ on $\frac{3}{4} ≤ ω ≤ 1$, and on each rectangle of $1 ≤ ω ≤ \frac{3}{2}$ either $\mathcal{G}_s > 0$ or $\mathcal{G}_s' < 0$. The phases above $\frac{3}{2}$ are covered by an estimate proved in the note.

| file | role |
|---|---|
| `crossing/supercritical-two-root-certificate.json` | six regions with 1738 rectangles, each tagged with the statement to verify: `rising`, `positive`, `positive_ibp` (the same sign from a second grouping of the terms), `pivot1`, `descending`; the regions at the fixed phases $\frac{3}{4}$ and 1 repeat parts of the others |
| `crossing/supercritical_two_root_certificate.py` | replays every rectangle with the tagged statement; `--coverage-only` checks the partition and the rational arithmetic of the estimate; must be run without `-O`, since it uses assertions |
| `crossing/check_supercritical.py` | checker written separately: coverage by areas (lengths, for the two lines) and pairwise disjointness, the tagged sign on every rectangle with its own evaluation (30 digits, 64 panels, $M(s)$ between its values at the ends of the rectangle), and the rational arithmetic of the estimate |
| `crossing/result_supercritical.txt` | output of the checker, run of 2026-12-04 with mpmath 1.3.0 |

    uv run --locked python crossing/supercritical_two_root_certificate.py
    uv run --locked python crossing/check_supercritical.py

The first takes about 30 s and the second about 45 s. Trust and scope are as for the first certificate.

## Two-ring family note: the inclination from which the infimum is attained

`crossing/` also holds the interval-arithmetic part of the theorem of `two-ring-family.md` §7. With $\hat{F}(s, ω)$ the variance of the member of phase $ω$ and $\mathcal{V}_s(A_{\mathrm{M}})$ the Mercator limit: $\hat{F}(s, 0) > \mathcal{V}_s(A_{\mathrm{M}})$ for $\frac{2}{5} ≤ s ≤ \frac{139}{200}$; $\hat{F}(s, ω) > \mathcal{V}_s(A_{\mathrm{M}})$ for $\frac{69}{100} ≤ s ≤ \frac{163}{200}$, $0 ≤ ω ≤ \frac{3}{4}$; and $\hat{F} < \mathcal{V}_s(A_{\mathrm{M}})$ at $(\frac{83}{100}, \frac{267}{500})$. The strict decrease of the gap for $s ≥ \frac{163}{200}$ is proved in the note.

| file | role |
|---|---|
| `crossing/two-ring-transition-certificate.json` | 3 intervals at $ω = 0$ and 213 rectangles, each with the number of panels to use |
| `crossing/two_ring_transition_certificate.py` | replays every rectangle and the point with the negative gap; `--coverage-only` checks the partition and the rational arithmetic of the estimate |
| `crossing/check_transition.py` | checker written separately: coverage by areas (lengths at $ω = 0$) and pairwise disjointness, the sign on every rectangle and at the point with its own evaluation (30 digits, twice the recorded panels, 20 terms of the dilogarithm with a tail bound), the bracket in degrees, and the rational arithmetic of the estimate |
| `crossing/result_transition.txt` | output of the checker, run of 2026-12-05 with mpmath 1.3.0 |

    uv run --locked python crossing/two_ring_transition_certificate.py
    uv run --locked python crossing/check_transition.py

The first takes about 15 s and the second about 50 s. Trust and scope are as for the other two certificates. The polynomial inequality $x^3 + 13x^2 - 7x + 1 > 0$ on $[0, 1]$ used in the estimate is proved in the note by a discriminant.

## Two-ring family note: stability of the branch of minima in all directions

`crossing/` also holds the interval-arithmetic part of the theorem of `two-ring-family.md` §8: on 56 intervals of $s$ tiling $[\frac{69}{100}, 1]$, each with a phase bracket, the normalized slope is negative at the lower phase and positive at the upper, and $\mathfrak{D}^\ast = (4\ell^\ast + C - S)(a + b) - Q^2 > 0$ on the rectangle. $4\ell^\ast$ equals the curvature term $4\ell$ of `configuration-theory.md` §7 at the stationary point only, which is where the sign is used.

| file | role |
|---|---|
| `crossing/transverse-certificate.json` | the 56 intervals with phase brackets and numbers of panels |
| `crossing/transverse_certificate.py` | generator and replay in binary64 interval arithmetic with outward steps (NumPy); `--coverage-only` checks the tiling; `--generate --certificate FILE` regenerates, using SciPy to propose brackets; must be run without `-O` |
| `crossing/check_transverse.py` | checker written separately on mpmath interval arithmetic: tiling, the two signs of the slope in mean-value form, $\mathfrak{D}^\ast > 0$, and the lower bound of the smaller tilt eigenvalue |
| `crossing/result_transverse.txt` | output of the checker, run of 2026-12-05 with mpmath 1.3.0 |

    uv run --locked python crossing/transverse_certificate.py
    uv run --locked python crossing/check_transverse.py

The first takes about 5 s and the second about 2 min. The replay relies on IEEE 754 binary64 with rounding to nearest, on `nextafter` and on NumPy without fast-math; the checker on mpmath. Their smallest bounds of $\mathfrak{D}^\ast$ agree to nine digits.

## Two-ring family note: the minimum for the polar orbit

`two-ring-polar/` holds the program for the theorem of `two-ring-family.md` §7 on the polar orbit: the derivative of the variance of the family is negative at the ring latitude 35.9032529° and positive at 35.9032530°, and the variance at the middle with a bound of the derivative between them encloses the minimum, $0.0339079474869961064 < F_1(t_{\min}(1)) < 0.0339079474869961196$. That the family has one stationary point for the polar orbit is the count of `two-ring-family.md` §6.

| file | role |
|---|---|
| `two-ring-polar/polar_two_ring_enclosure.py` | ball arithmetic at 128 bits (Arb, through python-flint) with Arb's rigorous integrator; the dilogarithm is kept off its cut and the logarithmic singularity is removed by pairing the two sides of the ring; ends with `PASS` |
| `two-ring-polar/polar_two_ring_enclosure.log` | its output, run of 2026-12-10 with python-flint 0.9.0 |

    uv run --locked python -I two-ring-polar/polar_two_ring_enclosure.py

Under one second; the run of 2026-12-10 with Python 3.13.18 and python-flint 0.9.0 gives output identical to the log. One program; no second enclosure is written. The floating-point companion with 40 digits is `numerics/conformal/checks/occupancy_tworing_polar_orbit_check.py`.

## Classification note: the two bounds for all p2 configurations

`crossing/check_collision.py` and `crossing/collision_bounds_check.py` are two programs for the numbers used in `classification.md` §2 and §3: the rational comparison $\frac{9}{31250} > \frac{8}{28545}$ behind the range $s ≤ \frac{3}{10}$; an interval bound showing that the member of phase $\frac{3}{5}$ of the two-ring family has variance below $\frac{1}{2} \mathcal{V}_s(A_{\mathrm{M}})$ at $s = \frac{9}{10}$; and the rational comparison of derivatives for $s ≥ \frac{9}{10}$. The first reuses the enclosure of `crossing/check_transition.py` and gives a two-sided enclosure of the gap; the second has its own evaluation and gives an upper bound. `crossing/result_collision.txt` is the output of the first, run of 2026-12-05 with mpmath 1.3.0. Each runs in a few seconds:

    uv run --locked python crossing/check_collision.py
    uv run --locked python crossing/collision_bounds_check.py

The proofs of the note, among them the inequality for power sums and the bound for two cone points in one cap, are by hand and are not checked by these programs.

## Classification note: the classification of the minimizers

`crossing/` also holds the interval-arithmetic part of the theorem on two cone points in one cap, `classification.md` §4: for $\frac{1}{4} ≤ s ≤ \frac{29}{32}$, a lower bound $\mathcal{B}$ of the variance of every configuration with two cone points north of the band and a third in the closed band exceeds an upper bound $\mathcal{U}$ of the minimum.

| file | role |
|---|---|
| `crossing/mixed-projection-certificate.json` | four binary trees of boxes, 11401 leaves, each with a number of panels |
| `crossing/mixed_projection_certificate.py` | generator (`--generate`, which overwrites the JSON) and replay, in binary64 interval arithmetic with outward steps; imports `transverse_certificate.py` for the arithmetic and `two_ring_transition_certificate.py` for the five anchor values; must be run without `-O` |
| `crossing/check_projection.py` | checker written separately on mpmath interval arithmetic: traversal and tiling of the trees, the anchor values through `check_transition.py`, and $\mathcal{B} - \mathcal{U} > 0$ on every leaf; takes the number of processes as an argument |
| `crossing/result_projection.txt` | output of the checker, run of 2026-12-05 with mpmath 1.3.0 |

    uv run --locked python crossing/mixed_projection_certificate.py
    uv run --locked python crossing/check_projection.py 2

The first takes about 15 s and the second about 3 min on two processes. Their smallest bounds agree to seven digits, 4.2173e-8.

## Classification note: Mercator is optimal up to 34.40°

`crossing/mercator_bound_check.py` and `crossing/check_mercator_range.py` are two programs for the enclosure used in `classification.md` §2: at $s = \frac{113}{200}$ the lower bound $\mathcal{L}_s(ξ)$ of the variance of every generalized configuration with a cone point in the closed band exceeds the variance of Mercator, on 1024 cells of $ξ$ in $[0, 1]$. The first works in binary64 interval arithmetic with outward steps and imports `transverse_certificate.py` and `mixed_projection_certificate.py`; the second is written separately on mpmath and imports `check_transition.py` for the Mercator variance. Neither needs recorded data. `crossing/result_mercator_range.txt` is the output of the second, run of 2026-12-05 with mpmath 1.3.0.

    uv run --locked python crossing/mercator_bound_check.py
    uv run --locked python crossing/check_mercator_range.py 2

The first runs in under a second and the second in about 40 s on two processes. The two inequalities for power sums and the monotonicity in $s$ are proved in the note.

## Mercator limit note: Mercator is optimal up to 37.58°

Three programs in `crossing/` hold the enclosures of `mercator-limit.md` §2. At $s = \frac{59}{100}$ the bound $\mathcal{L}_s(ξ_b, ξ_c)$ of the variance through two cone points of the closed band exceeds the variance of Mercator on 16512 cells of $(ξ_b, ξ_c)$. For $\frac{59}{100} ≤ s ≤ \frac{61}{100}$ the bound $\mathcal{L}_{s,κ}$ through the $κ$ = 2, 3, 4 cone points of the band, zonal part included, exceeds it on every box of a subdivision of the ordered latitudes.

| file | role |
|---|---|
| `crossing/two_point_bound_check.py` | the statement at $\frac{59}{100}$, in binary64 interval arithmetic with outward steps; imports the three earlier programs of that backend |
| `crossing/joint_variance_check.py` | the statement on $[\frac{59}{100}, \frac{61}{100}]$ on eight intervals of $s$, with boxes bisected until the bound is positive; imports the program above |
| `crossing/check_multi_point.py` | checker written separately for both statements, in binary64 with explicit margins and its own subdivision; the bound through one cone point is the mpmath table of `check_mercator_range.py` and the Mercator variance the mpmath bound of `check_transition.py` |
| `crossing/result_multi_point.txt` | output of the checker, run of 2026-12-05 with NumPy 2.5.3 and mpmath 1.3.0 |

    uv run --locked python crossing/two_point_bound_check.py
    uv run --locked python crossing/joint_variance_check.py
    uv run --locked python crossing/check_multi_point.py

The first two take about 1 s and 6 s; a run of the checker on 2026-12-20 took 11 s on a virtual machine with an Intel Xeon processor at 2.10 GHz. No data is recorded: each program generates its cells and boxes. All three rely on IEEE 754 binary64 with rounding to nearest and on NumPy; the first two step every result outward, and the checker widens every elementary result by a margin far above the rounding error. The table of $B_{\mathrm{pair}}$ and the zonal variance have no mpmath interval check. The lemma for two cone points, the monotonicity in $s$ and the reduction of the domain are proved in the note, and the argument uses the classification of the minimizers.

## Mercator limit note: Mercator is optimal up to 38.31°

Two further programs in `crossing/` hold the last enclosure of `mercator-limit.md` §2, for $\frac{61}{100} ≤ s ≤ \frac{31}{50}$ on four intervals of $s$: the bound $\mathcal{L}_{s,κ}$ for $κ$ = 3, 4, and for $κ = 2$ either $\mathcal{L}_{s,2}$ or the bound $\mathcal{L}^{\ast}_s$ with one longitude difference for all ordinates of the track.

| file | role |
|---|---|
| `crossing/check_shared_longitudes.py` | the statement in binary64 interval arithmetic with outward steps; imports the five earlier programs of that backend |
| `crossing/check_shared_angle.py` | checker written separately on the functions of `check_multi_point.py`, in binary64 with explicit margins, with its own tables in the angle and its own subdivision |
| `crossing/result_shared_angle.txt` | output of the checker, run of 2026-12-05 with NumPy 2.5.3 and mpmath 1.3.0 |

    uv run --locked python crossing/check_shared_longitudes.py
    uv run --locked python crossing/check_shared_angle.py

The first takes about 21 s; a run of the checker on 2026-12-20 took 27 s on a virtual machine with an Intel Xeon processor at 2.10 GHz. `check_shared_longitudes.py` extracts the zonal bound from its one-element array with `.item()`, which the current NumPy requires; its 12 results are the same, digit for digit, with NumPy 2.2.6 and 2.5.3. Trust and scope are as for the enclosures up to 37.58°.

## Mercator limit note: Mercator is optimal up to 40.54°

Two programs in `crossing/` hold the enclosure of `mercator-limit.md` §2 for $\frac{31}{50} ≤ s ≤ \frac{13}{20}$: the bound $\mathcal{L}_{s,κ}$ for $κ$ = 3, 4, and for $κ = 2$ either $\mathcal{L}_{s,2}$ or the bound $\mathcal{L}^{\mathrm{P}}_s$ obtained by projecting out the two cone points of the caps.

| file | role |
|---|---|
| `crossing/check_gap_projection.py` | the statement in binary64 interval arithmetic with outward steps, on the functions of `joint_variance_check.py`; the range of $s$ is given by `--start`, `--end`, `--step` in thousandths |
| `crossing/check_two_cap_projection.py` | checker written separately on the functions of `check_multi_point.py`, in binary64 with explicit margins, with its own enclosure of the projected modes and its own subdivision |
| `crossing/result_two_cap_projection.txt` | output of the checker, run of 2026-12-07 with NumPy 2.5.3 and mpmath 1.3.0 |
| `crossing/projection_explore.py` | floating point: the smallest value of the projection bound with 24 modes at eight inclinations; needs SciPy |

    uv run --locked python crossing/check_gap_projection.py --end 640 --step 5 --panels 1024
    uv run --locked python crossing/check_gap_projection.py --start 640 --end 650 --step 2 --panels 1024
    uv run --locked python crossing/check_two_cap_projection.py

The two runs of `check_gap_projection.py` take about 19 s and 36 s; a run of the checker on 2026-12-20 took 112 s on a virtual machine with an Intel Xeon processor at 2.10 GHz. Each run of `check_gap_projection.py` must end with `all passed True`, and the checker with `PASS`. Trust and scope are as for the enclosures up to 37.58°.

## Pole–triangle family note

`pole-triangle-family.md` §5 has three enclosures for the configurations with one cone point at a pole and three on a parallel: a member below $\mathcal{V}_s(A_{\mathrm{M}}) + \frac{s^2}{8}$ for $\frac{31}{50} ≤ s ≤ \frac{99}{100}$; all members above Mercator for $\frac{31}{50} ≤ s ≤ \frac{391}{500}$; one member below Mercator at $s = \frac{157}{200}$.

| file | role |
|---|---|
| `crossing/check_triangle_cap.py`, `crossing/check_triangle_gap.py`, `crossing/check_triangle_crossing.py` | the three statements in binary64 interval arithmetic with outward steps; the second and third cover the two parts of the range of $s$ of the comparison, and the third also the member at $\frac{157}{200}$ |
| `crossing/check_pole_triangle.py` | checker written separately in ball arithmetic (Arb, through python-flint 0.9.0), with its own subdivision; parts `cap`, `mercator`, `witness` |
| `crossing/result_pole_triangle.txt` | output of the checker, run of 2026-12-07 |
| `pole-triangle/check_witness_arb.py`, `pole-triangle/witness-arb.log` | a further evaluation of the member at $\frac{157}{200}$ in Arb |
| `pole-triangle/check.py`, `pole-triangle/verification.log`, `pole-triangle/reference/pilot_gap_search.py` | floating point: the variance of the family and its derivative against the general variance and against the minimization of the pilot; the pilot of 40 descents at eight inclinations |
| `crossing/triangle_analysis.py`, `crossing/global_search.py` | floating point: the minimum of the family, the blocks of the Hessian and the three comparisons; the search over p2 configurations in two stereographic charts for each cone point |
| `global-search/` | the output of the search: `global-search.log`, all end points and groups in `global-search.jsonl`, the groups in `local-minimum-candidates.csv`, the values per inclination in `inclination-summary.csv`; the two CSV files were derived from the `.jsonl` by a step that the archive does not hold. In the locked environment on another processor (2026-12-27) the search ends with 186 groups for the 185 stored: at $s = 0.76$ one random start stops with two points 0.0064 apart where the stored run has 0.0017, on the other side of the threshold 0.002 for a collision |

    uv run --locked python crossing/check_triangle_cap.py
    uv run --locked python crossing/check_triangle_gap.py
    uv run --locked python crossing/check_triangle_crossing.py
    uv run --locked python crossing/check_pole_triangle.py

`check_triangle_cap.py` and `check_triangle_crossing.py` take a number out of a one-element array with `.item()`, which the current NumPy requires; their results are those of the recorded logs. The first three programs take 1 s, 5 s and 15 s, the fourth about 7 min on two processes; it must end with `PASS`. The search is rerun by `uv run --locked python crossing/global_search.py --starts 12 --nodes 24 --workers 4 --output out.jsonl`. `numerics/conformal/checks/occupancy_pole_triangle_check.py` checks the formulas of the note in floating point, the Hessian included.

## First attainment note: a p2 configuration better than Mercator from 51.27°

Two programs in `crossing/` hold the enclosures of `first-attainment.md` §2 for the configuration $A_\ast$ with two cone points on the equator at longitudes $\pm\arccos\frac{2}{5}$ and two at $\sin φ = \pm\frac{15}{16}$ on the meridian $π$: $\mathcal{V}_s(A_\ast) < \mathcal{V}_s(A_{\mathrm{M}})$ at $s = \frac{39}{50}$, and a negative upper bound of the derivative in $s$ of the smooth part of the difference on 20 equal intervals of $[\frac{39}{50}, \frac{83}{100}]$.

| file | role |
|---|---|
| `crossing/check_four_point_competitor.py` | both statements in binary64 interval arithmetic with outward steps; imports `transverse_certificate.py` and `mixed_projection_certificate.py` |
| `crossing/check_competitor.py` | checker written separately on mpmath interval arithmetic, with bounds from the ends of each panel for the monotone terms; imports `check_transition.py` for the Mercator variance |
| `crossing/result_competitor.txt` | output of the checker, run of 2026-12-05 with mpmath 1.3.0 |

    uv run --locked python crossing/check_four_point_competitor.py
    uv run --locked python crossing/check_competitor.py

They take about 1 s and 8 s. No data is recorded. The formula for $\mathcal{V}_s(A_\ast)$, the monotonicity of the two terms left out of the derivative and the differentiation under the expectation are proved in the note; the attainment from $\frac{39}{50}$ on uses in addition the classification of the minimizers and, from $\frac{83}{100}$ on, the certificates behind the transition of the two-ring family.

## Equatorial-pair family note

`crossing/` holds the programs for `equatorial-pair-family.md`: the sign of $Δ_{\mathrm{P}}$ and the cap-edge bound (§4), the comparison of the minimum of the family with Mercator and the attainment from $s = \frac{779}{1000}$ (§5), the comparison with the two-ring family (§6), the degeneracies of the Hessian along the branch of minimizers (§8), the Hessian at the pole configuration (§9), and the symmetry breaking at each degeneracy (`frozen/equatorial-pair-symmetry-breaking.md` §2). The programs for `frozen/equatorial-pair-symmetry-breaking.md` §3 are in `frozen/secondary-mixed-tilt/` and are described there.

| file | role |
|---|---|
| `crossing/check_two_band_points.py` | $Δ_{\mathrm{P}}$ on intervals of $s$, its derivative on $[\frac{9}{10}, \frac{91}{100}]$, the bracket of the zero, and the cap-edge bound |
| `crossing/check_two_band_comparison.py` | value and supporting hyperplane at the two anchors, $s = \frac{389}{500}$ and $\frac{779}{1000}$ |
| `crossing/check_two_band_ordering_fixed.py` | derivative bounds of §5, the comparison on $[\frac{31}{50}, \frac{389}{500}]$, and the pole configuration against Mercator from $s = \frac{4}{5}$ on |
| `crossing/check_two_band_ordering.py` | the same without the intersection of an enclosure with $[0, 1]$; stops in its fourth part with an `AssertionError`; kept without repair |
| `crossing/certify_equatorial_ring_ordering.py`, `crossing/check_equatorial_ring_ordering.py` | the pole configuration against the two-ring family, in the parts `below`, `above`, `tail`, `bracket`, `derivative`; reads `transverse-certificate.json` |
| `crossing/check_two_band_stability.py` | enclosure of the minimizer on $[\frac{389}{500}, \frac{779}{1000}]$ and lower bounds of the Hessian blocks outside the family |
| `crossing/check_equatorial_transverse_roots.py` | Krawczyk enclosures of the branch of minimizers and the signs of the two determinants or their derivatives, in the regions `low`, `left`, `rootL`, `rootT1`, `points`, `pole_end`, `middle`, `rootT2`, `right1`, `right2`, `right3` |
| `crossing/check_equatorial_pole_and_refined.py` | bounds for the Hessian at the pole configuration on $[\frac{9}{10}, 1)$ and the signs at the ends of the three brackets |
| `crossing/check_s1_bifurcation.py`, `crossing/check_s2_bifurcation.py`, `crossing/check_equatorial_bifurcation.py` | for the first, second and third degeneracy: its bracket and the enclosures of the fourth-order coefficient, of the correction from the family and of the transversality; the last two have the parts `endpoints` and `quartic`. The opening comment of `check_s2_bifurcation.py` names the third degeneracy; the program treats the second |
| `crossing/explore_equatorial_bifurcation.py`, `crossing/crosscheck_local_quartic.py`, `crossing/check_general_directions.py`, `crossing/occupancy_symmetry_branch_stable.py` | floating point, from the general variance: the fourth-order coefficient at the third degeneracy; the same at the first two, with the eigenvalues on the branches; the seven fourth-order terms in eight directions; the evaluation of the variance that the last two import; need SciPy |
| `crossing/equatorial-*.json` | coverage and margins written by the three programs above |
| `crossing/explore_two_band_points.py`, `crossing/two_band_hessian.py` | floating-point evaluation and minimization, used for anchors only, and the Hessian entries in floating point; need SciPy |
| `crossing/check_equatorial_pair.py`, `crossing/check_equatorial_pair_ordering.py` | checkers written separately on mpmath interval arithmetic for §4, §5 and §6 up to $s = \frac{997}{1000}$; each takes the number of processes as an argument |
| `crossing/result_equatorial_pair.txt`, `crossing/result_equatorial_pair_ordering.txt` | outputs of the two checkers, runs of 2026-12-05 with mpmath 1.3.0 |

    uv run --locked python crossing/check_two_band_points.py
    uv run --locked python crossing/check_two_band_comparison.py
    uv run --locked python crossing/check_two_band_ordering_fixed.py
    uv run --locked python crossing/check_two_band_stability.py
    uv run --locked python crossing/certify_equatorial_ring_ordering.py below
    uv run --locked python crossing/certify_equatorial_ring_ordering.py above
    uv run --locked python crossing/certify_equatorial_ring_ordering.py tail
    uv run --locked python crossing/certify_equatorial_ring_ordering.py bracket
    uv run --locked python crossing/certify_equatorial_ring_ordering.py derivative
    uv run --locked python crossing/check_equatorial_transverse_roots.py low left rootL rootT1 points pole_end middle rootT2 right1 right2 right3
    uv run --locked python crossing/check_equatorial_pole_and_refined.py
    uv run --locked python crossing/check_s1_bifurcation.py
    uv run --locked python crossing/check_s2_bifurcation.py
    uv run --locked python crossing/check_equatorial_bifurcation.py --part endpoints
    uv run --locked python crossing/check_equatorial_bifurcation.py --part quartic
    uv run --locked python crossing/check_equatorial_pair.py 2
    uv run --locked python crossing/check_equatorial_pair_ordering.py 2

The programs other than the last two import one another and `check_four_point_competitor.py`; each takes under a minute. The two checkers take about 5 min and 4 min. Not covered by a second program: the range above $s = \frac{997}{1000}$ and the signs of `equatorial-pair-family.md` §8 and §9 and of `frozen/equatorial-pair-symmetry-breaking.md` §2, which `numerics/conformal/checks/occupancy_equatorial_pair_check.py` compares with central differences and with a descent below the third degeneracy, and `numerics/conformal/checks/occupancy_symmetry_breaking_check.py` with the constants and the stationary points near the three degeneracies. The convexity, the criterion at the pole configuration, the supporting-hyperplane bound, the Hessian entries, the fourth-order terms and the reduction at the three degeneracies are proved in the two notes.

`check_equatorial_transverse_roots.py` and `check_equatorial_pole_and_refined.py` rewrite the eleven files `crossing/equatorial-transverse-*.json` and `crossing/equatorial-pole-and-refined.json`. The margins in these files are ends of enclosures around a point that SciPy proposes in binary64, and the last digits of that point depend on the kernel that OpenBLAS selects for the processor. Each run verifies the enclosures that it writes, so a rerun has to print `PASS` for each region of the first program and `ALL PASS` for the second, and it need not reproduce the digits of these twelve files. Runs of 2026-12-19 with NumPy 2.5.3 and SciPy 1.18.1: with the SkylakeX kernel 681 of the 1220 numbers of the twelve files differ from the stored ones, by at most 4.012e-12 in relative size and without a change of sign; with the Haswell kernel (`OPENBLAS_CORETYPE=Haswell`) the twelve files are reproduced byte for byte. The five files `crossing/equatorial-ring-ordering-*.json` are reproduced byte for byte with either kernel.

## Fleet optimum note

`fleet-optimum/` holds the programs for `fleet-optimum.md` §5 and §6, the two theorems on the twelve orbits of `fleet_2026-12-07.json`, which is copied there. They work in ball arithmetic at 104 bits (Arb, through python-flint).

| file | content |
|---|---|
| `fleet-optimum/orbits.py` | the variance of a member of $M(α, β)$ for one orbit with its gradient and Hessian in eight coordinates, at a point or over a box; the quadrature with its error bound |
| `fleet-optimum/check_fleet.py` | the contraction for the stationary point of $F_{\mathrm{mean}}$ and the pivots of its Hessian; the contraction for the member with two equal largest variances, the gaps to the ten other orbits, the pivots within the family and the two second derivatives along the curve |
| `fleet-optimum/certificate.log` | its recorded output |
| `fleet-optimum/floating.py`, `fleet-optimum/floating.log` | binary64: eigenvalues of the Hessian of $F_{\mathrm{mean}}$ by differences and $F_{\max}$ along the curve; needs NumPy and SciPy |

    cd fleet-optimum && uv run --locked python check_fleet.py && uv run --locked python floating.py

`check_fleet.py` must end with `PASS`. Run of 2026-12-07 with Python 3.13.18, python-flint 0.9.0, NumPy 2.5.3, SciPy 1.18.1: 8 s, output identical to `certificate.log` apart from the version and time lines; `floating.py` reproduces `floating.log`. No second enclosure exists; `numerics/conformal/checks/occupancy_fleet_optimum_check.py` compares the values with central differences of a separately written evaluation.

## Mercator limit and identification notes

`attainment-gap/` holds the programs for the theorems of `mercator-limit.md` §4 to §6 and `identification.md` §2. They work in ball arithmetic (Arb, through python-flint), at 88 bits for `identification.md` §2 and at 96 bits with integer arithmetic for `mercator-limit.md` §4, §5 and §6.

`crosscheck_four_band_077.py`, `check_three_band_779.py`, the four `check_two_cap_*` programs from `check_two_cap_three_modes.py` on, `convexity_cap_coefficients.py` and `derived.py` are not yet reviewed by a second person.

| file | content |
|---|---|
| `attainment-gap/anchors.csv` | the 516 slabs of $s$, in millionths, and for each the anchor $(t_k, θ_k)$ as two integers over $2^{32}$ |
| `attainment-gap/check.py` | for `identification.md` §2, for each slab: the positions of the cone points of the box against the band, the gradient within the family at the anchor, the Hessian over the box, the contraction and the seven pivots of the Hessian less $\frac{1}{1024}$ |
| `attainment-gap/certificate.log` | its recorded output, one line for each slab |
| `attainment-gap/check_one_cap.py` | for `mercator-limit.md` §5: on ten slabs of $s$, a lower bound of the five-mode projection bound on every box of the three band ordinates and the two longitude differences, less an upper bound of the variance of Mercator |
| `attainment-gap/certificate_one_cap.log` | its recorded output, one line for each slab |
| `attainment-gap/crosscheck_one_cap.py`, `attainment-gap/crosscheck_one_cap.log` | binary64: the bound and its identities at four configurations; needs NumPy and SciPy |
| `attainment-gap/check_two_band_gap.py` | for `mercator-limit.md` §4: on 45 slabs of $s$, by bisection of the two band ordinates, a lower bound of the bound through one cone point for all longitude differences, or of the 24-mode projection bound on 256 cells of the longitude difference, less an upper bound of the variance of Mercator |
| `attainment-gap/check_two_band_gap.log` | its recorded output, one line for each slab |
| `attainment-gap/diagnostic_two_band_gap.py`, `attainment-gap/diagnostic_two_band_gap.log` | binary64: the two bounds at three points; needs NumPy and SciPy |
| `attainment-gap/check_four_band_gap.py`, `attainment-gap/four_band_angles.c` | for `mercator-limit.md` §6: on five slabs of $s$, by bisection of the ordered band ordinates, a lower bound of the variance truncated to four modes for all longitudes, from the exact minimum over a grid of $48^3$ longitudes, found by the C routine, less an allowance for the interpolation; the program compiles the C source with `cc` at each run |
| `attainment-gap/check_four_band_gap.log` | its recorded output |
| `attainment-gap/crosscheck_four_band_gap.py`, `attainment-gap/crosscheck_four_band_gap.log` | binary64: the truncation and the full variance at four configurations, and the C routine against an enumeration in Python; needs NumPy, SciPy and `cc` |
| `attainment-gap/check_two_band_071.py`, `attainment-gap/check_three_band_071.py`, `attainment-gap/check_four_band_071.py`, each with its `.log` | for `mercator-limit.md` §4, §5 and §6 on $[\frac{7}{10}, \frac{71}{100}]$: the three programs above with other slabs and resolutions |
| `attainment-gap/check_mercator_071.py` | runs the three in turn and encloses the sines of the twelve inclinations of `fleet-optimum.md` §5 against $\frac{7}{10}$ and $\frac{71}{100}$ |
| `attainment-gap/diagnostic_mercator_071.py`, `attainment-gap/diagnostic_mercator_071.log` | binary64: the three bounds at one configuration of each class at $s = 0.71$; needs NumPy and SciPy |
| `attainment-gap/check_two_cap_consistency_072.py`, `attainment-gap/check_two_cap_consistency_072.log` | for §3 on $[\frac{71}{100}, \frac{18}{25}]$: the bound that couples the cap coefficients of the first two modes, on five slabs |
| `attainment-gap/diagnostic_two_cap_consistency_072.py`, `attainment-gap/diagnostic_two_cap_consistency_072.log` | binary64: that bound at three configurations; needs NumPy and SciPy |
| `attainment-gap/check_two_cap_077.py`, `attainment-gap/two_cap_077_cover.cpp`, `attainment-gap/check_two_cap_077.log` | for §3 on $[\frac{18}{25}, \frac{77}{100}]$: the two bounds at the vertices of a cover of the band phases at 26 anchors of $s$, with the interpolation allowances; the driver compiles the C++ source with `c++` at each run |
| `attainment-gap/diagnostic_two_cap_077.py`, `attainment-gap/diagnostic_two_cap_077.log` | binary64: the bounds at five configurations; needs NumPy and SciPy |
| `attainment-gap/check_three_band_077.py`, `attainment-gap/three_band_077_cover.cpp`, `attainment-gap/check_three_band_077.log` | for §4 on $[\frac{18}{25}, \frac{77}{100}]$: the projection bound with 20 modes at the vertices of a cover of the three band phases at 16 anchors of $s$, for all pairs of angles, with the interpolation allowances; the driver compiles the C++ source with `c++` at each run |
| `attainment-gap/diagnostic_three_band_077.py`, `attainment-gap/diagnostic_three_band_077.log` | binary64: the bound and the finite sum at four configurations and their mirror images; needs NumPy and SciPy |
| `attainment-gap/check_three_band_779.py`, `attainment-gap/check_three_band_779.log` | for §4 on $[\frac{77}{100}, \frac{779}{1000}]$: the enclosure of `check_three_band_077.py` at eleven anchors, with the margin $2^{-12}$ and the constants 32 and 860 of the second derivatives; compiles a copy of `three_band_077_cover.cpp` with three expressions replaced. |
| `attainment-gap/check_two_cap_three_modes.py`, `attainment-gap/two_cap_three_modes_fragment.cpp`, `attainment-gap/check_two_cap_three_modes.log` | for §3 on $[\frac{77}{100}, \frac{311}{400}]$: the enclosure of `check_two_cap_077.py` at 16 anchors, on a copy of `two_cap_077_cover.cpp` with nine replacements: 40 modes, 2048 cells of the longitude difference, the margin $2^{-15}$, the constants 49 and 740, and the fragment, a lower bound of the term that couples the cap coefficients of the first three modes, by a search over the unit disk in binary64 with an a priori bound of the rounding. Its `main()` takes the anchors, the margin, the rounds of the coupling of the two caps and a hole, for the two drivers below |
| `attainment-gap/check_two_cap_gram.py`, `attainment-gap/check_two_cap_gram.log` | for §3 on $[\frac{311}{400}, \frac{973}{1250}]$: the same at ten anchors with the margin $2^{-18}$ and one round of the coupling of the two caps, which uses the Gram matrix of the two cap functions |
| `attainment-gap/check_two_cap_hole.py`, `attainment-gap/check_two_cap_hole.log` | for §6 on $[\frac{973}{1250}, \frac{779}{1000}]$: the same at seven anchors with a hole around the band points of the minimizer of the equatorial-pair family: band phases within $\frac{π}{32}$ of the equator and longitude differences in $[\frac{21π}{32}, \frac{24π}{32}]$ |
| `attainment-gap/convexity_cap_coefficients.py`, `attainment-gap/convexity_cap_coefficients.log` | for §6: the constants of the lemma on the convexity of the variance in the cap coefficients, in ball arithmetic at 80 bits; the lower bound 0.006072 of the second derivative |
| `attainment-gap/check_two_cap_local.py`, `attainment-gap/check_two_cap_local.log` | for §6 on $[\frac{311}{400}, \frac{779}{1000}]$: on 9249 boxes of the band coordinates, the minimizing cap coefficients by the Krawczyk operator and the three pivots of the Schur complement that is the Hessian of the minimum over the cap points; imports `hessian()` of `check.py` for the block of the band coordinates; ball arithmetic at 88 bits, with a proposal in floating point (NumPy, SciPy) |
| `attainment-gap/derived.py` | shared by drivers that run another program of the directory with other parameters: replacement of expressions that must occur a stated number of times, compilation of the changed copy, the version lines |
| `attainment-gap/check_three_band_072.py`, `attainment-gap/check_four_band_072.py`, each with its `.log` | for §4 and §5 on $[\frac{71}{100}, \frac{18}{25}]$: `check_three_band_071.py` with ten slabs and 96 cells for an ordinate, and `check_four_band_071.py` with the slab of this range; each imports the program named, leaves it as it is, and supplies the slabs and the number of cells |
| `attainment-gap/check_four_band_077.py`, `attainment-gap/check_four_band_077.log` | for §5 on $[\frac{18}{25}, \frac{77}{100}]$: `check_four_band_072.py` with 19 slabs of width $\frac{1}{200}$, $\frac{1}{500}$ and $\frac{1}{1000}$, the cover starting at 16 cells for an ordinate and refined to 256; it imports the loop of `check_four_band_072.py` |
| `attainment-gap/crosscheck_four_band_077.py`, `attainment-gap/crosscheck_four_band_077.cpp`, `attainment-gap/crosscheck_four_band_077.log` | the enclosure for §5 on $[\frac{77}{100}, \frac{779}{1000}]$ and a second one on $[\frac{18}{25}, \frac{77}{100}]$, sharing nothing with the programs above: tables of fifteen anchors by rigorous integration in ball arithmetic, a lower bound at the vertices of a cover of the four phases for all longitudes, and the interpolation by the second derivatives of the finite sum; the driver compiles the C++ source with `c++` at each run |
| `attainment-gap/crosscheck.py`, `attainment-gap/crosscheck.log` | binary64: second differences against the enclosure at three configurations off the family; needs NumPy and SciPy |

The value `least_pivot` in `check_two_cap_local.log` depends on the kernel that OpenBLAS selects for the processor: the centre of each Krawczyk box is a proposal that SciPy computes in binary64, and the enclosure of the pivots is taken around it. The stored log has `least_pivot=[9.88278e-6 +/- 3.21e-12]`. A run of 2026-12-19 with the SkylakeX kernel has `least_pivot=[9.78227e-6 +/- 3.29e-12]`, with the same 9249 boxes and 18498 evaluations. The piece of $θ$ that holds the least pivot (`theta_piece=13`), run alone on the same day, gives `[9.78227e-6 +/- 3.29e-12]` with the SkylakeX kernel and `[9.88278e-6 +/- 3.21e-12]` with the Haswell kernel (`OPENBLAS_CORETYPE=Haswell`). Each value is a lower bound of the pivots on the boxes of its run. The run has to end with `PASS`, which needs every pivot positive, and it need not reproduce the digits of `least_pivot`.

    cd attainment-gap && uv run --locked python check.py && uv run --locked python crosscheck.py && uv run --locked python check_one_cap.py && uv run --locked python crosscheck_one_cap.py && uv run --locked python check_two_band_gap.py && uv run --locked python diagnostic_two_band_gap.py && uv run --locked python check_four_band_gap.py && uv run --locked python crosscheck_four_band_gap.py && uv run --locked python check_mercator_071.py && uv run --locked python diagnostic_mercator_071.py && uv run --locked python check_two_cap_consistency_072.py && uv run --locked python check_two_cap_077.py && uv run --locked python diagnostic_two_cap_077.py && uv run --locked python check_three_band_077.py && uv run --locked python diagnostic_three_band_077.py && uv run --locked python check_three_band_072.py && uv run --locked python check_four_band_072.py && uv run --locked python check_four_band_077.py && uv run --locked python crosscheck_four_band_077.py

`check.py` must end with `PASS`. Run of 2026-12-08 with Python 3.13.18, python-flint 0.9.0, NumPy 2.5.3, SciPy 1.18.1: 10 s, output identical to `certificate.log` apart from the version and time lines; `crosscheck.py` passes, with one residual of 2.2e-11, as in its log. `check_one_cap.py` must end with `PASS` as well: 28 s in the same environment, output identical to `certificate_one_cap.log` apart from the version and time lines. `check_two_band_gap.py` must end with `PASS`: 22 s, output identical to its log apart from those lines. `check_four_band_gap.py` must end with `PASS`: 6 s with GCC 13.3.0, output identical to its log apart from the version, compiler and time lines. `check_mercator_071.py` must end with `PASS`: 96 s, every line of the three logs reproduced apart from those lines. `check_two_cap_consistency_072.py`, `check_three_band_072.py` and `check_four_band_072.py` must each end with `PASS`: 5 s, 223 s and 4 s. `check_four_band_077.py` must end with `PASS`: 350 s on 2026-12-09. `check_three_band_072.py`, `check_four_band_072.py` and `check_four_band_077.py` declare their dependencies in the file and run with `uv run`. `crosscheck_four_band_077.py` must end with `PASS`: 884 s on two cores on 2026-12-09, with GCC 13.3.0. It declares its dependency in the file, so `uv run crosscheck_four_band_077.py` runs it with python-flint 0.9.0 in an environment of its own; anchors given as arguments, as in `uv run crosscheck_four_band_077.py 720 779`, restrict the run to those covers. `check_two_cap_077.py` must end with `PASS`: 17 s with GCC 13.3.0, output identical to its log apart from the version and time lines. `check_three_band_077.py` must end with `PASS`: 38 s, output identical to its log apart from those lines. `check_three_band_779.py` must end with `PASS`: 17 s on 2026-12-10, with GCC 13.3.0; it declares its dependencies in the file for `uv run`. `check_two_cap_three_modes.py` must end with `PASS`: 424 s on two cores on 2026-12-10, with GCC 13.3.0; `check_two_cap_gram.py` 2873 s and `check_two_cap_hole.py` 2044 s on two cores; `convexity_cap_coefficients.py` 1 s and `check_two_cap_local.py` 1580 s on one. All declare their dependencies in the file for `uv run`. No second enclosure exists for any of the four; `numerics/conformal/checks/occupancy_gap_neighbourhood_check.py` and `numerics/conformal/checks/occupancy_gap_three_band_check.py` `numerics/conformal/checks/occupancy_gap_two_band_check.py`, `numerics/conformal/checks/occupancy_gap_four_band_check.py` `numerics/conformal/checks/occupancy_gap_mode_consistency_check.py` , `numerics/conformal/checks/occupancy_gap_two_cap_077_check.py` and `numerics/conformal/checks/occupancy_gap_three_band_077_check.py` compare with separately written evaluations.

**The constants of the lemmas, by solver.** Eight SMT files state the algebraic steps of the lemmas of `mercator-limit.md` §4, §5 and §6 as implications between polynomial inequalities, with the conventions of the files above: $T = \operatorname{artanh}(s \sin U)$ enters through `g` $= \sin U$, `u` $= 1 - s^2$ and `r` $= \sqrt{u}$, and $π$ through `ip` $= 1/π$ with $3.14 < π < 3.15$. Run of 2026-12-19 with Z3 5.4.2: every case `unsat`, each file under 1 s.

| step | artifact | statement checked | status |
|---|---|---|---|
| `mercator-limit.md` §4, bounds on $T$ for $\frac{18}{25} ≤ s ≤ \frac{77}{100}$ | `smt/attainment_track.smt2` | $\lvert \partial_U T \rvert ≤ \frac{1}{2 \sqrt{1 - s^2}} < 1$; $\lvert \partial_U^2 T \rvert ≤ \frac{s}{1 - s^2} + \frac{2 s^3}{(1 - s^2)^2} < 8$; $\lvert \partial_s T \rvert ≤ \frac{1}{1 - s^2} < 2.5$; $\lvert \partial_s^2 T \rvert ≤ \frac{2s}{(1 - s^2)^2} < 10$; the two Lipschitz constants below 6 and 100 | unsat |
| `mercator-limit.md` §4, constants 120 and 1100 | `smt/attainment_two_cap.smt2` | the mode $n$ as $\frac{5}{4} + \frac{8}{n} + \frac{2}{π n}$; $\sum_{n ≤ 40} \frac{1}{n} < 4.3$; the sums 88, 18, 760 and 266; the bounds 3 and 86 from $x e^{-x} ≤ \frac{1}{2}$ and $x^2 e^{-x} ≤ 1$; $\lvert \partial_s f_2 \rvert ≤ 5$, $\lvert \partial_s^2 f_2 \rvert < 27$ | unsat |
| `mode-bounds.md` §4, coupling lemma | `smt/attainment_coupling.smt2` | $\lvert a^2 - w^2 \rvert ≤ (\mathsf{R} + \lvert a \rvert)\,\lvert w - a \rvert$ for $\lvert w \rvert ≤ \mathsf{R}$, in real and imaginary parts; the Cauchy–Schwarz step; the resulting lower bound of $\mathsf{q}_1 x^2 + \mathsf{q}_2 y^2$ | unsat, unsat, unsat |
| `mercator-limit.md` §5, constants 80 and 1200 | `smt/attainment_three_band.smt2` | $\sum_{n ≤ 20} \frac{1}{n} < 3.6$; the sums 57 and 370; $\lvert f_3 \rvert < 2$ from $\lvert T \rvert ≤ 1.03$ and $0 ≤ \ln\cosh T ≤ \frac{1}{2}$; $\lvert \partial_s f_3 \rvert < 7$, $\lvert \partial_s^2 f_3 \rvert < 34$ | unsat |
| `mercator-limit.md` §4, constants 49 and 740 for $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ | `smt/attainment_two_cap_779.smt2` | the bounds on $T$ as in the row below; the sums 47.2, 616 and 117; $\lvert \partial_s f_2 \rvert < 4.6$, $\lvert \partial_s^2 f_2 \rvert < 24.5$ with $\lvert \tanh T \rvert ≤ s$ | unsat, unsat |
| `mercator-limit.md` §5, constants 32 and 860 for $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ | `smt/attainment_three_band_779.smt2` | $\mathsf{a} < 0.7975$, $\mathsf{b} < 3.06$, $\lvert \partial_s T \rvert < 2.55$, $\lvert \partial_s^2 T \rvert < 10.1$, the Lipschitz constants; the sums 28.8, 607 and 249; $\lvert \partial_s f_3 \rvert < 6.5$, $\lvert \partial_s^2 f_3 \rvert < 32.1$ with $\lvert \tanh T \rvert ≤ s$ | unsat, unsat |
| `mercator-limit.md` §6, constants 13 and 820 for $s ≤ \frac{77}{100}$ | `smt/attainment_four_band.smt2` | $\mathsf{a} < 0.7837$; $0 < 2s^2 - 1 < s^2$ and $\lvert \partial_U^2 T \rvert ≤ \mathsf{b} < 2.76$; the derivatives of $\ln\cosh T$ in $s$ below 1.9 and 14; from the bounds on $\mathsf{a}$ and $\mathsf{b}$, every partial sum of the proof | unsat, unsat |
| `mercator-limit.md` §6, constants 14 and 830 for $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ | `smt/attainment_four_band_779.smt2` | the same with $\mathsf{a} < 0.7975$, $\mathsf{b} < 3.06$; $\lvert \partial_s T \rvert < 2.55$, $\lvert \partial_s^2 T \rvert < 10.1$; the Lipschitz constants below 5.25 and 46.7 | unsat, unsat |

`attainment_inputs.py` checks the inputs of these files that contain derivatives or transcendental functions, 27 checks, all holding on 2026-12-10 with sympy 1.14.0 and python-flint 0.9.0. As identities in sympy: the closed forms of the four derivatives of $T$; $\partial_s T = \frac{\sinh 2T}{2s}$ and $\partial_s^2 T = \frac{2 \sinh^3 T \cosh T}{s^2}$; their derivatives in $T$ and the values of these at $T = \operatorname{artanh} s$, which are the two Lipschitz constants; $\ln\cosh\operatorname{artanh} s = -\frac{1}{2} \ln(1 - s^2)$; the derivatives of $x e^{-x}$ and $x^2 e^{-x}$, which vanish at 1 and 2. As enclosures in Arb at 128 bits: $\operatorname{artanh} \frac{77}{100} < 1.03$; the length $2 \operatorname{artanh} s - \frac{1}{2} \ln(1 - s^2)$ of the range of $f$, below 2.6 at $\frac{77}{100}$ and below 2.56 at $\frac{779}{1000}$; $e^{-1} < \frac{1}{2}$ and $4 e^{-2} < 1$; $3.14 < π < 3.15$; the sums over the modes. Proved in the note and not checked by a program: that the largest values over the range of $s$ and of $T$ are at the upper ends; the passage from the bounds on the derivatives of $r_j^n$ and $f$ to those of the norms and the variance, with the jump at $U = U_j$; the convexity of $s \mapsto \mathcal{V}_s(A_{\mathrm{M}})$.

### The minimizers at $s = \frac{23}{25}$

The global identification in `minimizers-at-23-25.md` §2.1 at $s=23/25$ uses either of the two checks of statement 3, the two exterior covers and the interior comparison. The five statements of §2 include additional reference and local Hessian tests. The table lists the programs and logs of 2026-12-11 in `minimizer-identity-920/`. The persistence result in `minimizers-at-23-25.md` §2.3 follows analytically from the inequalities at $23/25$. It uses the positive surplus in the cap estimate and the normalized pair bound. It needs neither an interval computation in $s$ nor the separate local Hessian test.

| file | role |
|---|---|
| `identity_reference_920.py` | statement 1: the variance of the pole–triangle member with $ξ = \frac{3677}{10000}$ below $E_{\mathrm{ref}} = 0.0270943$; Arb at 128 bits |
| `identity_reference_neighbours_920.py` | for statement 5: the same variance at $ξ$ = 0.3660 and 0.3694, larger than at 0.3677; a driver on the program above |
| `identity_four_band_920.py` | statement 2: driver on `attainment-gap/crosscheck_four_band_077.py` and `.cpp`, unchanged; about 5 min |
| `identity_two_cap_920.py` | statement 3: driver on `attainment-gap/check_two_cap_077.py` and a copy of `two_cap_077_cover.cpp` with one replacement |
| `identity_three_band_920.py` | restricted scan for statement 4, kept as a comparison (see "The labelled scan" below), driver on `attainment-gap/check_three_band_077.py` and a copy of `three_band_077_cover.cpp` with eight replacements; the six numbers of the hole are optional arguments |
| `identity_local_920.py`, `identity_hessian3.py` | statement 5: the Hessian in seven coordinates enclosed on a box, positive definite; Arb at 88 bits |
| `controls/` | nine programs of negative controls and ten logs, the tenth from the driver for three band points run without a hole, as `identity_three_band_920.py 1 0 39 46 82 89`: a control that must fail has a configuration of the class, or a violated requirement, that no correct program can pass |

    uv run --locked python minimizer-identity-920/identity_reference_920.py

and likewise for the others. They need python-flint, NumPy and a C++17 compiler as `c++`. The floating-point companion is `numerics/conformal/checks/occupancy_identity_920_check.py`. The bounds behind the tail of the cap coefficient in `identity_local_920.py` are the lemma of `mode-bounds.md` §7, checked numerically by `numerics/conformal/checks/occupancy_cap_coefficient_tail_check.py`.

**Two band points and one point in each cap.** The independent checker `two-cap/certify_projection.py` proves a lower bound of $0.029$ at $s=23/25$ and shows why three projected modes cannot suffice. It uses Arb and Acb for the track moments and the five Bernstein coefficients per vertex. It reads no tables or code from `attainment-gap/`. See `two-cap-projection.md` §5 for the logs and the separate QR diagnostic.

**Interior pair comparison.** The checker `pair-curvature/certify_curvature.py` gives a second proof of (3) by real ball enclosures of integrals of second derivatives. It is independent of the expansion in `interior/`. The stationary bracket, reference value and cap bound still use `interior/`. See `minimizers-at-23-25.md` §3.7 and §4.1.

**The labelled scan.** The restricted mesh of `identity_three_band_920.py` extends slightly beyond the stated decimal rectangle and can relabel the first phase at a corner. `labelled_three_band_920.py` adapts that driver in memory to keep the labels and to use a strictly smaller exception. It supplies a second check of statement 4 at $s=23/25$. The principal proof in `three-band/` builds separate tables and uses a different cover. See `minimizers-at-23-25.md` §3 for the two meshes and the phase bound.

**Replay of the global comparison.** From the archive root use the locked Python 3.13 environment with assertions enabled on a little-endian system. The C++17 compiler must support signed 128-bit integers and be available as both g++ and c++. Each of the five subdirectories contains its own checksums, source files and recorded output. The last command is the additional labelled scan.

```sh
set -e
cd formalization/minimizer-identity-920
uv run --locked python identity_two_cap_920.py
(cd two-cap && sha256sum -c SHA256SUMS.txt && uv run --locked python certify_projection.py)
(cd four-band && sha256sum -c SHA256SUMS.txt && uv run --locked python certify_four_band.py)
(cd three-band && sha256sum -c SHA256SUMS.txt && uv run --locked python certify.py && uv run --locked python certify.py --lo 0.91995 --hi 0.92005)
(cd pair-curvature && sha256sum -c SHA256SUMS.txt && uv run --locked python certify_curvature.py)
(cd interior && sha256sum -c SHA256SUMS.txt && uv run --locked python check_pole_triangle_920.py)
uv run --locked python labelled_three_band_920.py
```

The proofs and the evaluation records are in `minimizers-at-23-25.md` §3.1 to §3.7, `two-cap-projection.md` §4 and §5, `three-band-exterior.md` §6 to §11 and `four-band-exclusion.md` §6 to §11. Each record gives a separate floating-point diagnostic. The recorded diagnostic runs used NumPy 2.5.3 and SciPy 1.18.1, the versions that the archive pins. Last digits in the diagnostics can vary. Only the three-band exterior and four-band covers give bounds on the surrounding interval.

## Statements checked in Lean

`lean/PolynomialInequalities.lean` proves 21 polynomial inequalities for an arbitrary linearly ordered field, so in particular for the reals; the proofs are checked by the kernel of Lean and use the axioms `propext`, `Classical.choice` and `Quot.sound` only. Sixteen theorems have the premises and conclusion of the cases of the 14 SMT files of the other notes and carry their names, with `b3` and `b4` as `b3_low`, `b3_high`, `b4_low`, `b4_high` for the two phase regions; where $π$ occurs it is a variable `p` with the same bracket. `lean/result.txt` is the output of the run of 2026-12-19 of `lean/check.sh` on the ten files of `lean/`.

| theorem | statement | step of the notes | other check |
|---|---|---|---|
| `triangle3` | $\sum c_{jl} ≥ -\frac{3}{2}$ for three unit vectors | `configuration-theory.md` §2 | `smt/triangle3.smt2` |
| `frame4_trace` | trace 4 implies $\operatorname{tr} \mathbf{M}^2 ≥ 8$ | `configuration-theory.md` §2 | `smt/frame4_trace.smt2` |
| `jppp` | $(1 + s)^3 > 2s^3$ on $0 < s ≤ 1$ | `configuration-theory.md` §3 | `smt/jppp.smt2` |
| `gamma_lower`, `gamma_lower_terms` | sign of the critical form of $Γ$ on $0.09 < s < 0.10$; its grouped terms | `configuration-theory.md` §6 | SMT files of the same names |
| `gamma_upper`, `gamma_upper_premises`, `gamma_upper_bound` | sign on $0.69 < s < 0.70$; the premises of the bound; the bound 2.1984 | `configuration-theory.md` §6 | SMT files of the same names |
| `antipodal` | the antipodal mixed derivative is at least $(p - w)^2 + w(1 - w)$ and positive | `occupancy-covariance-kernel.md` §9 | `smt/antipodal.smt2` |
| `b0`, `b1`, `b2` | $B_0 < 0$, $B_1 < 0$, $B_2 < 0$ | `kernel-diagonal.md` §7 | SMT files of the same names |
| `b3_low`, `b3_high` | $B_3 / v < 0$ on $ω ≤ π/4$ and on $ω ≥ π/4$ | `kernel-diagonal.md` §7 | `smt/b3.smt2` |
| `b4_low`, `b4_high` | $2 B_4 / v^3 < 0$ on $ω ≤ π/4$ and on $ω ≥ π/4$ | `kernel-diagonal.md` §7 | `smt/b4.smt2` |
| `cubic_pos`, `cross_term` | $x^3 + 13x^2 - 7x + 1 > 0$ and $10x(1 - x) ≤ (1 + x)^3$ for $x ≥ 0$ | `two-ring-family.md` §7 | proof in the note |
| `ordinate_slope` | $(1 - c)(1 - s^2(1 + c)) ≥ 0$ for $c ≤ 1$, $s^2 ≤ \frac{1}{2}$ | `two-ring-family.md` §6 | proof in the note |
| `v_lower` | $R^2 y (1 - s^4) ≤ s^2 y (1 - R^2 y^2)$ for $0 ≤ R, y ≤ s < 1$ | `two-ring-family.md` §6 | proof in the note |
| `mode_sum` | $2(1 + x) + x^2 ≥ 1$ | `classification.md` §4 | proof in the note |

Every SMT file thus has a Lean counterpart, and the SMT files stay in use beside the Lean file. `b3_high` is split at $v = \frac{1}{2}$ into two auxiliary theorems; near $ω = \frac{π}{2}$, where the inequality degenerates, its proof uses $m ≥ 1 - v$ and $1 - \frac{3}{5} v^2 ≤ u ≤ 1 - \frac{1}{2} v^2$.

`lean/PowerSums.lean` proves the lemma on power sums of `classification.md` §2 in the algebraic form that the bound $B_0$ takes with $\frac{69}{100}$ in the place of $\ln 2$. For four elements $u_1, \dots, u_4$ of a commutative ring with an absolute value $\lvert\cdot\rvert$ into a linearly ordered field such that $\lvert 2 \rvert = 2$ and $\lvert 3 \rvert = 3$, power sums $\mathcal{A}_n$, and $0 < ρ ≤ \lvert u_1 \rvert$:

$$\Big(\lvert \mathcal{A}_1 \rvert^2 + \frac{\lvert \mathcal{A}_2 \rvert^2}{4} + \frac{\lvert \mathcal{A}_3 \rvert^2}{9} + \frac{\lvert \mathcal{A}_4 \rvert^2}{16}\Big) \big(ρ^{-2} + ρ^{-4} + ρ^{-6} + ρ^{-8}\big) ≥ \Big(\frac{69}{100}\Big)^2.$$

| theorem | statement |
|---|---|
| `exp_coefficients` | for $b_n ≥ 0$ the sum of the coefficients of degree 1 to 4 of $\exp(\sum_{n ≤ 4} b_n z^n / n)$ is at most $y + \frac{y^2}{2} + \frac{y^3}{6} + \frac{y^4}{24}$, $y = \sum_n b_n / n$; the difference is a polynomial with 58 positive coefficients |
| `exp_truncated` | $y ≥ 0$ and $y + \frac{y^2}{2} + \frac{y^3}{6} + \frac{y^4}{24} ≥ 1$ imply $y ≥ \frac{69}{100}$ |
| `power_sum_core` | the same conclusion from the recurrences of Newton for bounds of the elementary symmetric functions |
| `power_sum_linear` | $\sum_{n ≤ 4} \lvert \mathcal{A}_n \rvert\,\lvert u_1 \rvert^{-n} / n ≥ \frac{69}{100}$ for $u_1 ≠ 0$: Newton's identities, and $u_1$ as a root of the polynomial with the elementary symmetric functions as coefficients |
| `power_sum` | the displayed inequality, by the Cauchy–Schwarz inequality for four terms and monotonicity in $ρ$ |

The truncation of the exponential series replaces the logarithm of the proof in the note: the root of $y + \frac{y^2}{2} + \frac{y^3}{6} + \frac{y^4}{24} = 1$ lies above $\frac{69}{100}$. The modulus of complex numbers is such an absolute value; the file does not instantiate it. The statement of the note with $\ln 2$ and the full series, and the lemma with the nonnegative test function, are outside the file.

`PolynomialInequalities.lean` imports four tactic modules of Mathlib (`Linarith`, `NormNum.Basic`, `Ring`, `Positivity.Basic`) and `PowerSums.lean` in addition `Algebra.Order.AbsoluteValue.Basic`. Recorded run: Lean 4.37.0-rc2 with Mathlib at commit `07be4bec1b92`, 38 s and 10 s in the run of 2026-12-19. With Lean on the path, inside a checkout of Mathlib:

    lake build Mathlib.Tactic.Linarith Mathlib.Tactic.NormNum.Basic Mathlib.Tactic.Ring Mathlib.Tactic.Positivity.Basic Mathlib.Algebra.Order.AbsoluteValue.Basic
    lake env lean PolynomialInequalities.lean
    lake env lean PowerSums.lean

The first command builds 878 modules from source when no cache is available, 590 of Mathlib and 288 of its dependencies. A run succeeds when it reports no error and lists the three axioms for each theorem.

### Further Lean files

Eight further files in `lean/` were checked on 2026-12-10 with the same Lean and Mathlib; `lean/result_2026-12-10.txt` is the output. All theorems use the axioms `propext`, `Classical.choice` and `Quot.sound` only. `lean/check.sh` compiles the ten files in dependency order, writing object files so that one file can import another.

| file | statements | step of the notes |
|---|---|---|
| `lean/AttainmentConstants.lean` | eleven theorems, over an arbitrary linearly ordered field, with the premises of the cases of seven of the eight files `smt/attainment_*.smt2` and, as conclusion, the conjunction of the statements whose negations the case asserts: `attainment_track`, `attainment_two_cap`, `coupling_difference`, `coupling_cauchy`, `coupling_bound`, `attainment_three_band`, `attainment_track_779`, `attainment_three_band_779`, `attainment_four_band_track`, `attainment_four_band`, `attainment_four_band_779` | `mercator-limit.md` §4, §5, §6; for the three theorems `coupling_*`, `mode-bounds.md` §4 |
| `lean/AttainmentTwoCap779.lean` | `attainment_two_cap_779`, the second case of `smt/attainment_two_cap_779.smt2`, whose first case is that of `attainment_track_779`: the constants 49 and 740 | `mercator-limit.md` §4 |
| `lean/SmtBridge.lean`, generated by `lean/smt_bridge.py` | for each of the 30 cases of the 22 SMT files that the solver answers `unsat`, the statement $\neg(A_1 \wedge \dots \wedge A_n)$ with the assertions of the case, translated from the SMT-LIB text by the program, and its proof from the theorem of `PolynomialInequalities.lean`, `AttainmentConstants.lean` or `AttainmentTwoCap779.lean` cited for it | every SMT file |
| `lean/TilingSignatures.lean` | `signature_classification`: orders $e_j ≥ 2$ in nondecreasing order with $2 - \sum_j (1 - 1/e_j) = 0$ are 2222, 333, 244 or 236; `Q_values`, the column $Q$ of the table; `signature_gap`, `signature_gap_iff`, `p3_bound`, `dilog_third_bound`, `p2_minimum_bound`, the comparison of the p2 minimum with the bound of the other signatures, with a variable for $π$ and a variable for $\mathrm{Li_2}(\frac{1}{3})$ | `report.md` §3.2, §4 |
| `lean/FourPoints.lean` | `triangle_sum`, `square_sum`, `square_sum_sq`: $\sum c_{jl} ≥ -\frac{3}{2}$ for three and $\sum c_{jl} ≥ -2$, $\sum c_{jl}^2 ≥ 2$ for four unit vectors of the plane, each as one statement; `triangle_optimal`, `square_optimal`: the two lower bounds of the theorem from the minorants of $\mathcal{F}$ used in its proof; `weighted_pairs3`, `weighted_pairs4`, `tetrahedron_optimal`, `great_triangle_optimal`, `across_signatures3` for weighted unit vectors of space | `configuration-theory.md` §2; `report.md` §4 |
| `lean/DiagonalPolynomial.lean` | `bernstein_expansion`, the expansion as an identity modulo $u^2 + v^2 = 1$, with the cofactor printed by `lean/bernstein_cofactor.py`; `bern_neg` and `slopeNumerator_neg`: under the premises of `b0` to `b4`, with the two phase regions as a disjunction, $ζ (1 - s^2 ξ^2)^2 S_s'' < 0$ for $0 < s < 1$ | `kernel-diagonal.md` §7 |
| `lean/ConcaveCount.lean` | for $f$ continuous on $[0, b]$ with $f'' < 0$ inside, $f(0) = 0$, $f(b) < 0$ and right derivative $a$ at 0: $f < 0$ on $(0, b]$ if $a ≤ 0$; exactly one zero in $(0, b)$ if $a > 0$; a negative derivative at a zero (`concave_count`) | `kernel-diagonal.md` §7, the count |
| `lean/Diagonal.lean` | over the reals: `phasePremises_real`, the premises of `b0` to `b4` for $\sin ω$, $\cos ω$, $2ω/π$, $1/π$ with $0 < ω < \frac{π}{2}$, both phase regions; `slopeSecond_neg`, $S_s''(ω) < 0$ for the displayed formula of the note; `diagonal_count`, the count for every function with that second derivative, the value 0 at 0, a negative value at $\frac{π}{2}$ and right derivative $a$ at 0 | `kernel-diagonal.md` §7 |

The equality cases of the theorems of `configuration-theory.md` §2 and `report.md` §4, the convexity and monotonicity that give the minorants, and the realization of the four signatures by wallpaper groups are outside these files. `Diagonal.lean` does not define $S_s$: its closed form, the formula for $S_s''$, $S_s(\frac{π}{2}) < 0$ and $S_s'(0) = \frac{s}{4} κ(ι)$ are the hypotheses of `diagonal_count`.

`ConcaveCount.lean` and `Diagonal.lean` import analysis modules of Mathlib (`Analysis.Real.Pi.Bounds`, `Analysis.SpecialFunctions.Trigonometric.Bounds`, `Analysis.Convex.Deriv`, `Analysis.Convex.Slope`, `Analysis.Convex.SpecificFunctions.Deriv`, `Analysis.Calculus.Deriv.Slope`, `Topology.Order.IntermediateValue`), 2107 modules with their dependencies; the other files import tactic modules and `Algebra.Order.Ring.Abs`, `Algebra.Order.Field.Basic`, `Data.Rat.Cast.Order`. The ten files import 17 modules of Mathlib in all. `lean/lean-toolchain`, `lean/lakefile.toml` and `lean/lake-manifest.json` make the ten files one Lake library and pin the toolchain, Mathlib at the commit of the recorded results and the eight packages that Mathlib requires. In `lean/`, `lake build` fetches them and compiles the ten files; `lake exe cache get` before it fetches the compiled files of Mathlib where its cache is reachable, and without them the build compiles about 2000 modules of Mathlib from source. A run of 2026-12-28 from source ended without error and listed the 101 theorems of the two result files, each with the three axioms. `lakefile.toml` sets `allowNonModules`: the files do not use Lean's module system, and without the setting a build prints one warning for each import of a module of Mathlib; a comment there records the move to the module system as work to do. `check.sh` compiles the files one by one in a checkout of Mathlib and gives the recorded output. With Lean 4.37.0-rc2 on the path, in a checkout of Mathlib at commit `07be4bec1b92c693dec7389c15b7f94a40bb4885`:

    lake build Mathlib.Algebra.Order.AbsoluteValue.Basic Mathlib.Algebra.Order.Field.Basic Mathlib.Algebra.Order.Ring.Abs Mathlib.Analysis.Calculus.Deriv.Slope \
      Mathlib.Analysis.Convex.Deriv Mathlib.Analysis.Convex.Slope Mathlib.Analysis.Convex.SpecificFunctions.Deriv Mathlib.Analysis.Real.Pi.Bounds \
      Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds Mathlib.Data.Rat.Cast.Order Mathlib.Tactic.FieldSimp Mathlib.Tactic.IntervalCases \
      Mathlib.Tactic.Linarith Mathlib.Tactic.NormNum.Basic Mathlib.Tactic.Positivity.Basic Mathlib.Tactic.Ring \
      Mathlib.Topology.Order.IntermediateValue
    GT_LEAN_BUILD=/tmp/gt-lean sh /path/to/formalization/lean/check.sh
    uv run --locked python /path/to/formalization/lean/smt_bridge.py /path/to/formalization/smt SmtBridge.lean

The first command builds the 17 modules with their dependencies; without a build cache it compiles about 2100 modules from source, which took about 80 min on two cores in a run of 2026-12-25. The second must list 101 theorems with the three axioms and no error; it took 139 s on two cores in the run of 2026-12-10 and 3 min 51 s in that of 2026-12-25. Without `GT_LEAN_BUILD` it writes its object files to a directory `build` beside the script. The third regenerates `SmtBridge.lean`, byte for byte.

## Scope

- An `unsat` answer establishes the implication from the premises to $B_k < 0$ relative to the correctness of Z3; it is not a proof object checked by an independent kernel. Each of these implications also has such a proof in `lean/PolynomialInequalities.lean`.
- Not covered: the closed form of $S_s$ and its second derivative, the expansions of §5 of the configuration note beyond the polynomial algebra (the Taylor coefficients of $h_i$, $f_0$ and $g_θ$ are inputs), the brackets for $s_\pm$, and everything in the other sections of the notes. The passage from concavity to the count is covered by `lean/ConcaveCount.lean` (`concave_count`, for a continuous function with a negative second derivative) and `lean/Diagonal.lean` (`diagonal_count`, for every function whose second derivative is the displayed formula of the note), with the value 0 at 0, a negative value at the right end and the right derivative at 0 as hypotheses. `numerics/conformal/checks/occupancy_diagonal_check.py` checks the second derivative symbolically and the closed form numerically.
- `lean/PolynomialInequalities.lean`, `lean/AttainmentConstants.lean` and `lean/AttainmentTwoCap779.lean` cover the 22 SMT files, and `lean/SmtBridge.lean` ties each case to the text of its file; `lean/PowerSums.lean` covers one lemma in algebraic form. Of the diagonal note, Lean has the expansion, the trigonometric premises with the split at $π/4$, the sign of $S_s''$ and the abstract count; the closed form of $S_s$, the derivation of $S_s''$ from it and the two boundary values are not in Lean. None of the interval enclosures is checked by a proof assistant.

## Running

From the top of the archive, every Python program of this directory runs with

    uv run --locked python formalization/<path of the program> [arguments]

It finds its modules and data from the place of its own file, so the commands in this file, written with paths relative to `formalization/`, run from there as well. `lean/import_closure.py` is the exception: it runs in a checkout of Mathlib. The drivers of `minimizer-identity-920/` use `attainment-gap/` of the archive they stand in; the environment variable `GROUND_TRACK_PROJECTION`, when set, names another copy of the archive to use. The compilers named above as `cc`, `c++` and `g++`, and Lean with Mathlib, are not part of the uv environment.

The checks at the top level of this directory are run from `formalization/` by

    uv run --locked python expansion.py
    uv run --locked python identities.py
    uv run --locked python attainment_inputs.py
    uv run --locked python run.py [timeout in seconds per check]

All four exit nonzero on any outcome other than the expected one; `unknown` and timeouts count as failures. Needs `z3-solver` and `sympy` from PyPI, and `python-flint` for `attainment_inputs.py`, which declares its dependencies in the file for `uv run`. The SMT-LIB files use `(check-sat-using qfnra-nlsat)`: with the plain `(check-sat)` of Z3 5.4.2, `b2` and `b3` return `unknown` after 120 s. Recorded run: Z3 5.4.2, sympy 1.14.0; `b3` takes about 130 s (133 s on 2026-12-19), every other SMT file under 5 s, and `identities.py` under 1 s.
