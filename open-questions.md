# Open questions

Questions that the notes leave open, with what the notes record towards them. A date is that of the statement in the note it comes from.

## 1. Coincident cone points and the first attainment

Stated on 2026-12-05 with the statements of `closure.md`, `classification.md`, `mercator-limit.md` §2 and `first-attainment.md`. Not addressed:

- Local minima of $\mathcal{V}_s$ with coincident cone points, beyond the necessary conditions of `closure.md` §3 and §5, and the minimum of the variance within one type of collision.
- A check of the interval enclosures by a proof assistant.

## 2. The minimizer above 51.17°

The results of `mercator-limit.md` §3 to §6, `identification.md` and `minimizers-at-23-25.md` leave the following questions.

- **The minimizer above 51.17°** ($s > \frac{779}{1000}$). Every minimizer there is a p2 configuration and the infimum is attained (`equatorial-pair-family.md` §5). The pole–triangle minimum is unique up to symmetry on an open interval containing $23/25$ (`minimizers-at-23-25.md` §2.3). Its extent and the general classification above 51.17° remain open. No member of the two-ring family is a minimizer below 70.05°, and the minimizer of the equatorial-pair family is none above 70.74° (`equatorial-pair-family.md` §6); the smallest variance known is that of the equatorial-pair family up to $s = 0.8060$, of the pole–triangle family from there to 0.9750, and of the two-ring family above (`pole-triangle-family.md`, Result). Open: enclosures of the comparisons of the pole–triangle family with the two others near 0.8060 and 0.9750, and whether a p2 configuration of another kind has a smaller variance (`pole-triangle-family.md` §11); an extension of the scheme of `identification.md` §2 and §3 with bounds of the classes of three and four band points against the minimum $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ of the variance over the equatorial-pair family $\mathcal{C}_{\mathrm{e}}$; a proof for the polar orbit, of which no part is written. This section states what the extension needs and what a proof for the polar orbit needs; the local minima found numerically at five inclinations and for the polar orbit are in `local-minima-survey.md`.
- **Endpoints of the pole–triangle interval.** The maximal interval of unique, nondegenerate pole–triangle minima containing $23/25$ has an unknown width. At an endpoint in $(0,1)$ there is still a minimizing member. Does another orbit tie it, does its Hessian acquire an extra zero, or do both occur? The numerical crossings need not be these endpoints. As a separate quantitative question, `minimizers-at-23-25.md` §2.2 gives two class bounds on $[0.91995,0.92005]$. To prove identification there by the same comparisons would require a uniform reference, the two-cap bound and control of the minimum inside $H$.
- **Independent verification at $23/25$.** Statements 2, 3 and 4 of `minimizers-at-23-25.md` §2 each have a second check. For statement 3 the four-mode projection suffices (`two-cap-projection.md` §1). The two proofs of the interior inequality (3) in `minimizers-at-23-25.md` §2.1 and §3.7 share the one-point identities. To check the common inputs separately, one could enclose the stationary bracket, reference value and cap estimate of `minimizers-at-23-25.md` §3.2 by another method. Independent checks of statements 1 and 5 would also be useful, although the global proof and the persistence argument do not require those statements.
- An enclosure of $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$, with $A_{\mathrm{M}}$ Mercator, near $s_{\mathrm{e}}$ and of $s_{\mathrm{e}}$ itself; the theorems of `identification.md` §3 use the sign from `equatorial-pair-family.md` §5.
- A second enclosure, by a separately written program, for `mercator-limit.md` §4, §5 and the three theorems of `identification.md` §2, and for `mercator-limit.md` §6 below $\frac{18}{25}$ and beyond $\frac{77}{100}$; the programs of `mercator-limit.md` §4 beyond $\frac{77}{100}$, of `mercator-limit.md` §5 beyond $\frac{77}{100}$ and of `identification.md` §2 beyond the boxes $D_k$ build on the programs that they import or run, and are not yet reviewed by a second person; `mercator-limit.md` §6 has two on $[\frac{18}{25}, \frac{77}{100}]$. The programs for $[\frac{7}{10}, \frac{71}{100}]$, and those for `mercator-limit.md` §5 and §6 on $[\frac{71}{100}, \frac{18}{25}]$ and for `mercator-limit.md` §6 on $[\frac{18}{25}, \frac{77}{100}]$, are those for $[\frac{13}{20}, \frac{7}{10}]$ with other parameters.

**Beyond $\frac{779}{1000}$.** The scheme of `identification.md` for its last range extends as long as three conditions hold: the classes of three and four band points stay above $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$, which their margins above Mercator give while $\mathcal{V}_s(A_{\mathrm{M}}) - \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ is smaller, and then needs bounds against $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$; the set where the class of two band points is not above Mercator stays inside a set $H$ on which the lemma on the convexity in the cap coefficients and the theorem on $W_s$ of `identification.md` §2 hold; and the minima of the other families, which the notes on the families compare numerically, are bounded against $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$. In floating point the Schur complement stays above 0.023 for band coordinates up to 0.2 from those of the family, and the lemma on the cap coefficients holds with the bounds of its proof up to $\lvert t \rvert ≤ \frac{2}{25}$ and fails with them at 0.155, where sharper bounds of the second and third mode would be needed.

**What a proof for the polar orbit needs.** The statement aimed at: for $s = 1$ the minimizers are the minimum of the two-ring family and its rotations about the axis. Every minimizer has four distinct cone points, none at a pole (`classification.md` §3), so the configurations are those of `mode-bounds.md` §6, and three regions cover them modulo the rotation, the order of the points and the two reflections.

| region | what is to be shown | means | margin, in floating point |
|---|---|---|---|
| far: $\mathcal{V}_1 - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1$ above about 0.01, with $\mathcal{C}_{\mathrm{r}}$ the two-ring family | $\mathcal{V}^{(N)}_1 > \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1$ with $N$ = 4 to 8 | the scheme of `mercator-limit.md` §6, with the closed form of the claim | the truncation loses 0.0025 for $N = 4$ and 0.0008 for $N = 8$ |
| middle: near the rigid rotations of the minimum, outside the core | $\mathcal{V}_1 > \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1$ | boxes in seven coordinates with the value and the gradient at the centre and an enclosure of the Hessian on the box | from about 0.0003 at the core to 0.0024 at the lowest saddle |
| core: $q ≤ q_\ast$ with $q_\ast$ between $10^{-3}$ and $2 \times 10^{-3}$ | $\mathcal{V}_1 > \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1$ off the minimum | $\mathcal{V}_1(\mathbf{y}_0 + v) - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1 = \int_0^1 (1 - τ)\,v^{\mathsf{T}} H(\mathbf{y}_0 + τ v)\,v\,dτ$ with the same enclosures; the sign of the integral is needed, and positive definiteness is not | the ratio of `local-minima-survey.md` §2 stays above 0.69 |

A bound of the value that errs in proportion to the width of a box does not close the middle region: the configurations with $\mathcal{V}_1 - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_1 < 2 \times 10^{-3}$ form a neighbourhood of a three-dimensional set of rotations, and the margin vanishes at the minimum. Undecided: the tail of the second derivatives beyond $N$ modes, from the kernel by $\partial_θ^2\,\mathbb{E} \operatorname{Re} \mathrm{Li_2}(R e^{\mathrm{i}θ}) = -\mathbb{E} \operatorname{Re} \frac{R e^{\mathrm{i}θ}}{1 - R e^{\mathrm{i}θ}}$ with a rigorous quadrature, or from the modes with an estimate of the remainder; and the coordinates of the middle region, the seven coordinates $(t_j, λ_j)$ or a rotation applied to a shape.

## 3. Questions stated in the supplements

Each question is stated in the scope section named, which records what is established towards it.

| question | where it is stated |
|---|---|
| The global minimizers of the mean and of the maximum over a fleet; for the maximum, whether the lowest value found by the kernel, 0.19366 outside the family $M(α, β)$ against 0.19383 in it (`report.md` §7.2, numerical, the end of local descents), is a local minimum, and how far below it the maximum can fall; a lower bound for a fleet | `fleet-optimum.md` §10, `configuration-theory.md` §10 |
| Exact certification of the p4 and p6 minima under the area measure | `area-covariance-kernel.md` §10 |
| Interval enclosures of 21.79° and 62.61° | `kernel-diagonal.md` §11 |
| Pair terms as functions of the two latitudes beyond the mixed derivative | `occupancy-covariance-kernel.md` §12 |
| A bound on the difference between a finite track and the occupancy measure | `occupancy-covariance-kernel.md` §12 |

## 4. Questions stated in the main text

Questions that `report.md` leaves open and that the sections above do not hold, with what the archive establishes towards each.

| question | where it is stated | what is established |
|---|---|---|
| The signatures (333), (442) and (632) under occupancy measures | `report.md` §3.2 | under the area measure every configuration of these three signatures lies above the minimum of (2222), proved (`report.md` §4); for the fleet of the case study the lowest values that a local search finds for these signatures are 0.214 in $F_{\mathrm{mean}}$, for (442), and 0.262 in $F_{\max}$, for (333), against 0.172 and 0.195 for (2222) in the same search (`report.md` §7.2, numerical); no bound is proved under an occupancy measure |
| The dispersion of a re-spacing of Peirce's map in its two square coordinates under a bound $R$ on the axis ratio, and whether the dispersion of a conformal optimum falls to first order under such a deformation | `report.md` §8.3 | not computed; the cylindrical maps under the same bound are numerical |
| A map with constant speed on every circular orbit whose metric is not symmetric about the Earth's axis | `report.md` §8.1 | excluded for metrics symmetric about the axis, proved; not studied otherwise |
| Whether the cylindrical maps of the table under a bound $R$ are minima of their objectives | `report.md` §8.3 | numerical results of a local search; none is certified as a minimum |
| Polyhedral conformal nets with more cone points, and quasiconformal numerical optimization | `report.md` §3.1, §9.3 | not studied |
| Maps that tile the plane in two directions without being conformal, such as the equal-area map of Petroff (2020) | `report.md` §3.2 | not studied; outside the requirement of conformality of `report.md` §1 |
| Eccentric orbits | `report.md` §9.2 | not studied; the results under the occupancy measures and on synthetic orbits are for circular orbits, and the orbits of the fleet, along whose tracks the maps are scored, are near-circular, with eccentricities from 0.0003 to 0.0034 |
| A perceptual metric for how an operator reads the motion of a track | `report.md` §9.2 | not studied |
| AuthaGraph | `report.md` §9.2 | not measured; Narukawa (2022) gives projection formulas for an approximation of it, with which the apparent speed on the approximation can be measured on propagated tracks |
