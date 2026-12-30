# The Mercator limit: up to 40.54°, and class by class up to 51.17°

Companion note to `report.md`. It builds on `classification.md`, by which a minimizer of the variance other than Mercator has at least two cone points in the band of latitudes covered by the track, and on the lower bounds of `mode-bounds.md`. §2 shows that up to 40.54° no such minimizer exists. §3 to §6 take the three classes of such a minimizer, with two, three or four cone points in the band, and show that the variance of every configuration of a class exceeds that of Mercator by a positive margin: up to 51.11° for two band points and up to 51.17° for three and for four. `identification.md` draws the conclusion for the minimizers. The evaluation and the validation are in `mercator-limit-validation.md`.

## Result

Let $μ_i$ be the occupancy measure of a non-equatorial orbit of effective inclination $ι$, $s = \sin ι$, and let $\mathcal{V}_s(A)$ be the variance of $\ln k$ for four cone points $A = (A_1, \dots, A_4)$ of weight $\frac{1}{2}$, not necessarily distinct. Mercator is the configuration $A_{\mathrm{M}}$ with two cone points at each pole, and its variance is $\mathcal{V}_s(A_{\mathrm{M}}) = \frac{1}{2} \mathrm{Li_2}(\tan^4\frac{ι}{2})$.

- **Up to 40.54°.** For $ι ≤ 40.54°$ ($s ≤ \frac{13}{20}$) Mercator is the only minimizer: the infimum over p2 configurations is $\mathcal{V}_s(A_{\mathrm{M}})$ and no p2 configuration attains it (§2). The final range, every inclination below 51.15°, is that of `identification.md`.
- **The classes.** A minimizer other than Mercator has two, three or four cone points in the closed band and at most one in each cap (§3). For $\frac{13}{20} ≤ s ≤ \frac{18}{25}$ the variance exceeds $\mathcal{V}_s(A_{\mathrm{M}})$ on each class: by at least $\frac{16387}{2^{29}}$ for two band points and one cone point in each cap (§4), $\frac{73325}{2^{28}}$ for three band points and one in a cap (§5), and $\frac{1048579}{2^{28}}$ for four band points (§6). For $\frac{18}{25} ≤ s ≤ \frac{77}{100}$, 50.35°, the class of two band points stays above $\mathcal{V}_s(A_{\mathrm{M}})$ by more than $2^{-17}$ (§4), the class of three by more than $2^{-10}$ (§5) and the class of four by more than $\frac{1}{256}$ (§6). For $\frac{77}{100} ≤ s ≤ \frac{973}{1250}$, 51.11°, the class of two stays above by more than $2^{-18}$, and by $2^{-15}$ up to $\frac{311}{400}$ (§4). For $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$, beyond $s_{\mathrm{e}}$, the class of three stays above by more than $2^{-12}$ (§5) and the class of four by more than $\frac{1}{256}$ (§6).
- **The bounds.** For three band points, a lower bound from the projection off the functions of the one cap point, with the two longitude differences, uniform in the cap point (`mode-bounds.md` §5); for four, the variance truncated to finitely many modes in longitude (`mode-bounds.md` §6); for two, the two bounds of `mode-bounds.md` §2 and §3, beyond $\frac{71}{100}$ a bound that couples the cap coefficients of the first two modes, and beyond $\frac{77}{100}$ one that couples those of the first three, with the two caps together beyond $\frac{311}{400}$; beyond $\frac{18}{25}$ these bounds are evaluated at the vertices of a cover and carried into its cells through a finite sum with bounded second derivatives (§4), and so is the bound for three band points, with 20 modes (§5).

The statement of §2 rests on the classification of `classification.md` §4 and on four interval computations: through two cone points, through all cone points of the band with the zonal part, through two cone points with one longitude difference for the whole track, and through two cone points of the band with the two others, one in each cap, projected out. Each is done by two programs (`mercator-limit-validation.md` §2). The theorems of §4 to §6 are reduced to their enclosures by proofs, and the bounds they enclose are proved in `mode-bounds.md` §4 to §6; the enclosures are computer-assisted (`mercator-limit-validation.md` §4).

## 1. Prerequisites

The note uses the following, by section of the note cited.

- `occupancy-covariance-kernel.md` §5, §8: the Mercator ordinates $T = \operatorname{artanh} X$ of the track and $t_a = \operatorname{artanh} y_a$ of a cone point, with $r_a = e^{-\lvert T - t_a \rvert}$ and $\ln C_a = \lvert T - t_a \rvert - \ln\cosh T - \ln\cosh t_a$; the density $h_i$ of $T$ on $\lvert T \rvert < β = \operatorname{artanh} s$; the variance $\mathcal{V}_s(A_{\mathrm{M}})$ of Mercator.
- `closure.md` §2: the variance $\mathcal{V}_s$ on the generalized configurations and its continuity; the infimum of the variance over p2 configurations is the minimum of $\mathcal{V}_s$.
- `classification.md` §4: a minimizer is Mercator or a p2 configuration, and one other than Mercator has at most one cone point in each cap.
- `mode-bounds.md` §2: the numbers $κ$, $n_N$, $n_S$ of cone points in the closed band and in the two caps, and the zonal field $f_κ$; the lower bounds $\mathcal{L}_s(ξ_b, ξ_c)$ and $\mathcal{L}_{s,κ}$ through the cone points of the band, with azimuthal terms nonincreasing in $s$; the bound $\mathcal{L}^{\ast}_s$ with one longitude difference.
- `mode-bounds.md` §3: the bound $\mathcal{L}^{\mathrm{P}}_s$ from the projection with one cone point in each cap.
- `classification.md` §2: the bounds $B_0$, $B_{32}$, $B_{40}$ of the azimuthal part through one cone point, and their maximum $B$.
- `mode-bounds.md` §4, §5, §6: the lemmas on the coupling of the cap coefficients of the first two and of the first three modes, the latter also with the two caps together; the projection with one cone point in a cap, the chord inequality and the lemma on the two angles on a mesh; the truncation of the variance to finitely many modes.

## 2. Several cone points in the band: the Mercator limit up to 40.54°

*Theorem (Mercator up to $\frac{13}{20}$).* For $0 < s ≤ \frac{13}{20}$, that is $ι ≤ 40.54°$, Mercator is the only minimizer, up to the order of the points. The infimum of the variance over p2 configurations is $\mathcal{V}_s(A_{\mathrm{M}})$, and it is not attained.

*Proof.* Let $A$ be a minimizer other than Mercator; it has $κ ≥ 2$ cone points in the closed band.

- $0 < s ≤ \frac{59}{100}$: by exchange of the two points and reflection, $0 ≤ ξ_b ≤ 1$ and $\lvert ξ_c \rvert ≤ ξ_b$ for two of them. At $s_0 = \frac{59}{100}$, $\mathcal{L}_{s_0}(ξ_b, ξ_c) > \mathcal{V}_{s_0}(A_{\mathrm{M}})$ on 16512 cells covering this domain, by interval enclosure (`mercator-limit-validation.md` §2), and $\mathcal{V}_s(A) ≥ \mathcal{L}_s(ξ_b, ξ_c) ≥ \mathcal{L}_{s_0}(ξ_b, ξ_c) > \mathcal{V}_{s_0}(A_{\mathrm{M}}) ≥ \mathcal{V}_s(A_{\mathrm{M}})$.
- $\frac{59}{100} ≤ s ≤ \frac{61}{100}$: order the band points, $ξ_1 ≤ \dots ≤ ξ_κ$; by reflection $n_N = 1$ for $κ = 3$, and $ξ_1 + ξ_κ ≥ 0$ for $κ = 2, 4$, where $f_κ$ has no linear term. On each of eight equal intervals $[s', s'']$ of $s$ and each box of a subdivision of this domain, the zonal term enclosed over $[s', s'']$ plus the azimuthal term at $s''$ exceeds $\mathcal{V}_{s''}(A_{\mathrm{M}})$ (`mercator-limit-validation.md` §2), so $\mathcal{V}_s(A) ≥ \mathcal{L}_{s,κ} > \mathcal{V}_s(A_{\mathrm{M}})$.

Let $\frac{61}{100} ≤ s ≤ \frac{31}{50}$, with the band points ordered and reflected as before. On each of four equal intervals $[s', s'']$ of $s$ and each box of a subdivision of the domain, the zonal term enclosed over $[s', s'']$ plus the azimuthal term at $s''$ exceeds $\mathcal{V}_{s''}(A_{\mathrm{M}})$: with the azimuthal term of $\mathcal{L}_{s,κ}$ for $κ = 3, 4$, and for $κ = 2$ with that of $\mathcal{L}_{s,2}$ or, on the boxes where it does not suffice, that of $\mathcal{L}^{\ast}_s$ (`mercator-limit-validation.md` §2). So $\mathcal{V}_s(A) > \mathcal{V}_s(A_{\mathrm{M}})$. For $\frac{31}{50} ≤ s ≤ \frac{13}{20}$ the same holds on intervals $[s', s'']$ covering the range, with the azimuthal term of $\mathcal{L}_{s,κ}$ for $κ = 3, 4$, and for $κ = 2$ with that of $\mathcal{L}_{s,2}$ or, on the boxes where it does not suffice, with $\mathcal{L}^{\mathrm{P}}_s$ enclosed over $[s', s'']$ (`mercator-limit-validation.md` §2). In every case $A$ is not a minimizer. Then $\inf_{\mathcal{C}_4} \mathcal{V}_s = \min_{\overline{\mathcal{C}}_4} \mathcal{V}_s = \mathcal{V}_s(A_{\mathrm{M}})$ by `closure.md` §2, with $\mathcal{C}_4$ the p2 configurations and $\overline{\mathcal{C}}_4$ the generalized ones, and Mercator is not a p2 configuration. ∎

Numerically the smallest value of $\mathcal{L}_s(ξ_b, ξ_c)$ falls below $\mathcal{V}_s(A_{\mathrm{M}})$ between $s = 0.59$ and $0.60$, and that of $\mathcal{L}_{s,2}$ between $0.61$ and $0.62$, both at two band points close to the equator, $ξ ≈ \pm 0.05$; $\mathcal{L}_{s,3}$ and $\mathcal{L}_{s,4}$ stay above $\mathcal{V}_s(A_{\mathrm{M}})$ at least to $s = 0.65$ (`mercator-limit-validation.md` §2). The loss for two band points is in the minimum over $θ$ taken separately at each $T$, whereas a configuration has one longitude difference for all $T$.

The proofs of this section use the theorem on two points in one cap (`classification.md` §4), which in turn uses `classification.md` §2 only for $s ≤ \frac{3}{10}$. $\mathcal{L}^{\ast}_s$ uses two of the four cone points and one of the six longitude differences, and stops between $s = 0.63$ and $0.64$: numerically its smallest value is above $\mathcal{V}_s(A_{\mathrm{M}})$ by 1.4e-4 at $s = 0.63$ and below it by 7.0e-4 at $s = 0.64$, at two band points near the equator with the minimum over the longitude difference $λ_{bc}$ of the two band points at $λ_{bc} = π$ (`mercator-limit-validation.md` §2). There $\mathcal{L}^{\mathrm{P}}_s$ has a margin: at $s = 0.64$ and $ξ_b = ξ_c = 0$ its first two modes alone exceed $\mathcal{V}_s(A_{\mathrm{M}})$ by 0.0019, and the six by 0.0111. $\mathcal{L}^{\mathrm{P}}_s$ is weak in turn where a band point is near the turning latitude and its radius is close to an exponential of $T$: with 24 modes and the minimum over $λ_{bc}$, its smallest value is below $\mathcal{V}_s(A_{\mathrm{M}})$ by 6.1e-5 at $s = 0.62$, near $ξ = \mp 0.979$, so neither bound serves alone. The bound $\frac{13}{20}$ is the end of the range enclosed and is not a threshold of the problem; the smallest values of $\mathcal{L}_{s,3}$ and $\mathcal{L}_{s,4}$ are above $\mathcal{V}_s(A_{\mathrm{M}})$ at $s = 0.65$ (`mercator-limit-validation.md` §2).

## 3. The classes and the reach of the general bounds

A minimizer of $\mathcal{V}_s$ over generalized configurations is Mercator or a p2 configuration, and one other than Mercator has at most one cone point in each open cap (`classification.md` §4). With $κ$ the number of its cone points in the closed band, which includes the two turning latitudes, three classes remain:

- $κ = 2$: two cone points in the closed band and one in each cap (§4);
- $κ = 3$: three in the closed band and one in a cap (§5);
- $κ = 4$: all four in the closed band (§6).

The infimum over p2 configurations is attained at an inclination exactly if a configuration of one of these classes has a variance at most $\mathcal{V}_s(A_{\mathrm{M}})$. To show that Mercator is the only minimizer it suffices to bound $\mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ from below by a positive number on each class; §4 to §6 do this for $\frac{13}{20} ≤ s ≤ \frac{77}{100}$, and `identification.md` draws the conclusion. Local minimality of a configuration, the attainment of the infimum and the identity of a minimizer are three statements, and none follows from another without an argument: the theorem of `identification.md` on a neighbourhood of the minimizer of the equatorial-pair family is of the first kind.

**How far the bounds of `mode-bounds.md` reach.** The values of this paragraph are numerical (`mercator-limit-validation.md` §4). `numerics/conformal/checks/occupancy_gap_survey.py` minimizes the bounds $\mathcal{L}_{s,3}$ and $\mathcal{L}_{s,4}$ of `classification.md` §2 and `mode-bounds.md` §2 over the band points, and evaluates the bound $\mathcal{L}^{\mathrm{P}}_s$ of `mode-bounds.md` §3 for two band points and one cone point in each cap on a grid of 121 pairs of band ordinates, $ξ_b, ξ_c$ in steps of $\frac{1}{10}$ up to the reflection in the equator, minimized over the longitude difference:

| $s$ | inclination | $κ = 3$: smallest $\mathcal{L}_{s,3} - \mathcal{V}_s(A_{\mathrm{M}})$ | $κ = 4$: smallest $\mathcal{L}_{s,4} - \mathcal{V}_s(A_{\mathrm{M}})$ | $κ = 2$: smallest $\mathcal{L}^{\mathrm{P}}_s - \mathcal{V}_s(A_{\mathrm{M}})$, 24 modes | grid points with $\mathcal{L}^{\mathrm{P}}_s ≤ \mathcal{V}_s(A_{\mathrm{M}})$, of 121 |
|---|---|---|---|---|---|
| 0.65 | 40.54° | +0.00147 | +0.00428 | 0.00000 | 1 |
| 0.665 | 41.68° | 0.00000 | +0.00273 | | |
| 0.68 | 42.84° | −0.00161 | +0.00106 | 0.00000 | 1 |
| 0.69 | 43.63° | −0.00276 | −0.00014 | | |
| 0.70 | 44.43° | −0.00400 | −0.00142 | −0.00014 | 2 |
| 0.72 | 46.05° | −0.00672 | −0.00424 | −0.00048 | 5 |
| 0.74 | 47.73° | −0.00984 | −0.00747 | −0.00094 | 7 |
| 0.76 | 49.46° | −0.01345 | −0.01121 | −0.00207 | 18 |
| 0.77 | 50.35° | −0.01548 | −0.01330 | −0.00296 | 30 |
| 0.7788 | 51.15° | −0.01740 | −0.01529 | −0.00393 | 39 |

- The bound for three band points falls to $\mathcal{V}_s(A_{\mathrm{M}})$ at $s = 0.665$ and the bound for four near 0.69.
- The last two columns are those of the grid, whose step $\frac{1}{10}$ in $ξ$ is too coarse for $\mathcal{L}^{\mathrm{P}}_s$ near the edge of the band. At $s = 0.65$ and 0.68 its one point is the pair of band points on the two edges of the band at the longitude difference 180°, where the bound equals $\mathcal{V}_s(A_{\mathrm{M}})$.
- For three band points the bound is far from the variance: at $s = 0.70$ the minimum of the pole–triangle family is 0.0160 above $\mathcal{V}_s(A_{\mathrm{M}})$ and the bound 0.0040 below. $\mathcal{L}_{s,3}$ uses neither the cone point of the cap nor the longitudes.
- Off the grid, by 60 descents over the two band ordinates and the longitude difference (`numerics/conformal/checks/occupancy_gap_two_band_check.py`), $\mathcal{L}^{\mathrm{P}}_s$ with 24 modes is below $\mathcal{V}_s(A_{\mathrm{M}})$ at every $s$ examined, from 0.62 on: by 0.000060 at $s = 0.62$, 0.000094 at 0.65 and 0.000252 at 0.70, at band points at opposite latitudes just inside the edge of the band, $ξ = \pm 0.980$, $\pm 0.975$, $\pm 0.947$, with the longitude difference 136°, 146°, 180°. This is no conflict with the theorem of `mercator-limit.md` §2 for $s ≤ \frac{13}{20}$, which takes the larger of $\mathcal{L}^{\mathrm{P}}_s$ and $\mathcal{L}_{s,2}$ for two band points.
- The larger of the two bounds has the smallest value 0.00414, 0.00292, 0.00165, 0.00079, 0.00035 above $\mathcal{V}_s(A_{\mathrm{M}})$ at $s$ = 0.62, 0.65, 0.68, 0.70, 0.71, and is 0.00010 below at 0.72, at $ξ = \pm 0.71$ to $\pm 0.81$ with the longitude difference 148° rising to 180°. So for two band points the bounds at hand reach about $s = 0.71$.
- On the grid the set where $\mathcal{L}^{\mathrm{P}}_s ≤ \mathcal{V}_s(A_{\mathrm{M}})$ widens with $s$, to 39 of 121 points at $s = 0.7788$. At the band points of the minimizer of the equatorial-pair family, two equatorial points at the longitude difference $2θ$, the bound stays above $\mathcal{V}_s(A_{\mathrm{M}})$ up to $s = 0.77$, by 0.0124, 0.0090, 0.0046 and 0.00002 at $s$ = 0.65, 0.70, 0.74, 0.77, and lies below the minimum of the family by 0.0040 at $s = 0.65$ and 0.0016 at $s = 0.7788$.

So the bounds of `mode-bounds.md` reach about $s = 0.66$ for three band points, 0.69 for four and 0.71 for two. The first to fail is the one for three band points, which §5 replaces by a bound that uses the cone point of the cap and the longitudes. Up to $\frac{71}{100}$ the two bounds for two band points suffice as they stand, which §4 establishes with enclosures; beyond, §4 adds a term from the cap points. For four band points §6 uses the longitudes.

## 4. Two cone points in the band, one in each cap

The configurations of this class, the two lower bounds of the variance for them, called the first and the second bound in this section, the projection $Π_n$ with $\hat{r}_{j,n} = (1 - Π_n)\,r_j^n$, and the lemmas on the coupling of the cap coefficients are those of `mode-bounds.md` §4.

*Theorem (two cone points in the band).* For $\frac{13}{20} ≤ s ≤ \frac{77}{100}$ and every p2 configuration with two cone points in the closed band and one in each cap,

$$\mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}}) > 2^{-17},$$

and for $s ≤ \frac{18}{25}$ the difference is at least $\frac{16387}{2^{29}} > 0.00003$. For $\frac{77}{100} ≤ s ≤ \frac{311}{400}$ and the same configurations the difference exceeds $2^{-15}$, and for $\frac{311}{400} ≤ s ≤ \frac{973}{1250}$ it exceeds $2^{-18}$.

*Proof for $s ≤ \frac{71}{100}$.* By the exchange of the two band points and the reflection in the equator, $0 ≤ ξ_b ≤ 1$ and $\lvert ξ_c \rvert ≤ ξ_b$. On each of 75 slabs of $s$ the enclosure of `mercator-limit-validation.md` §3 covers this triangle by boxes; a box is discharged by a lower bound of the first bound, which holds for every longitude difference $λ_{bc}$ of the band points, or by lower bounds of the second on each of 256 cells of $λ_{bc}$ in $[0, π]$, which suffice because the second bound depends on $λ_{bc}$ through $\cos nλ_{bc}$; otherwise it is bisected. $\mathcal{V}_s(A_{\mathrm{M}})$ is taken at the upper end of the slab. The lower bound of a projected mode rests on the following. Let $\mathsf{E}^{+}_n$ and $\mathsf{E}^{-}_n$ be the sum and the difference of $e^{n(T - h)}$ and $e^{-n(T + h)}$, with a constant $h ≥ \operatorname{artanh} s$ on the slab; they span the range of $Π_n$ and are orthogonal, one being even and one odd in the phase. Let $E^{\pm}_0$ and $m_j$ be step functions within $e_\pm$ and $e_r$ in norm of $\mathsf{E}^{\pm}_n$ and $r_j^n$ for all parameters of the box, $a_\pm$ any real numbers, and $q_j$ a step function within $η$ of $m_j - a_+ E^{+}_0 - a_- E^{-}_0$. Then

$$\lVert \hat{r}_{j,n} - q_j \rVert ≤ e_r + \lvert a_+ \rvert e_+ + \lvert a_- \rvert e_- + η + \Big(\sum_\pm \Big(\frac{\lvert \langle q_j, E^{\pm}_0 \rangle \rvert + \lVert q_j \rVert e_\pm}{\lVert E^{\pm}_0 \rVert - e_\pm}\Big)^2\Big)^{1/2} =: d_j,$$

because $\hat{r}_{j,n} - q_j = (1 - Π_n)(r_j^n - a_+ \mathsf{E}^{+}_n - a_- \mathsf{E}^{-}_n - q_j) - Π_n q_j$: the first term is bounded by the norm of its argument, and $Π_n q_j$ by its two components along $\mathsf{E}^{\pm}_n$, with the Cauchy–Schwarz inequality and $\lVert \mathsf{E}^{\pm}_n \rVert ≥ \lVert E^{\pm}_0 \rVert - e_\pm$. Hence

$$\lVert \hat{r}_{b,n} + e^{\mathrm{i} n λ_{bc}} \hat{r}_{c,n} \rVert ≥ \Big[\big(\lVert q_b \rVert^2 + \lVert q_c \rVert^2 + 2 \langle q_b, q_c \rangle \cos nλ_{bc}\big)^{1/2} - d_b - d_c\Big]^+,$$

and the zonal term is bounded as in §5. $\blacksquare$

Each of the two bounds alone fails on a part of the triangle. In floating point (`mercator-limit-validation.md` §4), at $s = 0.65$ and $ξ = (0.975, -0.975)$, $λ_{bc} = 145°$, the first is 0.01088 above $\mathcal{V}_s(A_{\mathrm{M}})$ and the second 0.00009 below; at $s = 0.70$ and $ξ = (0.790, -0.790)$, $λ_{bc} = 180°$, they are 0.00080 and 0.00078 above, near the smallest value of the larger of the two (§3). That smallest value is 0.00079 at $s = 0.70$ and 0.00035 at 0.71, and falls to $\mathcal{V}_s(A_{\mathrm{M}})$ before 0.72.

**The cap coefficients in two modes.** The lemma on the coupling of the first two modes (`mode-bounds.md` §4) adds a last term to the second bound; the term does not depend on the cap points. The notation $\mathsf{Z}_σ$, $\hat{\mathsf{Z}}_n$, $\mathsf{K}_n$, $\mathsf{q}_n$, $\mathsf{R}$ and $h$ is that of the lemma. Up to $\frac{77}{100}$ it is the lemma of the proofs.

*Proof of the theorem for $\frac{71}{100} ≤ s ≤ \frac{18}{25}$,* where the margin is $\frac{16778306}{2^{34}} > \frac{1}{1024}$. The reduction to the triangle is as before, and the reflection in a meridian plane conjugates the coefficients, so $0 ≤ λ_{bc} ≤ π$. On five slabs of width $\frac{1}{500}$ the enclosure of `mercator-limit-validation.md` §3 discharges a box by the first bound, or by the bound of the lemma on each of 256 cells of $λ_{bc}$, with or without its last term. For the last term, the projection of $r_j^n$ onto the span of the even and the odd function is $c^{+}_{j,n} \mathsf{E}^{+}_n + c^{-}_{j,n} \mathsf{E}^{-}_n$ with real coefficients, so $\hat{\mathsf{Z}}_{1,σ} = u + v e^{\mathrm{i} λ_{bc}}$ and $\hat{\mathsf{Z}}_{2,σ} = d + e\,e^{2 \mathrm{i} λ_{bc}}$ with real $u, v, d, e$: for the northern cap $u = -(c^{+}_{b,1} + c^{-}_{b,1})$, $v = -(c^{+}_{c,1} + c^{-}_{c,1})$, $d$ and $e$ the same in the second mode, and for the southern cap with $c^{+} - c^{-}$ in place of $c^{+} + c^{-}$. The real part gives

$$\lvert \hat{\mathsf{Z}}_{1,σ}^2 - \hat{\mathsf{Z}}_{2,σ} \rvert ≥ \lvert u^2 - d + 2 u v \cos λ_{bc} + (v^2 - e) \cos 2λ_{bc} \rvert,$$

which is enclosed over a box and a cell of $λ_{bc}$; the coefficients are enclosed through the step functions of the first part of the proof: $\lvert c^{\pm}_{j,n} - a_\pm \rvert ≤ (ε_j + \ell_\pm) / (\lVert E^{\pm}_0 \rVert - e_\pm)$, where $ε_j = e_r + \lvert a_+ \rvert e_+ + \lvert a_- \rvert e_- + η$ and $\ell_\pm$ is the term of the sum in $d_j$ for the sign. The eigenvalues of the Gram matrix are $\frac{1}{2} \lVert \mathsf{E}^{\pm}_n \rVert^2$, $\lvert \hat{\mathsf{Z}}_{1,σ} \rvert ≤ \lvert u \rvert + \lvert v \rvert$, and $\mathsf{R} = \frac{17}{16}$ serves on each slab, with $h$ the half-width of the band at its upper end. $\blacksquare$

**A finite sum with the cap coefficients fixed.** Beyond $\frac{18}{25}$ the two bounds are evaluated at the vertices of a cover and carried into its cells by the interpolation of one function. Take $h = \operatorname{artanh} s$, so that $\mathsf{R} = 1$ and $\mathsf{Z}_σ$ ranges over the closed unit disk; at every $s$, every number of the disk is the coefficient of a position of the cap point. Let $U_j = \arcsin ξ_j$ be the phases of the band points, $\mathsf{S}_n = \mathsf{B}_n + \mathsf{K}_n(\mathsf{Z}_{\mathrm{N}}^n, \mathsf{Z}_{\mathrm{S}}^n)$, and

$$\mathsf{F}_{40}(s, U_b, U_c, λ_{bc}, \mathsf{Z}_{\mathrm{N}}, \mathsf{Z}_{\mathrm{S}}) = \operatorname{Var} f_2 + \sum_{n=1}^{40} \frac{\lVert \mathsf{S}_n \rVert^2}{8 n^2} - \mathcal{V}_s(A_{\mathrm{M}}) ≤ \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}}).$$

Both bounds of this section are lower bounds of $\mathsf{F}_{40} + \mathcal{V}_s(A_{\mathrm{M}})$. The proofs of the two lemmas of `classification.md` §2 bound the sums over $n ≤ 4$ and $n ≤ m$, so $\frac{1}{8}\,\mathbb{E}\,B(\max(r_b, r_c))$ with $B = \max(B_0, B_{32}, B_{40})$ is at most the sum over $n ≤ 40$; and the lemma on two modes keeps the modes up to 24.

*Lemma (second derivatives of the finite sum).* For $\frac{18}{25} ≤ s ≤ \frac{77}{100}$, all phases $U_b, U_c$, all $λ_{bc}$ and all $\mathsf{Z}_{\mathrm{N}}, \mathsf{Z}_{\mathrm{S}}$ of the closed unit disk,

$$\partial_{U_b}^2 \mathsf{F}_{40} ≤ 120, \qquad \partial_{U_c}^2 \mathsf{F}_{40} ≤ 120, \qquad \partial_s^2 \mathsf{F}_{40} ≤ 1100,$$

the first two as distributions in the phase, each with the other five arguments fixed. For $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ the same holds with 49 and 740.

*Proof.* Let first $s ≤ \frac{77}{100}$. Write $T(s, U) = \operatorname{artanh}(s \sin U)$. Then $\lvert T \rvert ≤ \operatorname{artanh} s < 1.03$; $\partial_U T = \frac{s \cos U}{1 - s^2 \sin^2 U}$, and $2 s \sqrt{1 - s^2} \cos U ≤ 1 - s^2 + s^2 \cos^2 U$ gives $\lvert \partial_U T \rvert ≤ \frac{1}{2 \sqrt{1 - s^2}} < 1$; $\lvert \partial_U^2 T \rvert ≤ \frac{s}{1 - s^2} + \frac{2 s^3}{(1 - s^2)^2} < 8$. At a fixed phase $\partial_s T = \frac{\sinh 2T}{2s}$ and $\partial_s^2 T = \frac{2 \sinh^3 T \cosh T}{s^2}$, of modulus at most $\frac{1}{1 - s^2} < 2.5$ and $\frac{2s}{(1 - s^2)^2} < 10$.

*A band phase.* Only $r_j^n = e^{-n \lvert T - t_j \rvert}$ with $t_j = T(s, U_j)$ depends on $U_j$. Off the phase $U = U_j$ its first and second derivatives in $U_j$ have modulus at most $n$ and $n^2 + 8n$, and at $U = U_j$ the first derivative jumps by at most $2n$. With $\lvert \mathsf{S}_n \rvert ≤ 4$, the second derivative of $\lVert \mathsf{S}_n \rVert^2$ is at most $2 n^2 + 8 (n^2 + 8n)$ from the smooth part and $\frac{16 n}{π}$ from the jump, the density of the phase being $\frac{1}{π}$. Divided by $8 n^2$ and summed over $n ≤ 40$, with $\sum_{n ≤ 40} \frac{1}{n} < 4.3$, this is below $50 + (8 + \frac{2}{π})\,4.3 < 88$. For the zonal function $\lvert f_2 \rvert < 2$, $\lvert \partial_{U_j} f_2 \rvert ≤ \frac{1}{4}$, $\lvert \partial_{U_j}^2 f_2 \rvert ≤ 2$ off $U = U_j$, and the first derivative jumps there by at most $\frac{1}{2}$; so the second derivative of the variance is at most $\frac{2}{16} + 8 (2 + \frac{1}{2π}) < 18$. The bound holds with the other phase at any value, equal to $U_j$ included.

*The inclination.* At fixed phases every function of the mode $n$ in $\mathsf{S}_n$ is $e^{-nd}$, where $d$ is the difference of two ordinates of the track, $T(s, U)$ and $t_j$, or $T(s, U)$ and $T(s, \pm\frac{π}{2})$, in an order that does not depend on $s$. As functions of $T$, the two derivatives $\partial_s T$ and $\partial_s^2 T$ have Lipschitz constants at most $\frac{\cosh 2β}{s} < 6$ and $\frac{2 (3 \sinh^2 β \cosh^2 β + \sinh^4 β)}{s^2} < 100$ with $β = \operatorname{artanh} s$, so $\lvert \partial_s d \rvert ≤ 6d$ and $\lvert \partial_s^2 d \rvert ≤ 100 d$. With $x e^{-x} ≤ \frac{1}{2}$ and $x^2 e^{-x} ≤ 1$ for $x ≥ 0$, the derivatives of $e^{-nd}$ in $s$ have modulus at most 3 and $36 + 50 = 86$. The four coefficients have modulus at most 1, so $\lvert \partial_s \mathsf{S}_n \rvert ≤ 12$, $\lvert \partial_s^2 \mathsf{S}_n \rvert ≤ 344$, and the sum over the modes contributes at most $\frac{2 · 12^2 + 8 · 344}{8} \sum_n n^{-2} < 760$. For the zonal function $\lvert \partial_s f_2 \rvert ≤ 5$ and $\lvert \partial_s^2 f_2 \rvert < 27$, so the variance contributes at most $2 · 25 + 8 · 27 = 266$. $\mathcal{V}_s(A_{\mathrm{M}})$ is convex in $s$: $q = \frac{1 - \sqrt{1 - s^2}}{s}$ has a power series with nonnegative coefficients, and so has $\frac{1}{2} \mathrm{Li_2}(q^4)$.

*Up to $\frac{779}{1000}$.* With $x = s \sin U$, $\lvert \partial_U T \rvert ≤ \mathsf{a} = \frac{1}{2 \sqrt{1 - s^2}} < 0.7975$, and $\partial_U^2 T = \frac{s \sin U\,(2 s^2 - 1 - x^2)}{(1 - x^2)^2}$ with $0 < 2 s^2 - 1 < s^2$ gives $\lvert \partial_U^2 T \rvert ≤ \mathsf{b} = \frac{s^3}{(1 - s^2)^2} < 3.06$. Off $U = U_j$ the derivatives of $r_j^n$ in $U_j$ have modulus at most $n \mathsf{a}$ and $n^2 \mathsf{a}^2 + n \mathsf{b}$, and the first jumps by at most $2 n \mathsf{a}$; so the mode $n$ contributes at most $\frac{5}{4} \mathsf{a}^2 + \frac{1}{n} (\mathsf{b} + \frac{2 \mathsf{a}}{π})$, and the sum over $n ≤ 40$ is below $40 · 0.7951 + 3.57 · 4.3 < 47.2$. The values of $f_2$ lie in an interval of length $\operatorname{artanh} s + \ln\cosh\operatorname{artanh} s < 1.52$, so its standard deviation is at most 0.76. On the two sides of $U = U_j$, $\partial_{U_j} f_2 = \pm\frac{1}{4} \partial_U T(U_j)$, so $2 \operatorname{Var}(\partial_{U_j} f_2) ≤ \frac{\mathsf{a}^2}{8} < 0.08$; $\lvert \partial_{U_j}^2 f_2 \rvert ≤ \frac{\mathsf{b}}{4}$ off $U = U_j$, so $2 \operatorname{Cov}(f_2, \partial_{U_j}^2 f_2) ≤ 2 · 0.76 · \frac{\mathsf{b}}{4} < 1.17$; and the jump contributes $\frac{1}{π} \partial_U T(U_j)\,(f_2(U_j) - \mathbb{E} f_2) ≤ \frac{1.52\,\mathsf{a}}{π} < 0.39$. Together the second derivative in a phase is below 49. In $s$, $\lvert \partial_s T \rvert < 2.55$, $\lvert \partial_s^2 T \rvert < 10.1$ and the two Lipschitz constants are 5.25 and 46.7, below 6 and 100, so the modes contribute at most $380 \sum_{n ≤ 40} n^{-2} < 616$. With $\lvert \tanh T \rvert ≤ s$, $\lvert \partial_s f_2 \rvert < 2.55 + 0.779 · 2.55 < 4.6$ and $\lvert \partial_s^2 f_2 \rvert < 10.1 + 2.55^2 + 0.779 · 10.1 < 24.5$, so the variance contributes less than $2 · 4.6^2 + 2 · 1.52 · 24.5 < 117$, and the second derivative in $s$ is below 740. $\blacksquare$

*Proof of the theorem for $\frac{18}{25} ≤ s ≤ \frac{77}{100}$.* The chord inequality (`mode-bounds.md` §5), applied in $U_b$, in $U_c$ and in $s$ in turn, with $λ_{bc}$ and the two cap coefficients fixed, needs the three bounds of the lemma on the second derivatives only. By the exchange of the band points and the two reflections, $0 ≤ U_b ≤ \frac{π}{2}$, $\lvert U_c \rvert ≤ U_b$ and $0 ≤ λ_{bc} ≤ π$.

Twenty-six anchors of $s$ bound 25 slabs: ten of width $\frac{3}{1000}$ from 0.720 to 0.750, seven of $\frac{1}{500}$ to 0.764, four of $\frac{1}{1000}$ to 0.768 and four of $\frac{1}{2000}$ to 0.770. At each anchor the enclosure of `mercator-limit-validation.md` §3 covers the triangle of the phases by rectangles with vertices on the grid of step $\frac{π}{4096}$. At a vertex it bounds from below, for all $λ_{bc}$, the larger of the first bound and the bound of the lemma on the coupling, both less $\mathcal{V}_s(A_{\mathrm{M}})$; neither depends on the cap coefficients. For the last term of that lemma, with $\hat{\mathsf{Z}}_{1,σ} = u + v e^{\mathrm{i} λ_{bc}}$ and $\hat{\mathsf{Z}}_{2,σ} = d + e\,e^{2 \mathrm{i} λ_{bc}}$ as above,

$$e^{-\mathrm{i} λ_{bc}} \big(\hat{\mathsf{Z}}_{1,σ}^2 - \hat{\mathsf{Z}}_{2,σ}\big) = 2 u v + (u^2 - d + v^2 - e) \cos λ_{bc} + \mathrm{i}\,(v^2 - e - u^2 + d) \sin λ_{bc}, \qquad \lvert \hat{\mathsf{Z}}_{1,σ} \rvert^2 = u^2 + v^2 + 2 u v \cos λ_{bc},$$

and both the real and the imaginary part are kept. A rectangle with sides $\ell_b, \ell_c$, at an anchor whose two slabs have width at most $\ell_s$, is accepted when the smallest of the bounds at its four vertices exceeds

$$2^{-17} + \tfrac{1}{8} \big(120\,(\ell_b^2 + \ell_c^2) + 1100\,\ell_s^2\big).$$

Then at each anchor $\mathsf{F}_{40} > 2^{-17} + \frac{1100}{8} \ell_s^2$ for all phases of the triangle, all $λ_{bc}$ and all cap coefficients, whatever the rectangles are, and the interpolation in $s$ between the two anchors of a slab, with the phases, $λ_{bc}$ and the cap coefficients fixed, gives $\mathsf{F}_{40} > 2^{-17}$ on the slab. All 26 covers close. The smallest accepted value after the three losses is $\frac{131096}{2^{34}}$, at the anchor 0.7695, against $2^{-17} = \frac{131072}{2^{34}}$. $\blacksquare$

**Numerically** (`mercator-limit-validation.md` §4), at $s = 0.72$ and $ξ = (0.807, -0.807)$, $λ_{bc} = 180°$, where the two bounds of the first part are 0.00010 below $\mathcal{V}_s(A_{\mathrm{M}})$, the coefficients of the projection are $\mp 0.9331$ in the first mode and $-1.0727$ in the second for both caps: no number has a positive square equal to $-1.0727$, and the last term of the lemma is 0.01875. The smallest value less $\mathcal{V}_s(A_{\mathrm{M}})$ of the larger of the first bound and the bound of the lemma, over the two band ordinates and $λ_{bc}$, by 40 descents for each entry:

| $s$ | 0.71 | 0.72 | 0.73 | 0.74 | 0.75 | 0.76 | 0.77 | 0.7788 |
|---|---|---|---|---|---|---|---|---|
| smallest value | +0.00815 | +0.00714 | +0.00602 | +0.00478 | +0.00342 | +0.00191 | +0.00026 | −0.00135 |
| last term there | 0.00008 | 0.00011 | 0.00013 | 0.00016 | 0.00019 | 0.00022 | 0.00026 | 0.00029 |

The smallest value is at two equatorial band points at a longitude difference of 121° to 128°, the band points of the minimizer of the equatorial-pair family. The set at high opposite latitudes, where the two bounds of the first part fail, is removed by the last term, and what limits the bound is the minimizer of the equatorial-pair family itself, whose variance reaches $\mathcal{V}_s(A_{\mathrm{M}})$ at $s_{\mathrm{e}}$. At $s = 0.77$, with both band points on the equator and $λ_{bc} = 127.2°$, the projection bound is 0.0000035 below $\mathcal{V}_s(A_{\mathrm{M}})$ and the last term is 0.0002587. At the inclination 50.2842° of `fleet-optimum.md` the smallest value over the band points and $λ_{bc}$ is 0.000390, at the equator and 127.1°, by 30 descents. The bound falls below $\mathcal{V}_s(A_{\mathrm{M}})$ between 0.77 and $s_{\mathrm{e}}$.

**The cap coefficients in three modes.** Beyond $\frac{77}{100}$ the proof uses the lemma on the coupling of the first three modes (`mode-bounds.md` §4).

With $h = \operatorname{artanh} s$, $\mathsf{R} = 1$ and $N = 40$ the right side of that lemma less $\mathcal{V}_s(A_{\mathrm{M}})$ is a lower bound of $\mathsf{F}_{40}$ for all cap coefficients of the unit disk, by the same proof with the sum over $n ≤ 40$ in place of the variance; so is the bound of the lemma on two modes with 40 modes. The minimum over the disk is bounded from below in `mercator-limit-validation.md` §3, on a cell of $λ_{bc}$, through $\hat{\mathsf{Z}}_{n,σ} = l_n + r_n e^{\mathrm{i} n λ_{bc}}$ with real $l_n, r_n$.

*Proof of the theorem for $\frac{77}{100} ≤ s ≤ \frac{311}{400}$.* The reduction and the interpolation are those of the range before, with the constants 49 and 740 of the lemma. Sixteen anchors of $s$, 0.7700 to 0.7775 in steps of $\frac{1}{2000}$, bound 15 slabs. At a vertex of the grid of step $\frac{π}{4096}$ the enclosure of `mercator-limit-validation.md` §3 bounds from below, for all $λ_{bc}$, the largest of three bounds less $\mathcal{V}_s(A_{\mathrm{M}})$: the first bound, the bound of the lemma on two modes with 40 modes, and the bound of the lemma on three modes with $N = 40$. A rectangle with sides $\ell_b, \ell_c$, at an anchor whose two slabs have width at most $\ell_s$, is accepted when the smallest of the bounds at its four vertices exceeds

$$2^{-15} + \tfrac{1}{8} \big(49\,(\ell_b^2 + \ell_c^2) + 740\,\ell_s^2\big).$$

All 16 covers close. The smallest accepted value after the three losses is $\frac{524370}{2^{34}}$, at the anchor 0.7775, against $2^{-15} = \frac{524288}{2^{34}}$. $\blacksquare$

**Numerically** (`mercator-limit-validation.md` §4), at the band points of the minimizer of the equatorial-pair family, both on the equator, and with 40 modes:

| $s$ | 0.77 | 0.775 | 0.777 | 0.7775 | 0.778 |
|---|---|---|---|---|---|
| projection bound less $\mathcal{V}_s(A_{\mathrm{M}})$ | +0.000082 | −0.000826 | −0.001203 | −0.001298 | −0.001394 |
| last term of the lemma on two modes | 0.000232 | 0.000248 | 0.000255 | 0.000257 | 0.000258 |
| last term of the lemma on three modes | 0.001488 | 0.001438 | 0.001419 | 0.001414 | 0.001409 |
| smallest value of the bound on three modes over the band points and $λ_{bc}$, less $\mathcal{V}_s(A_{\mathrm{M}})$ | +0.001553 | +0.000593 | +0.000197 | +0.000097 | −0.000004 |
| $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$, with $\mathcal{C}_{\mathrm{e}}$ the equatorial-pair family | +0.001724 | +0.000763 | +0.000366 | +0.000266 | +0.000166 |

The smallest value is at the band points of the family and stays 0.00017 below the minimum of the family: the bound falls to $\mathcal{V}_s(A_{\mathrm{M}})$ at $s = 0.778$, while the family reaches it at $s_{\mathrm{e}} = 0.778818$. The margin $2^{-15}$ = 0.0000305 of this part of the theorem is a third of the value at $\frac{311}{400}$.

**The two caps together.** Beyond $\frac{311}{400}$ the proof uses the lemma on three modes with the two caps together (`mode-bounds.md` §4), with its $μ_n$ and $ϱ_n$. Any $μ_n$ gives a bound; with $N = 40$ it is again a lower bound of $\mathsf{F}_{40} + \mathcal{V}_s(A_{\mathrm{M}})$.

*Proof of the theorem for $\frac{311}{400} ≤ s ≤ \frac{973}{1250}$.* As on the range before, with ten anchors of $s$, 0.7775 to 0.7784 in steps of $\frac{1}{10000}$, and a fourth bound at a vertex: that of the last lemma with $N = 40$, with $μ_n$ taken from the minimizers of the bound with $μ_n = 0$ (`mercator-limit-validation.md` §3). A rectangle is accepted when the smallest of the bounds at its four vertices exceeds $2^{-18} + \frac{1}{8} \big(49\,(\ell_b^2 + \ell_c^2) + 740\,\ell_s^2\big)$. All ten covers close. The smallest accepted value after the three losses is $\frac{65825}{2^{34}}$, at the anchor 0.7782, against $2^{-18} = \frac{65536}{2^{34}}$. $\blacksquare$

**Numerically** (`mercator-limit-validation.md` §4), at the band points of the minimizer of the equatorial-pair family and with 40 modes, the bound with three modes coupled, less $\mathcal{V}_s(A_{\mathrm{M}})$, with the smallest eigenvalue and with the Gram matrix, each minimized over the cap coefficients by descents:

| $s$ | 0.7775 | 0.778 | 0.7785 | 0.779 |
|---|---|---|---|---|
| with $\mathsf{q}_n$ | +0.000116 | +0.000016 | −0.000085 | −0.000187 |
| with the Gram matrix | +0.000230 | +0.000129 | +0.000028 | −0.000073 |
| $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ | +0.000266 | +0.000166 | +0.000065 | −0.000037 |

With the Gram matrix the bound stays 0.00004 below the minimum of the family, which is the truncation to 40 modes; six coupled modes in place of three add 0.000006. The enclosure closes at 0.7784 with the margin $2^{-18}$ and fails at 0.7785 with that margin. Beyond, the class is treated around the minimizer of the family, in `identification.md`.

## 5. Three cone points in the band

The configurations of this class, the function $\mathsf{E}_n$, the projection $Π_{\mathsf{E}_n}$ onto its line, the numbers $\mathsf{G}^{(n)}_{jl}$ and $\mathsf{D}_n$ and the bound $\mathcal{L}^{\mathrm{P}}_{s,3,N}$ are those of the lemma on the projection with one cone point in a cap (`mode-bounds.md` §5), called the lemma in this section.

*Theorem (three cone points in the band).* For $\frac{13}{20} ≤ s ≤ \frac{77}{100}$ and every p2 configuration with three cone points in the closed band and the fourth in a cap,

$$\mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}}) ≥ \frac{73325}{2^{28}} > 0.00027,$$

and for $\frac{18}{25} ≤ s ≤ \frac{77}{100}$ the difference exceeds $2^{-10}$. For $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ and the same configurations it exceeds $2^{-12}$.

*Proof for $s ≤ \frac{18}{25}$.* By the lemma with $N = 5$ and the enclosure of `mercator-limit-validation.md` §3: on each of ten slabs of $s$ of width $\frac{1}{200}$ up to $\frac{7}{10}$, five of width $\frac{1}{500}$ up to $\frac{71}{100}$ and ten of width $\frac{1}{1000}$ beyond, a lower bound of $\mathcal{L}^{\mathrm{P}}_{s,3,5}$ on every box of a cover of the three $ξ_j$ and of $(θ, ψ)$, less an upper bound of $\mathcal{V}_s(A_{\mathrm{M}})$ at the upper end of the slab, where $\mathcal{V}_s(A_{\mathrm{M}})$ is largest. The lower bound on a box rests on three inequalities. First, for a step function $e$ of the phase with $0 < e ≤ \mathsf{E}_n$ on the slab, multiplication by $e / \mathsf{E}_n ≤ 1$ does not increase a norm, so for every complex $a$, $\lVert \mathsf{B}_n + a \mathsf{E}_n \rVert ≥ \lVert \sum_j e^{\mathrm{i} n λ_j} v_j + a e \rVert$ with $v_j = (e / \mathsf{E}_n)\,r_j^n$, and the infimum over $a$ gives $\lVert (1 - Π_{\mathsf{E}_n})\,\mathsf{B}_n \rVert ≥ \lVert P \sum_j e^{\mathrm{i} n λ_j} v_j \rVert$ with the projection $P$ off $e$. Second, for real step functions $m_j$ with $\lVert v_j - m_j \rVert ≤ d_j$ on the box, and anchors $θ_0, ψ_0$ within $\frac{π}{96}$ of $θ, ψ$,

$$\Big\lVert P \sum_j e^{\mathrm{i} n λ_j} v_j \Big\rVert ≥ \Big\lVert \sum_j e^{\mathrm{i} n λ_j^0} P m_j \Big\rVert - \sum_j d_j - \frac{n π}{96} \big(\lVert P m_2 \rVert + \lVert P m_3 \rVert\big),$$

by the triangle inequality, $\lVert P \rVert ≤ 1$ and $\lvert e^{\mathrm{i} x} - e^{\mathrm{i} y} \rvert ≤ \lvert x - y \rvert$; the first norm on the right is computed exactly from the Gram matrix of the step functions. Third, the same with the projection off the constants for the zonal term. A step function that is constant on panels of equal probability, within $d_p$ of a field on panel $p$ for all parameters of the box, is within $(\sum_p d_p^2 / P_0)^{1/2}$ of it in norm, $P_0$ being the number of panels. $\blacksquare$

**A finite sum with the cap coefficient fixed.** Beyond $\frac{18}{25}$ the bound of the lemma with $N = 20$ is evaluated at the vertices of a cover and carried into its cells as in §4. $\mathsf{Z}$ ranges over the closed unit disk, and at every $s$ every number of the disk is the coefficient of a position of the cap point. Let $U_j = \arcsin ξ_j$, $f_3 = \frac{1}{4} \sum_{j=1}^{3} \lvert T - t_j \rvert - \frac{1}{4} T - \ln\cosh T$, $\mathsf{S}_n = \mathsf{B}_n + \mathsf{Z}^n \mathsf{E}_n$, and

$$\mathsf{F}_{20}(s, U_1, U_2, U_3, θ, ψ, \mathsf{Z}) = \operatorname{Var} f_3 + \sum_{n=1}^{20} \frac{\lVert \mathsf{S}_n \rVert^2}{8 n^2} - \mathcal{V}_s(A_{\mathrm{M}}), \qquad \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}}) ≥ \mathsf{F}_{20} ≥ \mathcal{L}^{\mathrm{P}}_{s,3,20} - \mathcal{V}_s(A_{\mathrm{M}}),$$

the second inequality by the proof of the lemma, mode by mode.

*Lemma (second derivatives of the finite sum, three band points).* For $\frac{18}{25} ≤ s ≤ \frac{77}{100}$, all phases, all $θ, ψ$ and all $\mathsf{Z}$ of the closed unit disk,

$$\partial_{U_j}^2 \mathsf{F}_{20} ≤ 80 \quad (j = 1, 2, 3), \qquad \partial_s^2 \mathsf{F}_{20} ≤ 1200,$$

the first as distributions in the phase, each with the other arguments fixed. For $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ the same holds with 32 and 860.

*Proof.* Let first $s ≤ \frac{77}{100}$. As for the lemma of §4, with the bounds on $T$ and its derivatives from there. In a band phase one function of $\mathsf{S}_n$ varies, $\lvert \mathsf{S}_n \rvert ≤ 4$, and the sum over $n ≤ 20$ of $\frac{5}{4} + \frac{8}{n} + \frac{2}{π n}$ is below $25 + (8 + \frac{2}{π})\,3.6 < 57$. $\lvert f_3 \rvert < 2$: the three distances contribute between 0 and $\frac{3}{4} · 2.06$, the linear term at most $\frac{1.03}{4}$ in modulus, and $-\ln\cosh T$ between $-0.5$ and 0. The derivatives of $f_3$ in $U_j$ are those of $f_2$, so the variance contributes less than 18. In $s$, the four functions of $\mathsf{S}_n$ are as in §4, $e^{-nd}$ with $d = β - T$ for the cap, and the modes contribute less than 760. The distances have first and second derivatives in $s$ of modulus at most 5 and 20, so $\lvert \partial_s f_3 \rvert ≤ \frac{3}{4} · 5 + \frac{2.5}{4} + 2.5 < 7$ and $\lvert \partial_s^2 f_3 \rvert ≤ \frac{3}{4} · 20 + \frac{10}{4} + 2.5^2 + 10 < 34$, and the variance contributes at most $2 · 49 + 8 · 34 = 370$. $\mathcal{V}_s(A_{\mathrm{M}})$ is convex.

*Up to $\frac{779}{1000}$.* Here $\lvert \partial_U T \rvert ≤ \mathsf{a} = \frac{1}{2 \sqrt{1 - s^2}} < 0.7975$ and, since $0 < 2 s^2 - 1 < s^2$, $\lvert \partial_U^2 T \rvert ≤ \mathsf{b} = \frac{s^3}{(1 - s^2)^2} < 3.06$ as in §4. In a band phase the mode $n$ contributes at most $\frac{5}{4} \mathsf{a}^2 + \frac{1}{n} (\mathsf{b} + \frac{2 \mathsf{a}}{π})$, and the sum over $n ≤ 20$ is below $20 · 0.7951 + 3.57 · 3.6 < 28.8$. The values of $f_3$ lie in an interval of length $2 \operatorname{artanh} s + \ln\cosh\operatorname{artanh} s < 2.56$: the three distances take up to $\frac{3}{2} \operatorname{artanh} s$, the linear term $\frac{1}{2} \operatorname{artanh} s$ and the last term $\ln\cosh\operatorname{artanh} s$. So the zonal function contributes less than $\frac{\mathsf{a}^2}{8} + 2 · 1.28 · \frac{\mathsf{b}}{4} + \frac{2.56\,\mathsf{a}}{π} < 0.08 + 1.99 + 0.67$, by the three steps of §6, and the second derivative in a phase is below 32. In $s$, $\lvert \partial_s T \rvert < 2.55$, $\lvert \partial_s^2 T \rvert < 10.1$ and the two Lipschitz constants of §4 are 5.25 and 46.7, below 6 and 100, so the modes contribute at most $380 \sum_{n ≤ 20} n^{-2} < 607$. With $\lvert \tanh T \rvert ≤ s$, $\lvert \partial_s f_3 \rvert < \frac{3}{4} · 2 · 2.55 + \frac{2.55}{4} + 0.779 · 2.55 < 6.5$ and $\lvert \partial_s^2 f_3 \rvert < \frac{3}{4} · 2 · 10.1 + \frac{10.1}{4} + 2.55^2 + 0.779 · 10.1 < 32.1$, so the variance contributes less than $2 · 6.5^2 + 2 · 2.56 · 32.1 < 249$, and the second derivative in $s$ is below 860. $\blacksquare$

The lemma on the two angles on a mesh is in `mode-bounds.md` §5.

*Proof of the theorem for $\frac{18}{25} ≤ s ≤ \frac{77}{100}$.* By the reflection in the equator the cap point is in the north, and by the order of the points $U_1 ≤ U_2 ≤ U_3$. Sixteen anchors of $s$ bound 15 slabs: six of width $\frac{1}{200}$ from 0.720 to 0.750, four of $\frac{1}{400}$ to 0.760 and five of $\frac{1}{500}$ to 0.770. At each anchor the enclosure of `mercator-limit-validation.md` §3 covers the ordered triples of phases by boxes with vertices on the grid of step $\frac{π}{2048}$. At a vertex it bounds $\mathcal{L}^{\mathrm{P}}_{s,3,20} - \mathcal{V}_s(A_{\mathrm{M}})$ from below for all $(θ, ψ)$ by the second lemma; the bound does not depend on the cap point, nor on the assignment of the three phases to the three longitudes. A box with sides $\ell_1, \ell_2, \ell_3$, at an anchor whose two slabs have width at most $\ell_s$, is accepted when the bound at each of its eight vertices exceeds

$$2^{-10} + \tfrac{1}{8} \big(80\,(\ell_1^2 + \ell_2^2 + \ell_3^2) + 1200\,\ell_s^2\big).$$

The chord inequality for $\mathsf{F}_{20}$ in the three phases, with $θ$, $ψ$ and $\mathsf{Z}$ fixed, gives $\mathsf{F}_{20} > 2^{-10} + \frac{1200}{8} \ell_s^2$ at each anchor for all phases, and in $s$ between the two anchors of a slab, $\mathsf{F}_{20} > 2^{-10}$ on the slab. All 16 covers close. The smallest accepted value after the losses is $\frac{1048577}{2^{30}}$, at the anchor 0.7575, against $2^{-10} = \frac{1048576}{2^{30}}$. $\blacksquare$

*Proof of the theorem for $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$.* As on the previous range, with eleven anchors of $s$: 0.770 to 0.778 in steps of $\frac{1}{1000}$, then 0.7785 and 0.779. On the same grid of the phases a box is accepted when the bound at each of its eight vertices exceeds

$$2^{-12} + \tfrac{1}{8} \big(32\,(\ell_1^2 + \ell_2^2 + \ell_3^2) + 860\,\ell_s^2\big),$$

with the constants of the lemma for this range. All eleven covers close. The smallest accepted value after the losses is $\frac{262148}{2^{30}}$, at the anchors 0.773 and 0.7785, against $2^{-12} = \frac{262144}{2^{30}}$. $\blacksquare$

**Numerically** (`mercator-limit-validation.md` §4), the smallest value of $\mathcal{L}^{\mathrm{P}}_{s,3,N} - \mathcal{V}_s(A_{\mathrm{M}})$ over the band points and the two angles, by 40 descents for each entry, is attained at three equal ordinates, $ξ$ from −0.31 to −0.34, with longitudes 120° apart, the band points of the pole–triangle family:

| $s$ | 0.65 | 0.675 | 0.70 | 0.72 | 0.74 | 0.76 | 0.7788 |
|---|---|---|---|---|---|---|---|
| $N = 5$ | +0.01727 | +0.01468 | +0.01163 | +0.00879 | +0.00552 | +0.00173 | −0.00241 |
| $N = 20$ | +0.02122 | +0.01846 | +0.01525 | +0.01230 | +0.00892 | +0.00503 | +0.00080 |

With 20 modes the bound stays above $\mathcal{V}_s(A_{\mathrm{M}})$ up to $s_{\mathrm{e}}$ in floating point, 0.0004 below the minimum of the pole–triangle family there. The margin of the first part of the theorem, 0.00027 where the smallest value of the bound is 0.0116, is what the cover of the enclosure leaves. With 20 modes the smallest value is 0.002854 at $s = 0.77$ and 0.003029 at the inclination 50.2842° of `fleet-optimum.md`, by 30 descents, where five modes give −0.00039 and −0.00022 at $ξ_j = -0.335$. Beyond, it is 0.001703 at $s = 0.775$, 0.000991 at 0.778, 0.000794 at $s_{\mathrm{e}}$ and 0.000750 at 0.779, at $ξ_j = -0.335$ to $-0.336$, against the margin $2^{-12}$ = 0.000244 of the last part of the theorem.

## 6. Four cone points in the band

The configurations of this class and the truncation $\mathcal{V}^{(N)}_s$ of the variance to the modes up to $N$ are those of `mode-bounds.md` §6.

*Theorem (four cone points in the band).* For $\frac{13}{20} ≤ s ≤ \frac{77}{100}$ and every p2 configuration with all four cone points in the closed band,

$$\mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}}) ≥ \frac{1048579}{2^{28}} > \frac{1}{256},$$

and for $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$, a range that contains $s_{\mathrm{e}}$, the difference exceeds $\frac{1}{256}$.

*Proof for $s ≤ \frac{77}{100}$.* By the truncation with $N = 4$ and the enclosure of `mercator-limit-validation.md` §3: on each slab of $s$, seven of width $\frac{1}{100}$ up to $\frac{18}{25}$, six of width $\frac{1}{200}$ up to $\frac{3}{4}$, seven of width $\frac{1}{500}$ up to $\frac{191}{250}$ and six of width $\frac{1}{1000}$ up to $\frac{77}{100}$, a lower bound of $\mathcal{V}^{(4)}_s$ on every box of a cover of the ordered ordinates, valid for all longitudes, less an upper bound of $\mathcal{V}_s(A_{\mathrm{M}})$ at the upper end of the slab. The lower bound on a box rests on three steps.

*Step functions.* Let $m_{jn} ≥ 0$ be step functions of the phase with $\lVert r_j^n - m_{jn} \rVert ≤ e_{jn}$ on the box. On the direct sum of the four mode spaces with the squared norm $\sum_n \lVert \cdot \rVert^2 / (8 n^2)$, the cone point $j$ contributes the vector $(r_j^n e^{\mathrm{i} n λ_j})_n$, within $d_j = (\sum_n e_{jn}^2 / (8 n^2))^{1/2}$ of $(m_{jn} e^{\mathrm{i} n λ_j})_n$. With

$$F(λ) = \sum_{n=1}^{4} \frac{1}{8 n^2} \Big\lVert \sum_j m_{jn} e^{\mathrm{i} n λ_j} \Big\rVert^2,$$

the triangle inequality gives $\frac{1}{8} \sum_{n ≤ 4} \lVert \mathsf{B}_n \rVert^2 / n^2 ≥ \big[\sqrt{F(λ)} - \sum_j d_j\big]_+^2$. The zonal term is bounded in the same way, after the projection off the constants.

*The longitudes.* With $G_{jl,n} = \mathbb{E}[m_{jn} m_{ln}] ≥ 0$,

$$F(λ) = \sum_{n,j} \frac{G_{jj,n}}{8 n^2} + \sum_{j < l} \sum_{n=1}^{4} \frac{G_{jl,n}}{4 n^2} \cos n(λ_j - λ_l), \qquad \Big\lvert \frac{\partial^2 F}{\partial λ_j^2} \Big\rvert ≤ \tfrac{1}{4} \sum_{l ≠ j} \sum_n G_{jl,n} \quad (j = 2, 3, 4).$$

On a periodic grid of step $\frac{2π}{M}$ in each free longitude, linear interpolation in one coordinate errs by at most $\frac{1}{8} (\frac{2π}{M})^2 \sup \lvert \partial^2 F / \partial λ_j^2 \rvert$, and it does not increase a supremum; so the interpolation in the three coordinates in turn errs by at most the sum of the three errors. Its value at a point is a convex combination of the values at the eight vertices of the cell. Hence, on the whole torus,

$$F(λ) ≥ \min_{\text{vertices of the grid}} F - \frac{π^2}{8 M^2} \sum_{j=2}^{4} \sum_{l ≠ j} \sum_{n=1}^{4} G_{jl,n}.$$

*The grid.* The minimum over the $M^3$ vertices is computed exactly, in integer arithmetic, from tables of the six pair sums; reversing the three longitudes together leaves $F$ unchanged, so one of them runs over half of its values. $\blacksquare$

**Numerically** (`mercator-limit-validation.md` §4), the smallest value of $\mathcal{V}^{(N)}_s - \mathcal{V}_s(A_{\mathrm{M}})$ over the four ordinates and the three longitudes, by 60 descents for each entry, is attained at two pairs of cone points at $\pm ξ$ whose longitudes alternate at steps of 90°, a member of the two-ring family:

| $s$ | 0.65 | 0.675 | 0.70 | 0.74 | 0.7788 |
|---|---|---|---|---|---|
| $N = 4$ | +0.02806 | +0.02640 | +0.02421 | +0.01913 | +0.01167 |
| $N = 12$ | +0.03078 | +0.02924 | +0.02725 | +0.02236 | +0.01483 |
| $ξ$, $N = 4$ | 0.175 | 0.225 | 0.281 | 0.372 | 0.443 |

**The proof for $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$, and a second proof for $\frac{18}{25} ≤ s ≤ \frac{77}{100}$,** by the scheme of §4 and §5 and a program written separately (`mercator-limit-validation.md` §3). Let $U_j = \arcsin ξ_j$ and

$$\mathsf{F}_4(s, U_1, \ldots, U_4, λ_2, λ_3, λ_4) = \mathcal{V}^{(4)}_s - \mathcal{V}_s(A_{\mathrm{M}}) = \operatorname{Var} f + \sum_{n=1}^{4} \frac{\lVert \mathsf{B}_n \rVert^2}{8 n^2} - \mathcal{V}_s(A_{\mathrm{M}}) ≤ \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}}).$$

*Lemma (second derivatives of the finite sum, four band points).* For $\frac{18}{25} ≤ s ≤ \frac{77}{100}$, all phases and all longitudes,

$$\partial_{U_j}^2 \mathsf{F}_4 ≤ 13 \quad (j = 1, \ldots, 4), \qquad \partial_s^2 \mathsf{F}_4 ≤ 820,$$

the first as distributions in the phase, each with the other arguments fixed. For $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ the same holds with 14 and 830.

*Proof.* Let first $s ≤ \frac{77}{100}$. With $T(s, U) = \operatorname{artanh}(s \sin U)$ and $x = s \sin U$, as in §4, $\lvert \partial_U T \rvert ≤ \mathsf{a} = \frac{1}{2 \sqrt{1 - s^2}} < 0.7837$. Further $\partial_U^2 T = \frac{s \sin U\,(2 s^2 - 1 - x^2)}{(1 - x^2)^2}$, and $0 < 2 s^2 - 1 < s^2$ gives $\lvert 2 s^2 - 1 - x^2 \rvert ≤ s^2$, so $\lvert \partial_U^2 T \rvert ≤ \mathsf{b} = \frac{s^3}{(1 - s^2)^2} < 2.76$.

*A band phase.* Only $r_j^n$ depends on $U_j$: off $U = U_j$ its first and second derivatives have modulus at most $n \mathsf{a}$ and $n^2 \mathsf{a}^2 + n \mathsf{b}$, and at $U = U_j$ the first derivative jumps by at most $2 n \mathsf{a}$. With $\lvert \mathsf{B}_n \rvert ≤ 4$ the second derivative of $\lVert \mathsf{B}_n \rVert^2$ is at most $2 n^2 \mathsf{a}^2 + 8 (n^2 \mathsf{a}^2 + n \mathsf{b}) + \frac{16 n \mathsf{a}}{π}$; divided by $8 n^2$ this is $\frac{5}{4} \mathsf{a}^2 + \frac{1}{n} (\mathsf{b} + \frac{2 \mathsf{a}}{π}) < 0.768 + \frac{3.26}{n}$, and the sum over $n ≤ 4$ is below 9.87. For the zonal function, $\partial_{U_j} f = \pm\frac{1}{4} \partial_U T(U_j)$ on the two sides of $U = U_j$, so $2 \operatorname{Var}(\partial_{U_j} f) ≤ \frac{\mathsf{a}^2}{8} < 0.08$; $\lvert \partial_{U_j}^2 f \rvert ≤ \frac{\mathsf{b}}{4}$ off $U = U_j$, and $f$ takes its values in an interval of length $2 \operatorname{artanh} s + \ln\cosh \operatorname{artanh} s < 2.6$, so its standard deviation is at most 1.3 and $2 \operatorname{Cov}(f, \partial_{U_j}^2 f) ≤ 2 · 1.3 · \frac{\mathsf{b}}{4} < 1.80$; the jump of $\partial_{U_j} f$ contributes $\frac{1}{π} \partial_U T(U_j)\,(f(U_j) - \mathbb{E} f) ≤ \frac{2.6\,\mathsf{a}}{π} < 0.65$. Together $9.87 + 0.08 + 1.80 + 0.65 < 13$.

*The inclination.* As in the lemma of §4, each of the four functions of the mode $n$ has derivatives in $s$ of modulus at most 3 and 86, so the modes contribute at most $\frac{2 · 12^2 + 8 · 344}{8} \sum_{n ≤ 4} n^{-2} < 542$. With four distances, $\lvert \partial_s f \rvert ≤ 5 + 1.9 < 7$ and $\lvert \partial_s^2 f \rvert < 20 + 14 = 34$, and the variance contributes at most $2 · 49 + 2 · 2.6 · 34 < 275$. $\mathcal{V}_s(A_{\mathrm{M}})$ is convex.

*Up to $\frac{779}{1000}$.* The same steps with $\mathsf{a} < 0.7975$ and $\mathsf{b} < 3.06$: the range of $f$ has length below 2.56; the modes contribute less than $4 · 0.7951 + 3.57 \sum_{n ≤ 4} \frac{1}{n} < 10.62$ to the second derivative in a phase and the zonal function less than $0.08 + 1.99 + 0.67$, together below 14. In $s$, $\lvert \partial_s T \rvert < 2.55$ and $\lvert \partial_s^2 T \rvert < 10.1$, and the two Lipschitz constants of §4 are 5.25 and 46.7, below 6 and 100, so the modes contribute less than 542 as before; $\lvert \partial_s f \rvert < 2 · 2.55 + 0.779 · 2.55 < 7.1$ and $\lvert \partial_s^2 f \rvert < 2 · 10.1 + 2.55^2 + 0.779 · 10.1 < 34.6$, so the variance contributes less than $2 · 7.1^2 + 2 · 2.6 · 34.6 < 281$. $\blacksquare$

*The longitudes.* At fixed $s$ and phases, $\mathsf{F}_4 = z + \sum_{j < l} L_{jl}(λ_j - λ_l)$ with $λ_1 = 0$, $L_{jl}(x) = \sum_{n=1}^{4} \frac{\mathsf{G}^{(n)}_{jl}}{4 n^2} \cos n x$ and $\mathsf{G}^{(n)}_{jl} = \mathbb{E}[r_j^n r_l^n] ≥ 0$. The second derivative in $λ_j$ is at most $C_j = \frac{1}{4} \sum_{l ≠ j} \sum_n \mathsf{G}^{(n)}_{jl}$, so on a cell of side $η$ of a mesh of the three longitudes $\mathsf{F}_4$ is at least its smallest value at the eight corners less $\frac{1}{8} (C_2 + C_3 + C_4)\,η^2$, by the chord inequality in the three longitudes in turn.

*Second proof of the theorem on this range.* By the order of the points and the reflection in the equator, $U_1 ≤ U_2 ≤ U_3 ≤ U_4$ and $U_1 + U_2 + U_3 + U_4 ≥ 0$. Eleven anchors $s = 0.720, 0.725, \ldots, 0.770$ bound ten slabs of width $\frac{1}{200}$. At each anchor the program of `mercator-limit-validation.md` §3 covers these quadruples of phases by boxes with vertices on the grid of step $\frac{π}{256}$, bounds $\mathsf{F}_4$ at a vertex from below for all longitudes, and accepts a box with sides $\ell_1, \ldots, \ell_4$ when the bound at each of its 16 vertices exceeds

$$\tfrac{1}{256} + \tfrac{1}{8} \big(13\,(\ell_1^2 + \ell_2^2 + \ell_3^2 + \ell_4^2) + 820\,(\tfrac{1}{200})^2\big).$$

The chord inequality in the four phases, with the longitudes fixed, and then in $s$ gives $\mathsf{F}_4 > \frac{1}{256}$ on every slab. All eleven covers close.

For $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ four anchors, $s = 0.770, 0.773, 0.776, 0.779$, bound three slabs of width $\frac{3}{1000}$, and a box is accepted against $\frac{1}{256} + \frac{1}{8} \big(14 \sum_j \ell_j^2 + 830\,(\frac{3}{1000})^2\big)$. The four covers close. $\blacksquare$

The class with four cone points in the band is far from Mercator on the whole range between $\frac{13}{20}$ and $s_{\mathrm{e}}$, and the truncation with four modes shows it in floating point. The margin of the theorem is the threshold $\frac{1}{256}$ at which the enclosure stops refining; the smallest value of $\mathsf{F}_4$ is 0.0220 at $s = 0.72$, 0.0136 at 0.77 and 0.0116 at 0.779.

## 7. Scope

All statements concern four cone points of weight $\frac{1}{2}$ under $μ_i$ for a non-equatorial orbit.

- **Up to 40.54°, §2.** The statement rests on interval arithmetic: an enclosure at $s = \frac{59}{100}$ and one over each of $[\frac{59}{100}, \frac{61}{100}]$, $[\frac{61}{100}, \frac{31}{50}]$ and $[\frac{31}{50}, \frac{13}{20}]$, each by two programs, together with the classification. The bounds enclosed are proved in `mode-bounds.md` §2 and §3. For $s ≤ \frac{113}{200}$ the statement is also the theorem of `classification.md` §2, which is proved by hand up to $\frac{3}{10}$. Numerical: the smallest values of the bounds quoted in §2 and the values of `mercator-limit-validation.md` §2 in floating point.
- **Proved:** the lemmas on the second derivatives of the three finite sums, and the inequalities behind the enclosures of §4 to §6; the bounds enclosed are proved in `mode-bounds.md` §4 to §6.
- **Resting on two programs written separately:** the margin $\frac{1}{256}$ of §6 on $[\frac{18}{25}, \frac{77}{100}]$, on 11622094 boxes in ball and integer arithmetic with a search in C, and on 2782106 boxes at eleven anchors with tables in ball arithmetic and a cover in binary64 with an a priori bound of the rounding.
- **Resting on one program each:** the margin $\frac{1}{256}$ of §6 on $[\frac{77}{100}, \frac{779}{1000}]$, on 1582684 boxes at four anchors, by the second of the two programs above; the margin of §4 on 3460526, 8903763 and 443487 boxes for the three parts of the range up to $\frac{18}{25}$, on 352644 rectangles at 26 anchors up to $\frac{77}{100}$, in ball arithmetic and outward binary64 intervals, and on 99919 rectangles at 16 anchors up to $\frac{311}{400}$ by the same program with nine replacements, among them the bound on three modes, whose search over the disk is in binary64 with an a priori bound of the rounding, and on 74447 rectangles at ten anchors up to $\frac{973}{1250}$ with the two caps coupled; the margin of §5 on 770284335, 612564750 and 5896144515 boxes up to $\frac{18}{25}$, in ball and integer arithmetic, on 10244357 boxes at 16 anchors up to $\frac{77}{100}$ and on 2121518 boxes at eleven anchors up to $\frac{779}{1000}$, in ball arithmetic and outward binary64 intervals, the last by the program of the range before with three parameters replaced; the margin of §6 on 134829, 72259 and 114406 boxes of the ordinates up to $\frac{18}{25}$, each for all longitudes, in ball and integer arithmetic with a search in C.
- **Numerical:** the survey of §3, the paragraphs of §4 to §6 marked as numerical or as in floating point, and the right columns of the tables of `mercator-limit-validation.md` §4.

The note does not treat other signatures, the mean or maximum over a fleet, or the equatorial orbit. The assumptions of the occupancy measure are inherited: an ideal circular orbit, and no bound on the difference between a finite track and $μ_i$. The questions left open are in `open-questions.md`.
