# A p2 configuration with a smaller variance than Mercator: attainment from 51.27°

Companion note to `report.md`. By `classification.md` the infimum of the variance over p2 configurations is attained exactly when some p2 configuration has variance at most that of Mercator. This note gives an explicit p2 configuration whose variance is below that of Mercator from 51.27° to 56.10°, and with it the attainment of the infimum from 51.27° on. `equatorial-pair-family.md` treats the family to which the configuration belongs.

## Result

Let $μ_i$ be the occupancy measure of a non-equatorial orbit of effective inclination $ι$, $s = \sin ι$, and let $\mathcal{V}_s(A)$ be the variance of $\ln k$ for four cone points $A = (A_1, \dots, A_4)$ of weight $\frac{1}{2}$, not necessarily distinct. Mercator is the configuration $A_{\mathrm{M}}$ with two cone points at each pole, and its variance is $\mathcal{V}_s(A_{\mathrm{M}}) = \frac{1}{2} \mathrm{Li_2}(\tan^4\frac{ι}{2})$.

- For $ι ≥ 51.27°$ ($s ≥ \frac{39}{50}$) an optimal p2 configuration exists and every minimizer has four distinct points. Below the transition of the two-ring family, which lies between 54.58° and 56.10°, this is shown by an explicit p2 configuration outside that family with a smaller variance than Mercator (§2); from the transition on, by the minimum of the family (`classification.md` §4). The final range of the attainment, from 51.15° on, is that of `identification.md`.

The comparison of the explicit configuration with Mercator rests on interval arithmetic: one enclosure of its variance and 20 of a derivative, each by two programs (§4). The attainment uses in addition the classification of `classification.md` §4 and, through $s_{\mathrm{a}} < \frac{83}{100}$, the certificates of `two-ring-family.md` §6 and §7.

## 1. Prerequisites

The note uses the following, by section of the note cited.

- `occupancy-covariance-kernel.md` §3, §4: for a cone point $a$ with $y_a = a \cdot z$ and a point of the track with $X = s \sin U$, $C_a = 1 - X y_a + \lvert X - y_a \rvert$ and $r_a = \sqrt{(1 - X^2)(1 - y_a^2)}\,/\,C_a$, with $r_a = 0$ for a cone point at a pole; the kernel $K(a, b) = \operatorname{Cov}[\ln C_a, \ln C_b] + 2\,\mathbb{E} \operatorname{Re} \mathrm{Li_2}(r_a r_b e^{\mathrm{i}(λ_a - λ_b)})$.
- `occupancy-covariance-kernel.md` §5, §8: the Mercator ordinates $T = \operatorname{artanh} X$ of the track and $t_a = \operatorname{artanh} y_a$ of a cone point, with $r_a = e^{-\lvert T - t_a \rvert}$ and $\ln C_a = \lvert T - t_a \rvert - \ln\cosh T - \ln\cosh t_a$; the density $h_i$ of $T$ on $\lvert T \rvert < β = \operatorname{artanh} s$; the variance $\mathcal{V}_s(A_{\mathrm{M}})$ of Mercator.
- `two-ring-family.md` §7: the variance $\hat{F}(s, ω)$ of the member of phase $ω$ of the two-ring family, and the bound $\partial_s \hat{F}(s, ω) ≤ \frac{\ln 2}{4} + \frac{1}{10 s}$ for $s ≥ \frac{163}{200}$ and $\sin ω < \frac{7}{10}$; the derivative $\frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}}) = -2 \ln(1 - q^4)\,/\,(s \sqrt{1 - s^2})$, $q = \tan\frac{ι}{2}$, increasing for $s^2 ≥ \frac{1}{2}$.
- `closure.md` §2: the variance $\mathcal{V}_s$ on the generalized configurations, as the variance of the zonal field plus the sum over the modes in longitude.
- `classification.md` §4: a minimizer is Mercator or a p2 configuration.
- `mercator-limit.md` §2: Mercator is the only minimizer for $s ≤ \frac{13}{20}$; used in the table of ranges alone.

For the polar orbit, $s = 1$, the density of $T$ is $\frac{1}{π} \operatorname{sech} T$ on the whole line and the band is the sphere without its poles. The equatorial orbit is excluded.

## 2. The configuration and the attainment

Below the transition of the two-ring family no member of that family has a variance as small as Mercator's (`two-ring-family.md` §7). This section gives a p2 configuration outside the family that does, from $s = \frac{39}{50}$ on.

**The configuration.** Let $\cos θ_0 = \frac{2}{5}$ and $\sin φ_0 = \frac{15}{16}$, both angles in the first quadrant, and let $A_\ast$ have its cone points at latitude and longitude

$$(0,\ θ_0), \qquad (0,\ -θ_0), \qquad (φ_0,\ π), \qquad (-φ_0,\ π):$$

two on the equator at longitudes $\pm 66.42°$ and two at latitudes $\pm 69.64°$ on the opposite meridian. The four points are distinct, and for $s < \frac{15}{16}$ the last two lie in the caps outside the band. $A_\ast$ is symmetric under the reflection in the equator and under the reflection in the plane of that meridian. It is not a member of the two-ring family, whose rings carry two cone points each on opposite meridians.

Let $Z = \lvert \sin U \rvert$, $x = sZ$, $R = \frac{1 - x}{1 + x} = e^{-2\lvert T \rvert}$ and $ϱ = e^{-\operatorname{artanh}(15/16)} = \frac{1}{\sqrt{31}}$. For $c$ in $[-1, 1]$ write

$$\mathrm{D}(r, c) = \operatorname{Re} \mathrm{Li_2}\big(r\,e^{\mathrm{i} \arccos c}\big) = \sum_{n ≥ 1} \frac{T_n(c)}{n^2}\,r^n,$$

with $T_n$ the Chebyshev polynomials, so that $\mathrm{D}(r, 1) = \mathrm{Li_2}(r)$.

*Claim.* For $0 < s < \frac{15}{16}$,

$$\begin{aligned}
\mathcal{V}_s(A_\ast) = {} & \operatorname{Var} f_\ast + \tfrac{1}{4}\,\mathbb{E}\big[\mathrm{Li_2}(R) + \mathrm{D}(R, -\tfrac{17}{25})\big] + \tfrac{1}{8}\,\mathbb{E}\big[\mathrm{Li_2}(ϱ^2 / R) + \mathrm{Li_2}(ϱ^2 R)\big] \\
& + \tfrac{1}{4}\,\mathrm{Li_2}(ϱ^2) + \tfrac{1}{2}\,\mathrm{D}(ϱ, -\tfrac{2}{5}) + \tfrac{1}{2}\,\mathbb{E}\,\mathrm{D}(ϱ R, -\tfrac{2}{5}), \qquad f_\ast = \tfrac{3}{4} \ln(1 + x) + \tfrac{1}{4} \ln(1 - x).
\end{aligned}$$

*Proof.* By the reflection in the equator it suffices to take $T ≥ 0$, where $\tanh T = x$. With $t_c = \operatorname{artanh}\frac{15}{16}$ the ordinate of the northern cap point, the zonal field is $\frac{1}{4} [2T + (t_c - T) + (t_c + T)] - \ln\cosh T = \frac{1}{2} \operatorname{artanh} x + \frac{1}{2} \ln(1 - x^2)$ up to a constant, which is $f_\ast$. The radii are $\sqrt{R}$ for the two equatorial points, $ϱ / \sqrt{R}$ for the northern and $ϱ \sqrt{R}$ for the southern one. In $\frac{1}{8} \sum_{j,l} \mathbb{E} \operatorname{Re} \mathrm{Li_2}(u_j \bar{u}_l)$ the four terms $j = l$ give $\frac{1}{8} [2\,\mathrm{Li_2}(R) + \mathrm{Li_2}(ϱ^2/R) + \mathrm{Li_2}(ϱ^2 R)]$, and each of the six pairs enters with $\frac{1}{4}$: the equatorial pair with product $R$ and $\cos 2θ_0 = -\frac{17}{25}$; the two cap points with product $ϱ^2$ on one meridian; the two pairs of an equatorial point with the northern one with product $ϱ$ and $\cos(π - θ_0) = -\frac{2}{5}$; and the two with the southern one with product $ϱ R$ and the same cosine. ∎

*Theorem (a better configuration).* For $\frac{39}{50} ≤ s ≤ \frac{83}{100}$, $\mathcal{V}_s(A_\ast) < \mathcal{V}_s(A_{\mathrm{M}})$.

*Proof.* Let $Δ_\ast(s) = \mathcal{V}_s(A_\ast) - \mathcal{V}_s(A_{\mathrm{M}})$. At $s = \frac{39}{50}$, $Δ_\ast < -7.5 \times 10^{-5}$ by interval enclosure of the formula above (§4). For larger $s$, split $Δ_\ast$ into two parts. The coefficients $(1 + T_n(c)) / n^2$ of $\mathrm{Li_2}(R) + \mathrm{D}(R, c)$ are nonnegative and $R$ decreases in $s$ for every $Z$, so $\frac{1}{4} \mathbb{E}[\mathrm{Li_2}(R) + \mathrm{D}(R, -\frac{17}{25})] + \frac{1}{8} \mathbb{E}\,\mathrm{Li_2}(ϱ^2 R)$ is nonincreasing in $s$. The rest is differentiable in $s$ under the expectation, its arguments $ϱ^2/R ≤ \frac{1}{31} \cdot \frac{1 + s}{1 - s}$ and $ϱ R$ staying away from 1. With $\partial_s R = -\frac{2Z}{(1 + x)^2}$, $\frac{d}{dr} \mathrm{Li_2}(r) = -\frac{\ln(1 - r)}{r}$ and $\partial_r \mathrm{D}(r, c) = -\frac{\ln(1 - 2cr + r^2)}{2r}$, its derivative is

$$2 \operatorname{Cov}(f_\ast, d_\ast) - \mathbb{E}\,\frac{Z \ln(1 - ϱ^2/R)}{4 (1 - x^2)} + \mathbb{E}\,\frac{Z \ln(1 + \frac{4}{5} ϱ R + ϱ^2 R^2)}{2 (1 - x^2)} - \frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}}), \qquad d_\ast = \partial_s f_\ast = \frac{Z (\frac{1}{2} - x)}{1 - x^2},$$

and it is below $-0.133$ on $[\frac{39}{50}, \frac{83}{100}]$, by interval enclosure on 20 equal intervals of $s$ (§4). Hence $Δ_\ast$ is strictly decreasing there, and negative. ∎

*Theorem (attainment from $\frac{39}{50}$).* For $\frac{39}{50} ≤ s ≤ 1$, that is $ι ≥ 51.27°$, every minimizer of $\mathcal{V}_s$ is a p2 configuration, and the infimum of the variance over p2 configurations is attained.

*Proof.* A minimizer is Mercator or a p2 configuration (`classification.md` §4). For $\frac{39}{50} ≤ s ≤ \frac{83}{100}$, $A_\ast$ has a smaller variance than Mercator; for $\frac{83}{100} ≤ s ≤ 1$ the minimum of the two-ring family has, since $s_{\mathrm{a}} < \frac{83}{100}$ (`two-ring-family.md` §7). So Mercator is not a minimizer. ∎

*Corollary.* For $\frac{39}{50} ≤ s < s_{\mathrm{a}}$ no member of the two-ring family is a minimizer of $\mathcal{V}_s$: every member has a variance above $\mathcal{V}_s(A_{\mathrm{M}}) > \mathcal{V}_s(A_\ast)$ there.

The ranges of $s$ and the attainment of the infimum:

| range | infimum of the variance over p2 configurations |
|---|---|
| $0 < s ≤ \frac{13}{20}$, $ι ≤ 40.54°$ | $\mathcal{V}_s(A_{\mathrm{M}})$, not attained; Mercator is the only minimizer (`mercator-limit.md` §2) |
| $\frac{13}{20} < s < \frac{39}{50}$ | not decided in this note; continued in `identification.md` |
| $\frac{39}{50} ≤ s ≤ 1$, $ι ≥ 51.27°$ | attained; every minimizer is a p2 configuration |

$A_\ast$ is a competitor and no claim is made that it is optimal at any inclination. Numerically $Δ_\ast$ vanishes at $s = 0.77945$, 51.21°, which is a property of this configuration and not a threshold of the problem. Its variance stays below that of the minimum of the two-ring family from $s_{\mathrm{a}}$ up to $s = 0.897$, 63.79°, for instance 0.0285 against 0.0407 at $s = 0.83$, and is above it beyond (§4); so numerically the minimum of the two-ring family is not the optimal p2 configuration between $ι_{\mathrm{a}}$ and 63.79°. The family of configurations with two cone points on the equator and two on the opposite meridian, to which $A_\ast$ belongs, is the subject of `equatorial-pair-family.md`, which lowers the bound $\frac{39}{50}$ of the attainment to $\frac{779}{1000}$, 51.17°.

## 3. Evaluation

For §2, `formalization/crossing/check_four_point_competitor.py` encloses the formula for $\mathcal{V}_s(A_\ast)$ at $s = \frac{39}{50}$ on 8192 panels of the phase and the derivative on 20 intervals of $s$ with 1024 panels, in binary64 interval arithmetic with outward steps; the series $\mathrm{D}$ have exact rational Chebyshev coefficients, 256 terms for the equatorial pair and 32 otherwise, with the tails $2 r^{N+1}/N$ for $\mathrm{Li_2} + \mathrm{D}$ and $r^{N+1}/N$ otherwise. `check_competitor.py`, written separately on mpmath interval arithmetic, uses 4096 panels and bounds each term that is monotone in $R$ by its values at the two ends of a panel, and $f_\ast$ through its values at the ends and at $x = \frac{1}{2}$. `numerics/conformal/checks/occupancy_competitor_check.py` evaluates $A_\ast$ with the general evaluation of `closure.md` §7.

## 4. Validation

**The configuration of §2.** Runs of 2026-12-05. `formalization/crossing/result_competitor.txt` is the output of `check_competitor.py`.

| | `check_four_point_competitor.py`, binary64 intervals | `check_competitor.py`, mpmath intervals |
|---|---|---|
| $\mathcal{V}_s(A_\ast)$ at $s = \frac{39}{50}$ | [0.02671193, 0.02675823] | [0.026694740, 0.026775570] |
| $\mathcal{V}_s(A_{\mathrm{M}})$ at $s = \frac{39}{50}$ | 0.026850621780 | 0.026850621780 |
| $\mathcal{V}_s(A_\ast) - \mathcal{V}_s(A_{\mathrm{M}})$ | below −9.239e-5 | in [−1.559e-4, −7.505e-5] |
| derivative of the smooth part on the 20 intervals | below −0.133104 | below −0.133104 |
| time | 1 s | 8 s |

In `numerics/conformal/checks/occupancy_competitor_check.py`, which writes `occupancy_competitor_check.log`: the general evaluation of $\mathcal{V}_s(A_\ast)$ agrees with the formula of §2 within 5e-15 at $s$ = 0.62, 0.7, 0.78, 0.83; the floating value of $Δ_\ast(\frac{39}{50})$ is −1.1638e-4; and

| $s$ | 0.62 | 0.70 | 0.76 | 0.77 | 0.78 | 0.79 | 0.80 | 0.83 |
|---|---|---|---|---|---|---|---|---|
| $Δ_\ast$ | +0.02384 | +0.01370 | +0.00388 | +0.00194 | −0.00012 | −0.00230 | −0.00463 | −0.01267 |

with the zero at $s = 0.7794499559$, 51.210°. The derivative of the smooth part is −0.138, −0.169, −0.230 at $s$ = 0.78, 0.80, 0.83, and the difference quotient of $Δ_\ast$ itself −0.212, −0.241, −0.299. Against the minimum of the two-ring family:

| $s$ | 0.80 | 0.83 | 0.85 | 0.88 | 0.90 | 0.95 |
|---|---|---|---|---|---|---|
| $\mathcal{V}_s(A_\ast)$ | 0.027120 | 0.028468 | 0.030090 | 0.034267 | 0.038983 | 0.062125 |
| minimum of the two-ring family | 0.041575 | 0.040736 | 0.040054 | 0.038896 | 0.038062 | 0.035908 |
| $\mathcal{V}_s(A_{\mathrm{M}})$ | 0.031752 | 0.041140 | 0.049238 | 0.065481 | 0.080373 | 0.148140 |

The two are equal at $s = 0.897179$, 63.790°. At $s = 0.95$ the cone points at $\pm φ_0$ lie inside the band, where the formula of §2 does not apply and the general evaluation is used.

## 5. Scope

All statements concern four cone points of weight $\frac{1}{2}$ under $μ_i$ for a non-equatorial orbit. Proved: the formula for $\mathcal{V}_s(A_\ast)$ with the monotonicity and the derivative used in §2. Resting on interval arithmetic: the strict comparison of $A_\ast$ with Mercator on $[\frac{39}{50}, \frac{83}{100}]$, through one enclosure of its variance and 20 of a derivative; and the attainment from $\frac{39}{50}$ on, which uses in addition the classification and the certificates of `two-ring-family.md` §6 and §7 behind $s_{\mathrm{a}} < \frac{83}{100}$. Numerical: the values of §2 introduced as numerical and those of §4 in floating point.

The note does not treat other signatures, the mean or maximum over a fleet, or the equatorial orbit. The assumptions of the occupancy measure are inherited: an ideal circular orbit, and no bound on the difference between a finite track and $μ_i$. The questions left open are in `open-questions.md`.
