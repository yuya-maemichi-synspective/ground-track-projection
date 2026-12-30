# The pole–triangle family: one cone point at a pole and three on a parallel

A companion note to `report.md` §5, `classification.md`, `mercator-limit.md` and `equatorial-pair-family.md`. It studies the p2 configurations with one cone point at a pole and three on one parallel, 120° apart, under the occupancy measure of an orbit of effective inclination $ι$: the variance in closed form, the stationarity of the best member among all p2 configurations, its Hessian, the comparison with Mercator, and the comparison with the two other families of the notes. It also records a search over all p2 configurations.

## Result

Let $s = \sin ι$, let $\mathcal{C}_\triangle$ be the family, and $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s$ the infimum of the variance over it.

- The variance of a member is a function $F_s(t)$ of the Mercator ordinate $t$ of the parallel, given by one zonal variance and one dilogarithm; it is continuously differentiable for all $t$, the turning latitudes included (§2, §3).
- A member is a stationary point of $\mathcal{V}_s$ among all p2 configurations exactly when $F_s'(t) = 0$ (§3).
- A minimum of $F_s$ lies on the parallel side opposite to the pole point and inside the band, $0 < t < β$ for the pole point at the south pole. The values in the caps are above $\mathcal{V}_s(A_{\mathrm{M}}) + \frac{s^2}{8}$, and a minimum exists exactly when some member has a variance at most $\mathcal{V}_s(A_{\mathrm{M}}) + \frac{1}{4} \operatorname{Var} T$ (§4).
- For $\frac{31}{50} ≤ s ≤ \frac{99}{100}$ the minimum exists. For $0 < s ≤ \frac{391}{500}$, $ι ≤ 51.44°$, every member has a larger variance than Mercator. At $s = \frac{157}{200}$, $ι ≈ 51.72°$, a member has a smaller one, so $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s = \mathcal{V}_s(A_{\mathrm{M}})$ at some inclination between 51.44° and 51.73°, the ends rounded outward (§5).
- The Hessian modulo rotation at a stationary member consists of the number $\frac{1}{3} F_s''(t)$ and two equal blocks of size 3, given in closed form (§6).
- Numerically the family has one minimum, which is a nondegenerate strict local minimum of $\mathcal{V}_s$ among all p2 configurations, modulo rotation, at every inclination computed, and one further stationary member, a maximum of $F_s$ just inside the turning latitude; $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s = \mathcal{V}_s(A_{\mathrm{M}})$ at $s = 0.783478$, 51.58°; $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s$ is below the minimum $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ of the equatorial-pair family $\mathcal{C}_{\mathrm{e}}$ from $s = 0.806012$, 53.71°, and below the minimum of the two-ring family up to $s = 0.975049$, 77.17° (§7).
- A search over p2 configurations at 48 inclinations from $s = 0.62$ to $0.99$ finds no local minimum with at most one cone point in each cap other than the members of the three families, and none below Mercator for $s ≤ 0.778$ (§8).

The smallest variance known is therefore Mercator's up to $s_{\mathrm{e}} = 0.778818$, $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ from there to 0.8060, $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s$ from 0.8060 to 0.9750, and the minimum of the two-ring family above. The ranges come from comparisons of three families. Global identification is proved separately up to 51.17° in `identification.md` and on an open interval containing $s=23/25$ in `minimizers-at-23-25.md`.

§2 to §4 and the formulas of §6 are proved. §5 is computer-assisted, with two interval arithmetics. §7 and §8 are numerical (§10).

## 1. Prerequisites

- `occupancy-covariance-kernel.md` §3 to §5, §8: $T = \operatorname{artanh}(s \sin U)$ with $U$ uniform on $[-\frac{π}{2}, \frac{π}{2}]$; $β = \operatorname{artanh} s$; the density $h_i$ of $T$; $r_j = e^{-\lvert T - t_j \rvert}$, $u_j = r_j e^{\mathrm{i}λ_j}$; the variance of Mercator, the configuration $A_{\mathrm{M}}$ with two cone points at each pole, $\mathcal{V}_s(A_{\mathrm{M}}) = \operatorname{Var} \ln\cosh T = \frac{1}{2} \mathrm{Li_2}(q^4)$, $q = \frac{s}{1 + \sqrt{1 - s^2}}$, increasing in $s$.
- `closure.md` §2, `classification.md` §4 and `mercator-limit.md` §2: the variance of a generalized configuration, $\mathcal{V}_s(A) = \operatorname{Var}\big[\frac{1}{4} \sum_j \lvert T - t_j \rvert - \ln\cosh T\big] + \frac{1}{8} \sum_{n ≥ 1} n^{-2}\,\mathbb{E} \lvert \mathcal{A}_n \rvert^2$ with $\mathcal{A}_n = \sum_j u_j^n$, a cone point at a pole having radius 0 and a zonal term $\pm T$ up to a constant; every minimizer is Mercator or a p2 configuration, and a minimizer other than Mercator has at most one cone point in each cap; for $s ≤ \frac{13}{20}$ every p2 configuration has a larger variance than Mercator, and so it is for $s ≤ \frac{31}{50}$ by the part of that theorem used here.
- `equatorial-pair-family.md` §5, §9: the minimum $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ of the equatorial-pair family and $s_{\mathrm{e}}$; the stereographic coordinate at a pole.
- `configuration-variations.md` §2 to §4: the second derivatives of a pair of cone points, $\partial_{t_a} \partial_{t_b}$ of the kernel being $\mathbb{E}[ε_a ε_b \mathcal{P}_R(λ_{ab})] - \mathbb{E} ε_a\,\mathbb{E} ε_b$ and $\partial_{λ_{ab}}^2$, in the longitude difference $λ_{ab} = λ_a - λ_b$, being $1 - \mathbb{E} \mathcal{P}_R(λ_{ab})$, with $ε_j = \operatorname{sgn}(t_j - T)$ and the Poisson kernel $\mathcal{P}_R(θ) = \frac{1 - R^2}{1 - 2R \cos θ + R^2}$ at $R = r_a r_b$; the smoothness of $\mathcal{V}_s$ near a p2 configuration with the cone points off the edge of the band; the first variations and the identity that removes the logarithm at a cone point.
- `two-ring-family.md` §6 to §8: the minimum of the two-ring family with separated rings, which is the infimum of that family from $s_{\mathrm{a}}$ on.

## 2. The family and its variance

For real $t$ let $\triangle(t)$ be the configuration with one cone point at the south pole and three at the Mercator ordinate $t$, at longitudes 0, $\frac{2π}{3}$, $\frac{4π}{3}$, and $F_s(t) = \mathcal{V}_s(\triangle(t))$. The parallel is north of the equator for $t > 0$. The reflection in the equator gives the configurations with the pole point at the north pole, with the same variance. Every $\triangle(t)$ has four distinct points; as $t \to \pm\infty$ the three points come together at a pole.

*Claim (variance).* With $d = \lvert T - t \rvert$ and $f = \frac{1}{4} T + \frac{3}{4} d - \ln\cosh T$,

$$F_s(t) = \operatorname{Var} f + \tfrac{1}{8}\,\mathbb{E}\,\mathrm{Li_2}\big(e^{-6d}\big)$$

for all $t$.

*Proof.* The pole point contributes $T$ to $\sum_j \lvert T - t_j \rvert$ up to a constant, and nothing to $\mathcal{A}_n$. The three others have the common radius $e^{-d}$, and $\sum_j e^{\mathrm{i}nλ_j}$ is 3 for $n = 3m$ and 0 otherwise. So $\frac{1}{8} \sum_n n^{-2}\,\mathbb{E} \lvert \mathcal{A}_n \rvert^2 = \frac{1}{8} \sum_m \frac{9}{9 m^2}\,\mathbb{E}\,e^{-6md}$. ∎

For the regular tetrahedron with a vertex at the south pole the parallel is at the latitude $\arcsin \frac{1}{3}$, 19.47°.

## 3. The first variation and stationarity

*Claim (derivative).* $F_s$ is continuously differentiable on the real line, and with $ε = \operatorname{sgn}(t - T)$

$$F_s'(t) = \tfrac{3}{2} \operatorname{Cov}(f, ε) + \tfrac{3}{4}\,\mathbb{E}\big[ε \ln(1 - e^{-6d})\big].$$

*Proof.* Away from $T = t$, $\partial_t f = \frac{3}{4} ε$ and $\partial_t \mathrm{Li_2}(e^{-6d}) = 6 ε \ln(1 - e^{-6d})$. The zonal term is the variance of a function that is Lipschitz in $t$ uniformly in $T$, with the derivative $\frac{3}{4} ε$ off the set $T = t$, which has probability 0; its derivative follows by bounded convergence and is continuous in $t$, the law of $T$ having no atom. For the other term, the density $h_i(x) = \frac{\operatorname{sech}^2 x}{π \sqrt{s^2 - \tanh^2 x}}$ of $T$ on $\lvert x \rvert < β$ is in $L^{3/2}$, its singularities at $\pm β$ being inverse square roots. The even function $k(x) = \mathrm{Li_2}(e^{-6 \lvert x \rvert})$ is absolutely continuous with derivative $k'(x) = 6 \operatorname{sgn}(x) \ln(1 - e^{-6 \lvert x \rvert})$, which is locally in $L^3$, and translation is continuous in $L^3$ on compact intervals. Writing $k(t + δ - T) - k(t - T)$ as the integral of $k'$ over the displacement and applying Hölder's inequality against $h_i$ gives $\frac{d}{dt}\,\mathbb{E}\,k(t - T) = \mathbb{E}\,k'(t - T)$, continuous in $t$, at $t = \pm β$ as well. ∎

Inside the band the two expectations are integrals over the two pieces of the phase cut at $\arcsin \frac{\tanh t}{s}$, and the logarithm is evaluated through $\ln(1 - R^3) = \ln(1 - R) + \ln(1 + R + R^2)$, $R = e^{-2d}$, with the identity (1) of `configuration-variations.md` §3 for the first term.

*Claim (stationarity).* $\triangle(t)$ is a stationary point of $\mathcal{V}_s$ among all p2 configurations if and only if $F_s'(t) = 0$.

*Proof.* Take as coordinates the real and imaginary part of $w = e^{t_0 + \mathrm{i}λ_0}$ for the pole point and $(t_j, λ_j)$ for the three others. $\mathcal{V}_s$ is differentiable in these coordinates at $\triangle(t)$: the zonal part as above, with the term $T$ of the pole point unchanged in a neighbourhood; the three diagonal terms $\frac{1}{8} \mathbb{E}\,\mathrm{Li_2}(r_j^2)$ by the argument of the claim above with 2 in the place of 6; the pair terms of the three points because their longitude differences stay away from 0, so that the dilogarithms stay away from their singularity and have bounded first derivatives off the ordinates of the points; and the terms with the pole point because its mode of degree $n$ is $e^{-nT} w^n$, with $T$ bounded. This holds with the parallel at the edge of the band too.

The configuration is preserved by the rotations by $\frac{2π}{3}$ and the reflections of longitude in the meridians of the three points, with the corresponding permutations, and the differential of $\mathcal{V}_s$ is invariant under them; it takes the same value on a displacement and on its average over this group. The rotation averages a displacement of $w$ to 0 and the three displacements of the ordinates, and of the longitudes, to their means; the reflection in the meridian of one point reverses the common displacement of the longitudes. The averaged displacement is a common displacement of the three ordinates, on which the differential is $F_s'(t)$. ∎

## 4. Where a minimum of the family lies

*Claim (caps).* For $t ≥ β$, $F_s(t) = \mathcal{V}_s(A_{\mathrm{M}}) + \frac{1}{4} \operatorname{Var} T + \frac{1}{8} \mathbb{E}\,\mathrm{Li_2}(e^{-6(t - T)})$, decreasing in $t$ to $C_+ = \mathcal{V}_s(A_{\mathrm{M}}) + \frac{1}{4} \operatorname{Var} T$. For $t ≤ -β$, $F_s(t) = \mathcal{V}_s(A_{\mathrm{M}}) + \operatorname{Var} T + \frac{1}{8} \mathbb{E}\,\mathrm{Li_2}(e^{-6(T - t)})$, increasing in $t$ from $C_- = \mathcal{V}_s(A_{\mathrm{M}}) + \operatorname{Var} T$. In both caps, the edges included,

$$F_s(t) > \mathcal{V}_s(A_{\mathrm{M}}) + \frac{s^2}{8}.$$

*Proof.* For $t ≥ β$ the zonal field is $-\frac{1}{2} T - \ln\cosh T$ up to a constant, and for $t ≤ -β$ it is $T - \ln\cosh T$; $T$ is odd and $\ln\cosh T$ even under the reflection of the track, so the covariance vanishes, and $\operatorname{Var} \ln\cosh T = \mathcal{V}_s(A_{\mathrm{M}})$. The dilogarithm term is positive and monotone in $t$. Finally $\operatorname{Var} T = \mathbb{E}\,T^2 ≥ \mathbb{E} (s \sin U)^2 = \frac{s^2}{2}$, since $\lvert \operatorname{artanh} x \rvert ≥ \lvert x \rvert$. ∎

*Claim (reflection of the parallel).* For $t > 0$,

$$F_s(t) - F_s(-t) = \tfrac{3}{4}\,\mathbb{E}\big[T \lvert T - t \rvert\big] < 0, \qquad F_s'(0) = -\tfrac{3}{8}\,\mathbb{E} \lvert T \rvert < 0.$$

*Proof.* Under the reflection of the track the dilogarithm term of $F_s(-t)$ becomes that of $F_s(t)$, and the zonal field becomes $-\frac{1}{4} T + \frac{3}{4} \lvert T - t \rvert - \ln\cosh T$. The two variances differ by $4 \operatorname{Cov}(\frac{1}{4} T, \frac{3}{4} \lvert T - t \rvert - \ln\cosh T) = \frac{3}{4} \mathbb{E}[T \lvert T - t \rvert]$. Pairing $T$ with $-T$, this is $\frac{3}{4} \mathbb{E}\big[T (\lvert T - t \rvert - \lvert T + t \rvert);\ T > 0\big]$, negative. The derivative at 0 is half the derivative of the difference. ∎

*Claim (minimum).* A minimum of $F_s$ over the real line, if there is one, is attained only at ordinates $0 < t < β$. There is one if and only if $F_s(t) ≤ C_+$ for some $0 < t < β$; otherwise $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s = C_+$, approached as $t \to +\infty$.

*Proof.* In the caps $F_s$ is strictly monotone, with the values at the edges above the limits $C_\pm$; for $t < 0$, $F_s(t) > F_s(-t)$; and $F_s'(0) < 0$. So a minimum over the line is a minimum over $[0, β]$ attained in the open interval, with a value at most $C_+ < C_-$. Conversely the minimum of the continuous $F_s$ on $[0, β]$ is at most the value at an interior point below $C_+$ and so is below the values of both caps and of $t < 0$. ∎

## 5. Attainment, and the comparison with Mercator

*Theorem.* For $\frac{31}{50} ≤ s ≤ \frac{99}{100}$ the infimum $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s$ is a minimum, attained only at ordinates $0 < t < β$, and it is continuous in $s$. For $0 < s ≤ \frac{391}{500}$, $F_s(t) > \mathcal{V}_s(A_{\mathrm{M}})$ for all $t$ and $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s > \mathcal{V}_s(A_{\mathrm{M}})$. At $s = \frac{157}{200}$, $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s < \mathcal{V}_s(A_{\mathrm{M}})$. So $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s = \mathcal{V}_s(A_{\mathrm{M}})$ for at least one $s$ with $\frac{391}{500} < s < \frac{157}{200}$, between 51.44° and 51.73° with the ends rounded outward.

*Proof.* Let $ξ = \frac{\tanh t}{s}$. On each of the 74 intervals of length $\frac{1}{200}$ covering $[\frac{31}{50}, \frac{99}{100}]$, the member with $ξ = \frac{1}{3}$ has $F_s < \mathcal{V}_s(A_{\mathrm{M}}) + \frac{s^2}{8} ≤ C_+$, by interval enclosure (§10); the claims of §4 give the minimum and its place. It is the minimum over $ξ \in [0, 1]$ of a function jointly continuous in $(s, ξ)$, hence continuous.

For $s ≤ \frac{31}{50}$ every p2 configuration has a larger variance than Mercator (`mercator-limit.md` §2), and $C_\pm > \mathcal{V}_s(A_{\mathrm{M}})$, so the infimum is larger too. For $\frac{31}{50} ≤ s ≤ \frac{391}{500}$, $F_s(t) > \mathcal{V}_s(A_{\mathrm{M}})$ on a subdivision of the range of $s$ and of $0 ≤ ξ ≤ 1$ by interval enclosure (§10), and the claims of §4 extend this to $t < 0$ and to the caps; the minimum exists and is a value of $F_s$.

At $s = \frac{157}{200}$ and $ξ = \frac{17}{50}$, $F_s - \mathcal{V}_s(A_{\mathrm{M}}) \in [-0.000445, -0.000330]$ (§10). The continuous function $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ is positive at $\frac{391}{500}$ and negative at $\frac{157}{200}$. ∎

The theorem does not give the uniqueness of the minimizing ordinate, the uniqueness of the zero, or the sign of $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ above $\frac{157}{200}$. The zero lies above $s_{\mathrm{e}} < \frac{779}{1000}$, so the family has no member as good as Mercator where the equatorial-pair family has none: it does not enter the range in which the attainment of the infimum over p2 configurations is open.

## 6. The Hessian at a stationary member

Let $F_s'(t) = 0$ with $\lvert t \rvert < β$. In the coordinates of §3, with the three points of the parallel numbered $j = 0, 1, 2$ and $λ_j = \frac{2πj}{3}$, let

$$\mathsf{c}_j = \sqrt{\tfrac{2}{3}} \cos λ_j, \qquad \mathsf{s}_j = \sqrt{\tfrac{2}{3}} \sin λ_j,$$

unit vectors of sum 0, and with $r = e^{-d}$, $R = r^2$, $N = 1 + R + R^2$,

$$P = \mathcal{P}_R\big(\tfrac{2π}{3}\big) = \frac{1 - R^2}{N}, \qquad \mathsf{b} = \tfrac{1}{8} \big(\mathbb{E}\,P - (\mathbb{E}\,ε)^2\big).$$

*Proposition (Hessian).* Modulo the common rotation, the Hessian of $\mathcal{V}_s$ at $\triangle(t)$ in these coordinates is the direct sum of the number $\frac{1}{3} F_s''(t)$, on the common displacement of the three ordinates, and of two equal blocks, on $(\operatorname{Re} w,\ \mathsf{c} \cdot δt,\ \mathsf{s} \cdot δλ)$ and on $(\operatorname{Im} w,\ \mathsf{s} \cdot δt,\ -\mathsf{c} \cdot δλ)$:

$$\begin{pmatrix} \mathsf{h}_{ww} & \mathsf{h}_{wt} & \mathsf{h}_{wλ} \\ \mathsf{h}_{wt} & \mathsf{h}_{tt} & \mathsf{h}_{tλ} \\ \mathsf{h}_{wλ} & \mathsf{h}_{tλ} & \mathsf{h}_{λλ} \end{pmatrix}, \qquad \begin{aligned} \mathsf{h}_{ww} &= \tfrac{1}{4}\,\mathbb{E}\,e^{-2T}, & \mathsf{h}_{tt} &= \tfrac{1}{3} F_s''(t) - 3\,\mathsf{b}, & \mathsf{h}_{λλ} &= \tfrac{3}{8} (1 - \mathbb{E}\,P), \\ \mathsf{h}_{wt} &= -\tfrac{1}{4} \sqrt{\tfrac{3}{2}}\ \mathbb{E}\big[e^{-T} r\,ε\big], & \mathsf{h}_{wλ} &= -\tfrac{1}{4} \sqrt{\tfrac{3}{2}}\ \mathbb{E}\big[e^{-T} r\big], & \mathsf{h}_{tλ} &= \tfrac{3}{8}\,\mathbb{E}\Big[\frac{ε R}{N}\Big]. \end{aligned}$$

So $\triangle(t)$ is a nondegenerate strict local minimum of $\mathcal{V}_s$ among all p2 configurations, modulo rotation, if and only if $F_s''(t) > 0$ and the block is positive definite.

*Proof.* The second derivatives exist and are continuous near $\triangle(t)$ by the smoothness of `configuration-variations.md` §2. By the symmetry of §3 the Hessian commutes with the group; the eight coordinates carry the trivial representation twice, on the common displacements of the ordinates and of the longitudes, the second being the common rotation, and the two-dimensional representation three times, on $w$ and on the displacements of sum 0 of the ordinates and of the longitudes. The entries are computed as follows.

*Ordinates.* For $j ≠ l$, $\partial_{t_j} \partial_{t_l} \mathcal{V}_s = \frac{1}{8} \big(\mathbb{E}[ε^2 P] - (\mathbb{E}\,ε)^2\big) = \mathsf{b}$, the two points having the same $ε$ and $R = r^2$. Let $\mathsf{a}$ be the common diagonal entry. Along the family $F_s'' = \sum_{j,l} \partial_{t_j} \partial_{t_l} \mathcal{V}_s = 3 \mathsf{a} + 6 \mathsf{b}$, so the eigenvalue on the unit vector of the common displacement is $\mathsf{a} + 2 \mathsf{b} = \frac{1}{3} F_s''$, and on the displacements of sum 0 it is $\mathsf{a} - \mathsf{b} = \frac{1}{3} F_s'' - 3 \mathsf{b}$. The second derivative of the term of a cone point with itself is not needed separately.

*Longitudes.* For $j ≠ l$, $\partial_{λ_j} \partial_{λ_l} \mathcal{V}_s = -\frac{1}{8} (1 - \mathbb{E}\,P)$; the rows have sum 0, the variance depending on the longitudes of the three points through their differences, so the eigenvalue on the displacements of sum 0 is $\frac{3}{8} (1 - \mathbb{E}\,P)$.

*Ordinates and longitudes.* For $j ≠ l$, with $λ_{jl} = λ_j - λ_l$, $\partial_{t_j} \partial_{λ_l} \mathcal{V}_s = \frac{1}{4}\,\mathbb{E}\big[ε \operatorname{Re} \frac{\mathrm{i} z}{1 - z}\big] = -\frac{1}{4}\,\mathbb{E}\big[\frac{ε R}{N}\big] \sin λ_{jl}$ with $z = R\,e^{\mathrm{i}λ_{jl}}$, and for $j = l$ the two terms cancel. Since $\sum_l \sin λ_{jl}\,\mathsf{s}_l = -\frac{3}{2} \mathsf{c}_j$ and $\sum_l \sin λ_{jl}\,\mathsf{c}_l = \frac{3}{2} \mathsf{s}_j$, the entry between $\mathsf{c} \cdot δt$ and $\mathsf{s} \cdot δλ$, and that between $\mathsf{s} \cdot δt$ and $-\mathsf{c} \cdot δλ$, is $\frac{3}{8}\,\mathbb{E}\big[\frac{ε R}{N}\big]$.

*The pole point.* Near the south pole $u_0 = e^{-T} w$ on the whole track. In $\frac{1}{8} \mathbb{E} \lvert \mathcal{A}_1 \rvert^2$ this gives $\frac{1}{8}\,\mathbb{E}\,e^{-2T} \lvert w \rvert^2$ and the cross term $\frac{1}{4}\,\mathbb{E} \operatorname{Re}\big(e^{-T} w \sum_j \bar{u}_j\big)$. The sum vanishes at $\triangle(t)$, and its derivatives in $t_j$ and $λ_j$ are $-ε r\,e^{-\mathrm{i}λ_j}$ and $-\mathrm{i} r\,e^{-\mathrm{i}λ_j}$; with $\sum_j \cos λ_j\,\mathsf{c}_j = \sum_j \sin λ_j\,\mathsf{s}_j = \sqrt{\frac{3}{2}}$ these give $\mathsf{h}_{wt}$ and $\mathsf{h}_{wλ}$ in both blocks. The mode $n = 2$ contributes $e^{-2T} w^2 \sum_j \bar{u}_j^2$, of third order since $\sum_j e^{-2\mathrm{i}λ_j} = 0$, and the higher modes are of higher order in $w$. The zonal term of the pole point does not depend on $w$. ∎

In unit tangent vectors of the sphere the block is replaced by its congruence with $\operatorname{diag}(\frac{1}{2}, \cosh t, \cosh t)$ and the number by $\frac{1}{3} F_s'' \cosh^2 t$; the signs are the same.

## 7. Numerical observations on the family

Values in binary64, with the root of $F_s'$ in $(0, \frac{1}{2} β)$ by bisection.

| $s$ | $ι$ | latitude of the parallel | $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s$ | $\mathcal{V}_s(A_{\mathrm{M}})$ | $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ | minimum of the two-ring family | $\frac{1}{3} F_s''$ | eigenvalues of the block |
|---|---|---|---|---|---|---|---|---|
| 0.64 | 39.79° | 11.75° | 0.032149 | 0.008615 | 0.025793 | | 0.2657 | 0.0270, 0.1117, 0.5406 |
| 0.70 | 44.43° | 13.20° | 0.030001 | 0.014003 | 0.025773 | | | |
| 0.76 | 49.46° | 14.72° | 0.028226 | 0.022768 | 0.026295 | | | |
| 0.78 | 51.26° | 15.26° | 0.027722 | 0.026851 | 0.026609 | 0.041982 | 0.2646 | 0.0275, 0.0991, 0.6375 |
| 0.80 | 53.13° | 15.81° | 0.027269 | 0.031752 | 0.027007 | 0.041575 | | |
| 0.85 | 58.21° | 17.29° | 0.026456 | 0.049238 | 0.028467 | 0.040054 | 0.2663 | 0.0270, 0.0970, 0.7628 |
| 0.90 | 64.16° | 18.99° | 0.026524 | 0.080373 | 0.030950 | 0.038062 | | |
| 0.95 | 71.81° | 21.16° | 0.029373 | 0.148140 | 0.038412 | 0.035908 | 0.2712 | 0.0279, 0.0978, 1.3792 |
| 0.98 | 78.52° | 23.06° | 0.036997 | 0.254748 | 0.055544 | 0.034668 | | |
| 0.99 | 81.89° | 24.02° | 0.044359 | 0.338745 | 0.071262 | 0.034280 | 0.2744 | 0.0312, 0.1014, 3.3046 |

- **The stationary members.** On a grid of 400 ordinates in $(0, β)$ at each of eight inclinations from 0.62 to 0.98, $F_s'$ has two zeros: the minimum, and a maximum between 0.03° and 0.63° inside the turning latitude, with a variance from 0.098 to 0.615, above $C_+$. $F_s$ decreases from the equator to the minimum, increases to the maximum and decreases through the edge and the cap to $C_+$. By §3 the maximum is a stationary point of $\mathcal{V}_s$ as well; it is not a local minimum.
- **The Hessian.** $F_s''$ and the three leading minors of the block are positive at all inclinations computed, 14 from 0.62 to 0.99 by `formalization/crossing/triangle_analysis.py` and five by `numerics/conformal/checks/occupancy_pole_triangle_check.py`; the smallest eigenvalue in unit tangent vectors grows from 0.0147 at $s = 0.62$ to 0.0373 at $s = 0.99$.
- **The three comparisons.**

| $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s$ equals | at $s$ | $ι$ | common value | parallel at |
|---|---|---|---|---|
| $\mathcal{V}_s(A_{\mathrm{M}})$ | 0.783478 | 51.58° | 0.027639 | 15.35° |
| $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ | 0.806012 | 53.71° | 0.027145 | 15.98° |
| the minimum of the two-ring family | 0.975049 | 77.17° | 0.034866 | 22.68° |

Each of the three families contains the regular tetrahedron, in three orientations to the axis of the orbit: the axis through a vertex here; through the midpoints of two opposite edges in the two-ring family, with the rings at 35.26°; and parallel to an edge in the equatorial-pair family, with $θ$ and the latitude of the cap points both 54.74°, which belongs to that family for inclinations up to 54.74°.

## 8. A search over p2 configurations

A search in floating point at 48 inclinations: $s$ from 0.62 to 0.99 in steps of 0.01, and 0.775, 0.778, 0.779, 0.783, 0.784, 0.806, 0.807, 0.974, 0.975, 0.976. At each, 12 descents from four points uniform on the sphere and one from the best member of each of the three families, 720 in all. Each cone point has two stereographic charts, so that a pole is an interior point of a chart, and the gradient is evaluated in closed form. End points are grouped when their variances differ by less than 2e-6 and they agree within 0.015 on the sphere after a permutation, a reflection and a rotation.

- **Kinds of end point.** Of the 576 random descents, 170 end at the pole–triangle member, 267 at the two-ring minimum, 80 at the minimizer of the equatorial-pair family, 51 at other configurations, and 8 at configurations with two cone points closer than 0.02, approaches to a collision.
- **Other configurations.** The 51 form 35 groups, and every one has two cone points in one cap. By `classification.md` §4 such a configuration is not a minimizer. No group with at most one cone point in each cap lies outside the three families.
- **The gap.** At the 18 inclinations up to $s = 0.778$ no group is below Mercator; the smallest difference is 1.656e-4 at $s = 0.778$, at the minimizer of the equatorial-pair family.
- **Above.** At no inclination is a group more than 2e-6 below the smallest of $\mathcal{V}_s(A_{\mathrm{M}})$, $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$, $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s$ and the two-ring minimum.
- **Diagnostics.** Of 179 groups with separated points, 178 have a gradient below 2.9e-7 and a positive Hessian modulo rotation by differences; one, at $s = 0.63$ with two points 0.027 apart, has an eigenvalue −6.8e-7.

A pilot of 40 descents at each of eight inclinations, with the latitudes bounded at 88.81°, gave the same kinds of end point, the pole–triangle configuration among them (§10). The counts depend on the starts and are no measure of basins. Twelve starts in seven dimensions do not exclude a fourth family.

## 9. Evaluation

- **§5.** Three programs in `formalization/crossing/`, in binary64 interval arithmetic on the functions of `transverse_certificate.py`: `check_triangle_cap.py` for the member $ξ = \frac{1}{3}$, with 2048 panels of the phase and 64 terms of the dilogarithm series with its tail; `check_triangle_gap.py` for $F_s > \mathcal{V}_s(A_{\mathrm{M}})$ on $[\frac{31}{50}, \frac{779}{1000}]$, over $-1 ≤ ξ ≤ 1$, with 2048 panels and 48 terms of the series as a lower bound; `check_triangle_crossing.py` for the same on $[\frac{779}{1000}, \frac{391}{500}]$ with 8192 panels, and for the member $ξ = \frac{17}{50}$ at $s = \frac{157}{200}$ with both bounds. On each panel $T$ and the functions of it are enclosed over the panel, the interval of $s$ and the interval of $ξ$. `check_triangle_cap.py` and `check_triangle_crossing.py` are kept in a form with `.item()`, which the current NumPy requires.
- **§5, written separately.** `formalization/crossing/check_pole_triangle.py`, in ball arithmetic at 96 bits (Arb, through python-flint): the three statements, with $F_s > \mathcal{V}_s(A_{\mathrm{M}})$ on a subdivision of $(s, ξ)$ over $0 ≤ ξ ≤ 1$, with 512, 2048 or 8192 panels according to the size of a box, the dilogarithm enclosed between its values at the ends of the enclosure of its argument, and $\mathcal{V}_s(A_{\mathrm{M}})$ from its closed form. `formalization/pole-triangle/check_witness_arb.py` is a third evaluation of the member at $s = \frac{157}{200}$, in Arb at 120 bits.
- **§2 to §4, §7 in floating point.** `formalization/pole-triangle/check.py` evaluates $F_s$ and $F_s'$ with the phase cut at the parallel and compares them with the general variance and with the minimization of the pilot. `formalization/crossing/triangle_analysis.py` evaluates the minimum, the blocks of §6 and, by differences of a gradient in a Cartesian chart, the seven eigenvalues. `numerics/conformal/checks/occupancy_pole_triangle_check.py` codes §2 to §6 from this note and compares $F_s$ with the general variance of `occupancy_symmetry_breaking_check.py`, $F_s'$ with differences, and the number and the block of §6 with the eight eigenvalues of the Hessian of the general variance by central differences of step 0.002 in the coordinates of §6.
- **§8.** `formalization/crossing/global_search.py`, with its output in `formalization/global-search/`: the log, all end points and groups in `global-search.jsonl`, the 185 groups in `local-minimum-candidates.csv` and the values per inclination in `inclination-summary.csv`. The pilot is `formalization/pole-triangle/reference/pilot_gap_search.py`.

## 10. Validation

Runs of 2026-12-07 with Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, python-flint 0.9.0. `formalization/crossing/result_pole_triangle.txt` is the output of `check_pole_triangle.py`.

| statement of §5 | the three programs, binary64 intervals | `check_pole_triangle.py`, ball arithmetic |
|---|---|---|
| $ξ = \frac{1}{3}$: $\mathcal{V}_s(A_{\mathrm{M}}) + \frac{s^2}{8} - F_s$ on 74 intervals of $s$ | at least 0.021360 | at least 0.021174 |
| $F_s - \mathcal{V}_s(A_{\mathrm{M}})$ on $[\frac{31}{50}, \frac{391}{500}]$ | 681 boxes on $[\frac{31}{50}, \frac{779}{1000}]$ and 510 on $[\frac{779}{1000}, \frac{391}{500}]$, over $-1 ≤ ξ ≤ 1$: at least 1.58e-6 | 5740 boxes of $(s, ξ)$ over $0 ≤ ξ ≤ 1$: at least 6.68e-8 |
| running time | 1 s, 5 s, 15 s | 435 s on two processes |
| $s = \frac{157}{200}$, $ξ = \frac{17}{50}$: $F_s - \mathcal{V}_s(A_{\mathrm{M}})$ | in [−0.0004390, −0.0003362] | in [−0.0004445, −0.0003309]; `check_witness_arb.py`: in [−0.000716, −0.0000601] |

The smallest lower bounds occur where the enclosures are widest. The three programs reproduce their recorded outputs.

`numerics/conformal/checks/occupancy_pole_triangle_check.py` writes `occupancy_pole_triangle_check.log`.

| check, floating point | result |
|---|---|
| $F_s(t)$ against the general variance, 18 cases at $s$ = 0.64, 0.85, 0.98 with $t / β$ from −1.4 to 1.4 | within 1.5e-13 |
| $F_s'(t)$ against central differences, the same cases | within 3.6e-10 |
| $F_s(t) - F_s(-t)$ against $\frac{3}{4} \mathbb{E}[T \lvert T - t \rvert]$ | within 2.2e-16 |
| $F_s'(0)$ against $-\frac{3}{8} \mathbb{E} \lvert T \rvert$ at the three inclinations | −0.170397671, −0.257547972, −0.366547432, equal to the digits given |
| $F_s'$ at 0.999 and 1.001 of the northern edge | −0.1964, −0.2955; −0.0908, −0.1732; −0.0073, −0.0590 |
| zeros of $F_s'$ on 400 ordinates in $(0, β)$, $s$ = 0.62, 0.64, 0.70, 0.78, 0.85, 0.90, 0.95, 0.98 | two at each; the second at 37.69°, 39.21°, 43.95°, 50.92°, 57.99°, 64.01°, 71.73°, 78.49°, the turning latitude being 38.32°, 39.79°, 44.43°, 51.26°, 58.21°, 64.16°, 71.81°, 78.52° |
| $F_s(\pm 9)$ against $C_\pm$ | equal to 6 decimals |
| minimum at nine inclinations: `check.py` against the minimization of the pilot | variance within 1.1e-13, ordinate within 8e-8 |
| the same against the program of the notes | variance equal to the 9 decimals given by both, ordinate within 7e-9 |
| $\frac{1}{3} F_s''$ and the block against the eight eigenvalues by differences, $s$ = 0.64, 0.78, 0.85, 0.95, 0.99 | within 7.0e-7, 2.3e-6, 4.7e-6, 2.9e-5, 3.5e-4 |
| the same by `triangle_analysis.py`, 14 inclinations, in unit tangent vectors | within 2.6e-8 |
| zeros of §7 by the program of the notes, by `triangle_analysis.py`, by the pilot | 0.78347789, 0.80601159, 0.97504887; 0.78347789, 0.80601149, 0.97504887; 0.783478, 0.806011, 0.975049 |

The second zero differs in the seventh decimal between the programs, which minimize the equatorial-pair family differently.

## 11. Scope and open items

All statements concern four cone points of weight $\frac{1}{2}$ under $μ_i$ for a non-equatorial orbit. Proved: the variance of the family, its differentiability with the formula for the derivative, the stationarity criterion, the claims on the caps, on the reflection of the parallel and on the place of a minimum, and the entries of the Hessian. Resting on interval arithmetic, each in two arithmetics by programs written separately: the existence of the minimum for $\frac{31}{50} ≤ s ≤ \frac{99}{100}$, the comparison with Mercator up to $\frac{391}{500}$, and the member below Mercator at $\frac{157}{200}$. Numerical: §7 and §8.

**Coverage.** The questions asked of each family in the notes, and where this note answers them.

| question | what this note establishes | status |
|---|---|---|
| the variance | $F_s(t)$, one zonal variance and one dilogarithm, continuously differentiable at the turning latitudes too (§2, §3) | proved |
| attainment within the family | a minimum exists exactly when some member has a variance at most $\mathcal{V}_s(A_{\mathrm{M}}) + \frac{1}{4} \operatorname{Var} T$, and it lies inside the band on the side opposite to the pole point (§4); it exists for $\frac{31}{50} ≤ s ≤ \frac{99}{100}$ (§5) | proved; the range computer-assisted, two arithmetics |
| stationary points of the family | the zeros of $F_s'$; their number is not enclosed; one minimum and one maximum at every inclination computed (§7) | numerical |
| stationarity among all p2 configurations | a member is stationary exactly when $F_s'(t) = 0$ (§3) | proved |
| stability in all directions | the Hessian modulo rotation in closed form, $\frac{1}{3} F_s''$ and two equal blocks of size 3 (§6); its signs along the branch are not enclosed; a nondegenerate strict local minimum at every inclination computed (§7) | the entries proved; the signs numerical |
| comparison with Mercator and the other families | above Mercator for $s ≤ \frac{391}{500}$, a member below it at $\frac{157}{200}$ (§5); equality at 0.783478, and the crossings with the equatorial-pair family at 0.806012 and the two-ring family at 0.975049 (§7) | §5 computer-assisted; the crossings numerical |
| optimality among all p2 configurations | proved on an open interval about $23/25$ (`minimizers-at-23-25.md`). The search of §8 covers finitely many inclinations | computer-assisted at $23/25$, analytic persistence, numerical search |

Not addressed here:

- The number of zeros of $F_s'$ and the uniqueness of the minimizing ordinate, and the sign of $F_s''$ and of the minors of the block along it; with them the minimum would be a nondegenerate strict local minimum of $\mathcal{V}_s$ by §6.
- The uniqueness of the zero of $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ and the sign above $\frac{157}{200}$.
- Enclosures of the comparisons with $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ near 0.8060 and with the two-ring family near 0.9750.
- The existence of a minimum of the family for $s < \frac{31}{50}$ and $s > \frac{99}{100}$.
- How far the interval of unique nondegenerate pole–triangle minima around $23/25$ extends and which competing configurations can minimize at its ends. The search of §8 is finite. See `open-questions.md` §2.
- The local minima with two cone points in one cap found in §8, which are not minimizers.
