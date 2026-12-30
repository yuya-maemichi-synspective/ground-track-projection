# Collisions of cone points: the variance on the closure of the p2 configurations

Companion note to `report.md`, 2026-12-05. The note treats all configurations of four cone points of weight $\frac{1}{2}$ at once, including those in which cone points coincide: it extends the variance of the apparent-speed dispersion to such configurations and shows which coincidences can occur at a minimum. `classification.md` builds on it and decides which configurations are minimizers.

## Result

Let $μ_i$ be the occupancy measure of a non-equatorial orbit of effective inclination $ι$, $s = \sin ι$, and let $\mathcal{V}_s(A)$ be the variance of $\ln k$ for four cone points $A = (A_1, \dots, A_4)$ of weight $\frac{1}{2}$, not necessarily distinct. Mercator is the configuration $A_{\mathrm{M}}$ with two cone points at each pole, and its variance is $\mathcal{V}_s(A_{\mathrm{M}}) = \frac{1}{2} \mathrm{Li_2}(\tan^4\frac{ι}{2})$.

- The variance is jointly continuous in $s$ and the four points of the sphere, distinct or not, for $0<s≤1$. The infimum of the variance over p2 configurations is therefore the minimum of $\mathcal{V}_s$ over the generalized configurations, and it is attained by a p2 configuration exactly when some minimizer has four distinct points (§2).
- At a local minimum of $\mathcal{V}_s$ no two cone points coincide inside the band of latitudes covered by the track or on its edge, the turning latitude $\lvert φ \rvert = ι$: separating them in longitude by $λ_{ab}$ lowers the variance, by a term of order $λ_{ab}^2 \ln\frac{1}{λ_{ab}}$ inside the band and $λ_{ab}^{3/2}$ at the turning latitude (§3).
- Among the generalized configurations with all four points outside the band, Mercator is the only minimizer (§4). A coincidence outside the band is governed by one complex number, whose vanishing is necessary at a local minimum (§5).
- For $0 < s < 1$ no minimizer is a fourfold point or a triple point with a single one, and a minimizer with two double points is Mercator. A minimizer with a double point and two single ones satisfies the necessary conditions of §6; `classification.md` shows that none exists.

All statements of this note are proved by hand. The checks of §8 are numerical.

## 1. Prerequisites

The note uses the following, by section of the note cited.

- `occupancy-covariance-kernel.md` §3, §4: for a cone point $a$ with $y_a = a \cdot z$ and a point of the track with $X = s \sin U$, $C_a = 1 - X y_a + \lvert X - y_a \rvert$ and $r_a = \sqrt{(1 - X^2)(1 - y_a^2)}\,/\,C_a$, with $r_a = 0$ for a cone point at a pole; the kernel $K(a, b) = \operatorname{Cov}[\ln C_a, \ln C_b] + 2\,\mathbb{E} \operatorname{Re} \mathrm{Li_2}(r_a r_b e^{\mathrm{i}(λ_a - λ_b)})$.
- `occupancy-covariance-kernel.md` §5, §8: the Mercator ordinates $T = \operatorname{artanh} X$ of the track and $t_a = \operatorname{artanh} y_a$ of a cone point, with $r_a = e^{-\lvert T - t_a \rvert}$ and $\ln C_a = \lvert T - t_a \rvert - \ln\cosh T - \ln\cosh t_a$; the density $h_i$ of $T$ on $\lvert T \rvert < β = \operatorname{artanh} s$; the variance $\mathcal{V}_s(A_{\mathrm{M}})$ of Mercator.
- `occupancy-covariance-kernel.md` §9, for cone points off the poles: a pair term is strictly decreasing in the longitude difference $λ_{ab} = λ_a - λ_b$ of its two cone points $a$, $b$ on $0 < λ_{ab} < π$; for two cone points on one parallel inside the band, $K(λ_{ab}) - K(0) = -h_i(t)\,λ_{ab}^2 \ln\frac{1}{λ_{ab}} + O(λ_{ab}^2)$, with $\partial_{λ_{ab}}^2 K = 1 - \mathbb{E}\,\mathcal{P}_R(λ_{ab})$, $R = e^{-2\lvert T - t \rvert}$; a pair term is strictly increasing and strictly convex in $\cos λ_{ab}$.
- `kernel-diagonal.md` §4: at the turning latitude $h_i(β - v) = c_i\,v^{-1/2}\,(1 + O(v))$ with $c_i = \sqrt{1 - s^2}\,/\,(π \sqrt{2s})$.

For the polar orbit, $s = 1$, the density of $T$ is $\frac{1}{π} \operatorname{sech} T$ on the whole line and the band is the sphere without its poles. The equatorial orbit is excluded.

## 2. The variance on the closure

Call an ordered tuple $A = (A_1, \dots, A_4)$ of four points of the sphere, distinct or not, a generalized configuration; a p2 configuration is one with four distinct points. The two spaces are

$$\overline{\mathcal{C}}_4 = (S^2)^4, \qquad \mathcal{C}_4 = \{A \in \overline{\mathcal{C}}_4 : A_j ≠ A_l \text{ for } j ≠ l\},$$

with the product topology. $\mathcal{C}_4$ is the complement of the six closed sets $\{A_j = A_l\}$, $j < l$; it is open, and dense because every neighbourhood of a point of the sphere contains infinitely many points. So $\overline{\mathcal{C}}_4$ is the closure of $\mathcal{C}_4$ in the fourfold product. No quotient by the order of the points or by rotations is taken: $\mathcal{V}_s$ below is invariant under both, and a statement of uniqueness says up to which of them it holds. Let

$$\mathcal{V}_s(A) = \frac{1}{16} \sum_{j, l = 1}^{4} K(A_j, A_l).$$

For distinct points this is the variance of $\ln k$ of the p2 configuration, $\frac{1}{4} \sum α_j α_l K$ with $α_j = \frac{1}{2}$. A point occupied by $m$ of the four has total weight $\frac{m}{2}$ in $\ln k$; write $b = \frac{m}{4}$ for its normalized weight, so that the normalized weights of a configuration sum to 1. With $u_j = r_j e^{\mathrm{i}λ_j}$ and $\mathcal{A}_n = \sum_{j=1}^4 u_j^n$, the kernel gives

$$\mathcal{V}_s(A) = \operatorname{Var}\Big[\tfrac{1}{4} \sum_j \ln C_j\Big] + \frac{1}{8} \sum_{n ≥ 1} \frac{\mathbb{E}\,\lvert \mathcal{A}_n \rvert^2}{n^2},$$

a zonal and an azimuthal part, both nonnegative.

*Claim.* The map $(s,A)\mapsto\mathcal{V}_s(A)$ is continuous on $(0,1]\times\overline{\mathcal{C}}_4$. In particular, for each $0<σ≤1$,
$$
 \lim_{s\to σ}\ \sup_{A\in\overline{\mathcal{C}}_4}
 |\mathcal{V}_s(A)-\mathcal{V}_σ(A)|=0 .
$$

*Proof.* Use the same uniform phase $U$ for every $s$. For $|U|<π/2$,
$$
 1-|\sin U|≤ 1-|X|≤ C_a≤4,\qquad
 |\ln C_a|≤\ln4+|\ln(1-|\sin U|)|.
$$
The majorant is square-integrable since $1-|\sin U|$ vanishes quadratically at each endpoint. For such a phase $C_a$ and $u_a$ are jointly continuous in $s$ and the cone point $a$. At either pole the factor $\sqrt{1-y_a^2}$ makes $u_a$ tend to zero independently of longitude. The square-integrable bound gives convergence of the first and second zonal moments by dominated convergence. In the azimuthal part each term is continuous after integration and bounded by $2/n^2$ since $|\mathcal{A}_n|≤4$. Uniform summability proves joint continuity, including at collisions. Uniform continuity on $[σ/2,1]\times\overline{\mathcal{C}}_4$ gives the displayed limit. ∎

*Consequences.* $\mathcal{C}_4$ is dense and $\overline{\mathcal{C}}_4$ is compact, so

$$\inf_{A \in \mathcal{C}_4} \mathcal{V}_s(A) = \min_{A \in \overline{\mathcal{C}}_4} \mathcal{V}_s(A),$$

and the infimum over p2 configurations is attained exactly when a minimizer, a generalized configuration at which $\mathcal{V}_s$ takes its minimum, has four distinct points: when some minimizer lies in $\mathcal{C}_4$. A minimizer is in particular a local minimum of $\mathcal{V}_s$ in all eight coordinates, with coincidences allowed; the next sections restrict where coincidences can sit at such a minimum.

The generalized configurations are sorted by their coincidences into five types, named by the multiplicities: 1+1+1+1 (a p2 configuration), 2+1+1, 2+2, 3+1 and 4. Mercator is the generalized configuration $(N, N, S, S)$ of type 2+2, with value $\mathcal{V}_s(A_{\mathrm{M}})$; its six orderings are distinct elements of $\overline{\mathcal{C}}_4$. A minimum of $\mathcal{V}_s$ within one type need not be a local minimum of $\mathcal{V}_s$; the two notions are kept apart below.

## 3. A repeated point in the closed band

*Claim.* Let $0 < s < 1$ and let two cone points $a$, $b$ sit on the parallel at the turning latitude, $t = β$, with longitude difference $λ_{ab}$. As $λ_{ab} \to 0$,

$$\partial_{λ_{ab}}^2 K = -π\,c_i\,\lvert λ_{ab} \rvert^{-1/2}\,(1 + o(1)), \qquad K(λ_{ab}) - K(0) = -\frac{4π\,c_i}{3}\,\lvert λ_{ab} \rvert^{3/2}\,(1 + o(1)),$$

and $\partial_{λ_{ab}} K \to 0$.

*Proof.* With $v = β - T ≥ 0$, $R = e^{-2v}$ and $\partial_{λ_{ab}}^2 K = 1 - \mathbb{E}\,\mathcal{P}_R(λ_{ab})$, $\mathcal{P}_R(θ) = \frac{1 - R^2}{(1 - R)^2 + 2R\,(1 - \cos θ)}$. On $v < η$ the integrand is $\frac{4v}{4v^2 + λ_{ab}^2}\,(1 + O(v + λ_{ab}^2))$ and the density is $c_i v^{-1/2} (1 + O(v))$; the corrections integrate to $O(1)$, and so does the part $v > η$. The main term is

$$c_i \int_0^{η} \frac{4 v^{1/2}}{4v^2 + λ_{ab}^2}\,dv = c_i\,\sqrt{2}\,\lvert λ_{ab} \rvert^{-1/2} \int_0^{2η/\lvert λ_{ab} \rvert} \frac{u^{1/2}}{1 + u^2}\,du, \qquad \int_0^{\infty} \frac{u^{1/2}}{1 + u^2}\,du = \frac{π}{\sqrt{2}},$$

by $v = \frac{1}{2} \lvert λ_{ab} \rvert u$. The first derivative $\mathbb{E}\,Φ_R'(λ_{ab})$ tends to 0 by dominated convergence, $Φ_R'$ being bounded by $π$ and tending to 0 for every $R < 1$. Integrating twice from 0 gives the last statement. ∎

*Claim (splitting).* Let $0 < s ≤ 1$. If two or more of the four cone points coincide at a point of the closed band, $\lvert t \rvert ≤ β$ for $s < 1$ and any point other than a pole for $s = 1$, then $\mathcal{V}_s$ is not a local minimum there: moving two of the coincident points to longitudes $λ \pm ε$ on their parallel lowers it for small $ε$.

*Proof.* The two moved points are at longitude difference $2ε$, and their mutual terms change $\mathcal{V}_s$ by $\frac{1}{8} [K(2ε) - K(0)]$, which is $-\frac{1}{2} h_i(t)\,ε^2 \ln\frac{1}{ε} + O(ε^2)$ inside the band and $-\frac{\sqrt{2}\,π c_i}{3}\,ε^{3/2}\,(1 + o(1))$ at the turning latitude. The diagonal terms do not change. A pair term with a cone point elsewhere is twice differentiable in the longitude, and the first-order terms of the two moved points cancel, leaving $O(ε^2)$. A pair term with a further cone point of the same cluster changes by $K(ε) - K(0)$, which has the same negative leading order. For $s = 1$ the first asymptotic holds at every finite $t$, its proof using only that the density is Lipschitz near $t$. The reflection in the equator gives the southern edge. ∎

Hence at a local minimum of $\mathcal{V}_s$, and in particular in a minimizer, every repeated point lies strictly outside the closed band for $s < 1$, and at a pole for $s = 1$.

## 4. Configurations outside the band

Let $0 < s < 1$ and let all four cone points lie outside the band, poles included, with total normalized weights $b_N$ north and $b_S = 1 - b_N$ south.

*Claim.* $\mathcal{V}_s(A) = \mathcal{V}_s(A_{\mathrm{M}}) + (b_S - b_N)^2 \operatorname{Var} T + \frac{1}{8} \sum_{n ≥ 1} \mathbb{E}\,\lvert \mathcal{A}_n \rvert^2 / n^2 ≥ \mathcal{V}_s(A_{\mathrm{M}})$, with equality only for Mercator.

*Proof.* On the band, $\ln C_j = \mp T - \ln\cosh T$ up to a constant for a point north or south of it, the poles included. The zonal field is $(b_S - b_N)\,T - \ln\cosh T$ up to a constant; $T$ is symmetric and $\ln\cosh$ even, so its variance is $(b_S - b_N)^2 \operatorname{Var} T + \operatorname{Var}[\ln\cosh T]$. Equality requires $b_N = b_S$ and $\mathcal{A}_n = 0$ for all $n$ and almost every $T$. At such a $T$ let $v_1, \dots, v_m$ be the distinct nonzero values among the $u_j$, with multiplicities $B_k > 0$; then $\sum_k B_k v_k^n = 0$ for $n = 1, \dots, m$, which contradicts the invertibility of the Vandermonde matrix unless $m = 0$. So every $u_j$ vanishes and every cone point is a pole, two at each. ∎

With §3: for $0 < s < 1$ a minimizer is not of type 4, since its point would lie outside the band and $b_S - b_N = \pm 1$; and a minimizer of type 2+2 has both double points outside the band and is therefore Mercator.

## 5. A repeated point outside the band

Let $0 < s < 1$. For a cone point north of the band put $w = e^{-t + \mathrm{i}λ}$, with $\lvert w \rvert < e^{-β}$ and the pole at $w = 0$; this is the stereographic coordinate at the pole. On the band $u = e^{T} w$, and the zonal field does not depend on $w$ up to a constant, so $\mathcal{V}_s$ depends on such a point only through the $\mathcal{A}_n$. The south is treated by reflection.

*Claim.* Let two of the cone points coincide at $w$ and move them to $w \pm ε v$, $\lvert v \rvert = 1$. Then

$$δ\mathcal{V}_s = \frac{ε^2}{4} \operatorname{Re}\big(v^2\,\mathcal{H}(w)\big) + O(ε^4), \qquad \mathcal{H}(w) = \sum_{n ≥ 2} \frac{n - 1}{n}\,\mathbb{E}\big[\overline{\mathcal{A}_n}\,e^{nT}\,w^{n-2}\big].$$

If one cone point at $w$ is moved by $δw$,

$$δ\mathcal{V}_s = \frac{1}{4} \operatorname{Re}\Big[δw \sum_{n ≥ 1} \frac{1}{n}\,\mathbb{E}\big(\overline{\mathcal{A}_n}\,e^{nT}\,w^{n-1}\big)\Big] + O(\lvert δw \rvert^2).$$

*Proof.* $(w + εv)^n + (w - εv)^n - 2 w^n = n (n - 1)\,w^{n-2} ε^2 v^2 + O(ε^4)$, so $δ\mathcal{A}_n = n (n - 1)\,e^{nT} w^{n-2} ε^2 v^2 + O(ε^4)$, and $δ \lvert \mathcal{A}_n \rvert^2 = 2 \operatorname{Re}(\overline{\mathcal{A}_n}\,δ\mathcal{A}_n) + \lvert δ\mathcal{A}_n \rvert^2$. On the band $\lvert e^{T} w \rvert ≤ e^{β - t} < 1$ and $\lvert \mathcal{A}_n \rvert ≤ 4$, so the series and their derivatives converge geometrically, uniformly near $w$. The second formula is the same computation with $δ\mathcal{A}_n = n\,e^{nT} w^{n-1} δw$. ∎

If $\mathcal{H}(w) ≠ 0$, the choice $v^2 = -\overline{\mathcal{H}}/\lvert \mathcal{H} \rvert$ lowers the variance. At a local minimum of $\mathcal{V}_s$ with a repeated point at $w$ outside the band, therefore, $\mathcal{H}(w) = 0$ and the coefficient of the first variation vanishes.

For $w ≠ 0$ let $z_j = e^{T} w\,\overline{u_j}$, of modulus below 1, and $ψ(z) = \frac{z}{1 - z} + \ln(1 - z) = \sum_{n ≥ 2} \frac{n - 1}{n} z^n$. Then

$$w^2\,\mathcal{H}(w) = \mathbb{E} \sum_{j=1}^4 ψ(z_j), \qquad w \sum_{n ≥ 1} \frac{1}{n}\,\mathbb{E}\big(\overline{\mathcal{A}_n}\,e^{nT} w^{n-1}\big) = -\mathbb{E} \sum_{j=1}^4 \ln(1 - z_j).$$

For real $x$ with $0 < \lvert x \rvert < 1$, $ψ(x) > 0$, since $ψ(0) = 0$ and $ψ'(x) = \frac{x}{(1 - x)^2}$. At the pole the two coefficients are $\mathbb{E}(e^{T}\,\overline{\mathcal{A}_1})$ and $\mathcal{H}(0) = \frac{1}{2}\,\mathbb{E}(e^{2T}\,\overline{\mathcal{A}_2})$.

## 6. The types of collision

Let $0 < s < 1$ and let $A$ be a minimizer. By §3 its repeated points lie outside the band.

**Type 3+1.** Let $a$ be the triple point and $b$ the single one.

- $a$ not at a pole. If $b$ is not at a pole, the variance depends on $λ_b$ only through $K(a, b)$, which decreases in the longitude difference up to $π$; so $b$ is on the meridian opposite to $a$. Then $z_j = e^{2T} \lvert w \rvert^2 > 0$ for the three points at $a$ and $z_b = -e^{T} \lvert w \rvert\,r_b ≤ 0$, with $z_b = 0$ if $b$ is a pole. All are real and three are nonzero, so $w^2 \mathcal{H}(w) > 0$: a contradiction with §5.
- $a$ at a pole, $b$ not. The coefficient of the first variation is $e^{-\mathrm{i}λ_b}\,\mathbb{E}(e^{T} r_b) ≠ 0$: a contradiction.
- $a$ and $b$ at the two poles. By §4 the variance is $\mathcal{V}_s(A_{\mathrm{M}}) + \frac{1}{4} \operatorname{Var} T > \mathcal{V}_s(A_{\mathrm{M}})$.

*Theorem (types 4, 3+1 and 2+2).* For $0 < s < 1$ no minimizer is of type 4 or 3+1, and a minimizer of type 2+2 is Mercator.

This excludes these types as minimizers of $\mathcal{V}_s$. It does not determine the minimum of $\mathcal{V}_s$ within the type 3+1.

**Type 2+1+1.** Let $a$ be the double point and $b$, $c$ the single ones.

- $a$ at a pole. The first variation requires $L_b e^{-\mathrm{i}λ_b} + L_c e^{-\mathrm{i}λ_c} = 0$ with $L_j = \mathbb{E}(e^{T} r_j)$, positive unless $j$ is a pole. If exactly one of $b$, $c$ is off the poles this fails. If both are, they are on opposite meridians with $L_b = L_c$, and then $\mathcal{H}(0) = \frac{1}{2} e^{-2\mathrm{i}λ_b}\,\mathbb{E}[e^{2T} (r_b^2 + r_c^2)] ≠ 0$. Three distinct positions are not all poles. So $a$ is not at a pole. This holds for every local minimum of $\mathcal{V}_s$ of this type.
- $a$ off the poles and the longitudes collinear, that is, each of $b$, $c$ on the meridian of $a$, on the opposite one, or at a pole. All $z_j$ are real and those of $a$ are positive, so $w^2 \mathcal{H}(w) > 0$: a contradiction.
- $a$ off the poles and one of $b$, $c$ at a pole. The other is at a pole, and then all points are outside the band and §4 applies, or it is off the poles, and then, as for 3+1, it is on the meridian opposite to $a$: the collinear case.
- $a$, $b$, $c$ all outside the band: excluded by §4.

*Theorem (type 2+1+1: necessary conditions).* For $0 < s < 1$ a minimizer of type 2+1+1 has its double point $a$ off the poles and strictly outside the band, both single points off the poles, at least one of them in the closed band, and the three longitudes not collinear. It satisfies

$$\mathbb{E} \sum_{j=1}^4 \ln(1 - z_j) = 0, \qquad \mathbb{E} \sum_{j=1}^4 \frac{z_j}{1 - z_j} = 0, \qquad z_j = e^{T} w_a\,\overline{u_j}.$$

$\operatorname{Re} ψ$ takes both signs on the disk, so the argument of the collinear case does not extend to this geometry. That no minimizer of this type exists is shown in `classification.md` by a different argument; the two equations remain necessary conditions at a local minimum of $\mathcal{V}_s$ with a double point outside the band.

**Longitudes of three positions.** For three positions off the poles at fixed latitudes, with any positive normalized weights, the part of the variance that depends on the longitudes is $\sum_{j < l} 2 b_j b_l\,F_{jl}(B_{jl})$, $B_{jl} = \cos(λ_j - λ_l)$, with $F_{jl}$ strictly increasing and strictly convex. Over the positive semidefinite $3 \times 3$ matrices $B$ with unit diagonal it has a unique minimizer. That minimizer is singular: from a positive definite one all off-diagonal entries could be lowered slightly. A singular $B$ of this kind is the Gram matrix of three unit vectors in the plane, so the relaxation is exact, and the optimal longitudes at fixed latitudes are determined by a convex problem. No closed form follows for unequal latitudes.

## 7. Evaluation

`numerics/conformal/checks/occupancy_collision_check.py` evaluates $\mathcal{V}_s$ in the form of §2 for cone points given by $\sin$ of the latitude and the longitude, poles and coincidences included. The expectation is a Gauss–Legendre sum over the phase on pieces split where the track crosses the latitude of a cone point, with 160 nodes per piece graded towards both ends, and with $1 \mp X$ formed from the distance to the end of the phase interval as in `numerics/conformal/checks/occupancy_kernel.py`.

## 8. Validation

`numerics/conformal/checks/occupancy_collision_check.py` writes `occupancy_collision_check.log`; it runs in about 2 min.

| check | result |
|---|---|
| $\mathcal{V}_s$ against the kernel quadrature of `numerics/conformal/checks/occupancy_kernel.py`, four generalized configurations with a pole, $s$ = 0.3, 0.6, 0.9, 1 | within 2.5e-12 |
| $\mathcal{V}_s(N, N, S, S) - \mathcal{V}_s(A_{\mathrm{M}})$, same $s$ | within 1e-14; −8.7e-11 at $s = 1$ |
| §4: zonal part against $\mathcal{V}_s(A_{\mathrm{M}}) + (b_S - b_N)^2 \operatorname{Var} T$, 600 generalized configurations outside the band | within 8.8e-15; smallest $\mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ is +7e-15, at a sample of Mercator |
| §3: $[K(λ_{ab}) - K(0)]$ over $-\frac{4π c_i}{3} λ_{ab}^{3/2}$ at the turning latitude, $λ_{ab}$ = 1e-1 to 1e-4 | 0.944, 0.985, 0.996, 0.999 at 60°; 0.920, 0.977, 0.993, 0.998 at 30° |
| §3: inside the band at 60°, latitude 20°, remainder of $-h_i λ_{ab}^2 \ln\frac{1}{λ_{ab}}$ over $λ_{ab}^2$ | −0.497 at each $λ_{ab}$ |
| §5: $δ\mathcal{V}_s/ε^2$ against $\frac{1}{4} \operatorname{Re}(v^2 \mathcal{H})$, four directions $v$, $ε$ = 2e-3 | agree to 1e-5; the direction $v^2 = -\overline{\mathcal{H}}/\lvert \mathcal{H} \rvert$ gives −0.1229 |
| §5: first variation of one point against central differences | seven decimals |

## 9. Scope

All statements concern four cone points of weight $\frac{1}{2}$ under $μ_i$ for a non-equatorial orbit. Proved: the continuity of the variance on all generalized configurations and the reduction of the attainment of the infimum to the minimizers; the splitting of a repeated point in the closed band, with the asymptotic at the turning latitude; the characterization of Mercator among the generalized configurations outside the band; the two variations of a repeated point outside the band; the exclusion of the types 4 and 3+1 and the reduction of the types 2+2 and 2+1+1 in §6; the exactness of the relaxation for the longitudes of three positions. Numerical: the tabulated checks of §8.

The note does not treat other signatures, the mean or maximum over a fleet, or the equatorial orbit. The assumptions of the occupancy measure are inherited: an ideal circular orbit, and no bound on the difference between a finite track and $μ_i$. The questions left open are in `open-questions.md`.
