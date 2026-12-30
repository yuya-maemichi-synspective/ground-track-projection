# The equatorial-pair family: two cone points on the equator and two on the opposite meridian

Companion note to `report.md`, 2026-12-05. The note `first-attainment.md` shows that an optimal p2 configuration exists from 51.27° on, through one explicit configuration $A_\ast$ with two cone points on the equator and two in the caps on the opposite meridian. This note treats the two-parameter family of all such configurations. In suitable variables its variance is a strictly convex function on a convex set, which gives a unique minimum of the family at every inclination, a second transition at which the two cap points reach the poles, a comparison with Mercator that lowers the inclination of attainment to 51.17°, a comparison with the two-ring family, and the second-order behaviour of the minimizer among all p2 configurations.

## Result

Let $μ_i$ be the occupancy measure of a non-equatorial orbit of effective inclination $ι < 90°$, $s = \sin ι$, $β = \operatorname{artanh} s$, and $\mathcal{V}_s$ the variance of $\ln k$ for four cone points of weight $\frac{1}{2}$. For $t_c ≥ β$ and $0 ≤ θ ≤ π$ let $A(ϱ, c)$, with $ϱ = e^{-t_c}$ and $c = \cos θ$, be the configuration with cone points at longitudes $\pm θ$ on the equator and at Mercator ordinates $\pm t_c$ on the meridian $π$, and $\mathcal{C}_{\mathrm{e}}$ the family of these configurations. $\mathcal{V}_s(A_{\mathrm{M}})$ is the variance of Mercator, the configuration $A_{\mathrm{M}}$ with two cone points at each pole.

- The variance of $A(ϱ, c)$ is the restriction to $v = \sqrt{pq}$ of a strictly convex function $W_s(p, q, v)$ of $p = ϱ^2$, $q = c^2$, $v = ϱc$ on the convex set $v^2 ≤ pq$, and $W_s$ decreases in $v$. The family therefore has exactly one minimizer at each inclination, and no other stationary point with the cap points strictly outside the band (§3).
- The configuration $A_{\mathrm{P}}$ with the cap points at the poles and the equatorial points antipodal is the minimizer of the family exactly when $Δ_{\mathrm{P}}(s) = 4\,\mathsf{a}_s \mathsf{b}_s - \mathsf{c}_s^2 ≥ 0$, with three coefficients in closed form. $Δ_{\mathrm{P}}$ has one zero $s_{\mathrm{P}}$, between 0.90320 and 0.90322, numerically 0.9032105725, that is 64.58°. Below it the minimizer has its cap points off the poles and strictly outside the band, and its equatorial points neither antipodal nor coincident; from it on the minimizer is $A_{\mathrm{P}}$ (§4).
- The minimum $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ of the family is above $\mathcal{V}_s(A_{\mathrm{M}})$ for $s < s_{\mathrm{e}}$ and below it for $s_{\mathrm{e}} < s < 1$, with one zero $s_{\mathrm{e}}$ of the difference, between $\frac{389}{500}$ and $\frac{779}{1000}$, numerically 0.778818 (§5).
- Consequently, for $ι ≥ 51.17°$ ($s ≥ \frac{779}{1000}$) every minimizer of $\mathcal{V}_s$ is a p2 configuration and the infimum of the variance over p2 configurations is attained (§5). The classification of attainment is continued in `mercator-limit.md` and `identification.md`.
- Against the infimum $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ of the variance over the two-ring family $\mathcal{C}_{\mathrm{r}}$: $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s > \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ for $s < s_{\mathrm{e}}$, $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s < \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ for $s_{\mathrm{e}} < s < s_{\mathrm{er}}$, and $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s > \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ for $s_{\mathrm{er}} < s ≤ 1$, with one further zero $s_{\mathrm{er}}$ between 0.940 and 0.944, between 70.05° and 70.74°. In particular no member of the two-ring family is an optimal p2 configuration below 70.05° (§6).
- The minimizer of the family is a stationary point of $\mathcal{V}_s$ among all p2 configurations, and the Hessian there splits into four blocks under the two reflections of the family (§7). Along the branch of minimizers below $s_{\mathrm{P}}$ the Hessian degenerates, modulo rotation, at exactly three inclinations $s_1 < s_2 < s_3$, in $(0.1192, 0.1197)$, $(0.1228, 0.1234)$ and $(0.3606, 0.3610)$, that is near 6.86°, 7.07° and 21.15°, and has 3, 2, 1, 0 negative eigenvalues on the four intervals they delimit. So the minimizer of the family is a nondegenerate strict local minimum of $\mathcal{V}_s$ modulo rotation for $s_3 < s < s_{\mathrm{P}}$, and a saddle below $s_3$ (§8).
- $A_{\mathrm{P}}$ is a saddle of $\mathcal{V}_s$ for $s < s_{\mathrm{P}}$, a strict local minimum with one degenerate direction at $s_{\mathrm{P}}$, and a nondegenerate strict local minimum modulo rotation for $s_{\mathrm{P}} < s < 1$ (§9).

The convexity, the criterion at the pole configuration, the rate at which the minimizer reaches it, the stationarity, and the Hessian along the branch and at $A_{\mathrm{P}}$ are proved. The signs of $Δ_{\mathrm{P}}$, the exclusion of the cap edge, the comparisons with Mercator and with the two-ring family, and the attainment rest on interval arithmetic, in two independent programs, except for the comparison with the two-ring family above $s = \frac{997}{1000}$, which rests on one. The signs along the branch and the signs at $A_{\mathrm{P}}$ rest on one program each, in binary64 interval arithmetic (§12). The identification of the optimal p2 configuration near the critical inclination is proved separately in `identification.md`.

## 1. Prerequisites

The note uses the following, by section of the note cited.

- `occupancy-covariance-kernel.md` §3–§5, §8: the kernel $K(a, b) = \operatorname{Cov}[\ln C_a, \ln C_b] + 2\,\mathbb{E} \operatorname{Re} \mathrm{Li_2}(r_a r_b e^{\mathrm{i}(λ_a - λ_b)})$; the Mercator ordinate $T = \operatorname{artanh}(s \sin U)$ of the track, $U$ uniform on $[-\frac{π}{2}, \frac{π}{2}]$, with $r_a = e^{-\lvert T - t_a \rvert}$ and $\ln C_a = \lvert T - t_a \rvert - \ln\cosh T$ up to a constant; the variance $\mathcal{V}_s(A_{\mathrm{M}}) = \frac{1}{2} \mathrm{Li_2}(\tan^4 \frac{ι}{2})$ of Mercator, increasing in $s$.
- `closure.md` §2: $\mathcal{V}_s(A) = \operatorname{Var}[\frac{1}{4} \sum_j \ln C_j] + \frac{1}{8} \sum_{j,l} \mathbb{E} \operatorname{Re} \mathrm{Li_2}(u_j \bar{u}_l)$ with $u_j = r_j e^{\mathrm{i}λ_j}$, continuous on all generalized configurations.
- `closure.md` §5, `classification.md` §3: the stereographic coordinate $w = e^{-t + \mathrm{i}λ}$ of a cone point near the north pole; for the polar orbit no cone point of a local minimum lies at a pole.
- `classification.md` §4, `mercator-limit.md` §2: every minimizer of $\mathcal{V}_s$ is Mercator or a p2 configuration; for $s ≤ \frac{31}{50}$ Mercator is the only minimizer.
- `configuration-variations.md` §2 to §4: the smoothness of $\mathcal{V}_s$ near a p2 configuration whose cone points lie off the edge of the band; the first variations and the identity (1); the second variations and the second derivatives of a pair of cone points.
- `kernel-diagonal.md` §5: the curvature $κ(ι) = -2 + \frac{4}{πs} [2 \ln(4s) - M(s)]$ of the diagonal $K(a, a)$ at the equator, in the Mercator ordinate, with $M(s) = \mathbb{E} \ln(1 + sZ)$; the density $h_i$ of $T$, even and smooth inside the band, with $h_0 = h_i(0) = \frac{1}{πs}$ and $h_2 = h_i''(0) = h_0 (s^{-2} - 2)$; the fourth derivative $γ(ι) = -24 h_0^2 - 4 h_0 + 4 h_2 [2 \ln(4s) - M(s) - 4]$ of the diagonal at the equator.
- `two-ring-family.md` §6, §7, §8: above 43.98° the two-ring family has one minimum; its infimum is $\mathcal{V}_s(A_{\mathrm{M}})$ for $s ≤ s_{\mathrm{a}}$, not attained below $s_{\mathrm{a}}$, and the variance of the minimum for $s ≥ s_{\mathrm{a}}$, with $\frac{163}{200} < s_{\mathrm{a}} < \frac{83}{100}$; the variance $\hat{F}(s, ω)$ of the member of phase $ω$; the phase of the minimum lies in the brackets of the certificate of §8, at whose ends the normalized slope is negative and positive.
- `first-attainment.md` §2: the configuration $A_\ast = A(\frac{1}{\sqrt{31}}, \frac{2}{5})$ has $\mathcal{V}_s(A_\ast) < \mathcal{V}_s(A_{\mathrm{M}})$ for $\frac{39}{50} ≤ s ≤ \frac{83}{100}$; the function $\mathrm{D}(r, b) = \operatorname{Re} \mathrm{Li_2}(r e^{\mathrm{i} \arccos b})$, with $\partial_r \mathrm{D} = -\frac{\ln(1 - 2br + r^2)}{2r}$; for $s ≥ \frac{39}{50}$ every minimizer is a p2 configuration.

Write $\mathcal{C}_{\mathrm{r}}$ for the two-ring family and $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ for the infimum of the variance over it. Throughout, $Z = \lvert \sin U \rvert$, $x = sZ$, $R = \frac{1 - x}{1 + x} = e^{-2\lvert T \rvert}$, $d = \sqrt{1 - s^2}$ and $p_s = \frac{1 - s}{1 + s} = e^{-2β}$, the smallest value of $R$.

## 2. The family and its variance

*Claim.* For $0 ≤ ϱ ≤ e^{-β}$ and $-1 ≤ c ≤ 1$,

$$\begin{aligned}
\mathcal{V}_s(A(ϱ, c)) = {} & \operatorname{Var} f_\ast + \tfrac{1}{4}\,\mathbb{E}\big[\mathrm{Li_2}(R) + \mathrm{D}(R, 2c^2 - 1)\big] + \tfrac{1}{8}\,\mathbb{E}\big[\mathrm{Li_2}(ϱ^2 / R) + \mathrm{Li_2}(ϱ^2 R)\big] \\
& + \tfrac{1}{4}\,\mathrm{Li_2}(ϱ^2) + \tfrac{1}{2}\,\mathrm{D}(ϱ, -c) + \tfrac{1}{2}\,\mathbb{E}\,\mathrm{D}(ϱ R, -c), \qquad f_\ast = \tfrac{3}{4} \ln(1 + x) + \tfrac{1}{4} \ln(1 - x).
\end{aligned}$$

*Proof.* As for $A_\ast$ in `first-attainment.md` §2, with $ϱ$ in the place of $\frac{1}{\sqrt{31}}$ and $c$ in the place of $\frac{2}{5}$: the equatorial pair has product of radii $R$ and $\cos 2θ = 2c^2 - 1$, the two cap points product $ϱ^2$ on one meridian, and an equatorial point with a cap point product $ϱ$ or $ϱR$ and $\cos(π - θ) = -c$. The zonal field does not depend on $t_c$ as long as the cap points are outside the band. For $ϱ = 0$ the cap points are the poles. ∎

The zonal part is the same for every member. $\mathrm{D}(r, b)$ increases in $b$, so replacing $c$ by $\lvert c \rvert$ lowers the two last terms, strictly for $ϱ > 0$, and leaves the others unchanged; from here on $c ≥ 0$, the equatorial points on the half of the equator away from the meridian of the cap points. $A_\ast$ is the member $ϱ = \frac{1}{\sqrt{31}}$, $c = \frac{2}{5}$. The member $ϱ = 0$, $c = 0$,

$$A_{\mathrm{P}} = \{(0, \tfrac{π}{2}),\ (0, -\tfrac{π}{2}),\ N,\ S\},$$

has two cone points at the poles and two antipodal on the equator. It is a p2 configuration, of variance $\operatorname{Var} f_\ast + \frac{1}{8} \mathbb{E}\,\mathrm{Li_2}(R^2)$.

## 3. The convex extension

Let $p = ϱ^2$, $q = c^2$, $v = ϱc$, and let

$$\mathcal{C}_s = \{(p, q, v) : 0 ≤ p ≤ p_s,\ 0 ≤ q ≤ 1,\ v ≥ 0,\ v^2 ≤ pq\},$$

a compact convex set, since $\sqrt{pq}$ is concave. With $\mathrm{D}(r, b) = -\frac{1}{2} \int_0^1 \ln(1 - 2bru + r^2u^2)\,\frac{du}{u}$ define on $\mathcal{C}_s$

$$\begin{aligned}
W_s(p, q, v) = {} & \operatorname{Var} f_\ast - \tfrac{1}{8}\,\mathbb{E} \int_0^1 \ln\big[(1 - Ru)^2 \big((1 + Ru)^2 - 4Ru\,q\big)\big]\,\frac{du}{u} + \tfrac{1}{8}\,\mathbb{E}\big[\mathrm{Li_2}(p/R) + \mathrm{Li_2}(pR)\big] + \tfrac{1}{4}\,\mathrm{Li_2}(p) \\
& - \tfrac{1}{4} \int_0^1 \ln(1 + 2vu + pu^2)\,\frac{du}{u} - \tfrac{1}{4}\,\mathbb{E} \int_0^1 \ln(1 + 2vRu + pR^2u^2)\,\frac{du}{u}.
\end{aligned}$$

*Claim.* (i) $W_s(ϱ^2, c^2, ϱc) = \mathcal{V}_s(A(ϱ, c))$. (ii) $W_s$ is strictly convex on $\mathcal{C}_s$. (iii) $W_s$ is strictly decreasing in $v$. (iv) $W_s$ has exactly one minimizer on $\mathcal{C}_s$, and it satisfies $v = \sqrt{pq}$.

*Proof.* (i) $1 - 2(2q - 1)Ru + R^2u^2 = (1 + Ru)^2 - 4Ru\,q$ gives the second term, and the last two are $\frac{1}{2} \mathrm{D}(ϱ, -c) + \frac{1}{2} \mathbb{E}\,\mathrm{D}(ϱR, -c)$. (ii) The three arguments $(1 + Ru)^2 - 4Ru\,q$, $1 + 2vu + pu^2$ and $1 + 2vRu + pR^2u^2$ are affine in $(p, q, v)$ and positive on $\mathcal{C}_s$ apart from $q = 1$, $Ru = 1$, where the logarithm is integrable, and $-\ln$ is convex; $\mathrm{Li_2}$ is convex on $[0, 1]$. The second term is strictly convex in $q$, since $R > 0$. The fifth term has second variation $\frac{1}{4} \int_0^1 \frac{(2u\,δv + u^2\,δp)^2}{(1 + 2vu + pu^2)^2} \frac{du}{u}$ in the direction $(δp, δv)$, which is positive unless $δp = δv = 0$. So the Hessian is positive definite. (iii) The last two terms decrease strictly in $v$ and the others do not contain it. (iv) A strictly convex continuous function on a compact convex set has one minimizer; by (iii) it lies on $v = \sqrt{pq}$. ∎

So the family has exactly one minimizer $(ϱ, c)$ with $c ≥ 0$; write $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ for its variance. Let $G_s(p, q) = W_s(p, q, \sqrt{pq})$ on $[0, p_s] \times [0, 1]$, the variance of the family in the variables $p$, $q$.

*Claim (strong convexity).* $G_s$ is convex, and $G_s(p, q) - \frac{1}{2} (m_p\,p^2 + m_q\,q^2)$ is convex for

$$m_p = \tfrac{1}{16}\,\mathbb{E}\big[R^{-2} + R^2\big] + \tfrac{1}{8}, \qquad m_q = \tfrac{1}{16}\,\mathbb{E}\,R^2.$$

*Proof.* The composition of the convex function $(p, q, v) \mapsto W_s$, decreasing in $v$, with the concave $v = \sqrt{pq}$ is convex. The terms of $W_s$ in $p$ alone have second derivative at least $m_p$, since $\mathrm{Li_2}''(z) = \sum_{n ≥ 2} \frac{n - 1}{n} z^{n-2} ≥ \frac{1}{2}$. The term in $q$ alone has second derivative $2\,\mathbb{E} \int_0^1 \frac{R^2 u\,du}{((1 + Ru)^2 - 4Ru\,q)^2} ≥ 2\,\mathbb{E}\,R^2 \int_0^1 \frac{u\,du}{16} = m_q$. Subtracting the two quadratics from these terms leaves them convex. ∎

Consequently a stationary point of $G_s$ in the open rectangle is the minimizer, and for an anchor $(p_0, q_0)$ with gradient $(e_p, e_q)$ of $G_s$ the minimizer $(p, q)$ satisfies

$$m_p\,(p - p_0)^2 + m_q\,(q - q_0)^2 ≤ \frac{e_p^2}{m_p} + \frac{e_q^2}{m_q}.$$

In the variables $(ϱ, c)$, and likewise $(t_c, θ)$, the Hessian of the variance of the family at an interior stationary point is positive definite, since the change of variables is regular there.

*Lemma (supporting hyperplane).* Let $(p_0, q_0, v_0)$ with $v_0 = \sqrt{p_0 q_0} > 0$ be a point of $\mathcal{C}_s$ at which $W_s$ is differentiable, with partial derivatives $W_p$, $W_q$, $W_v < 0$, and let $e_p = W_p + W_v \frac{v_0}{2p_0}$, $e_q = W_q + W_v \frac{v_0}{2q_0}$, the gradient of $G_s$. Then

$$\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s ≥ W_s(p_0, q_0, v_0) + \min_{0 ≤ p ≤ p_s} e_p\,(p - p_0) + \min_{0 ≤ q ≤ 1} e_q\,(q - q_0).$$

*Proof.* By convexity $W_s(p, q, \sqrt{pq}) ≥ W_s(p_0, q_0, v_0) + W_p (p - p_0) + W_q (q - q_0) + W_v (\sqrt{pq} - v_0)$. The geometric mean is concave, so $\sqrt{pq} - v_0 ≤ \frac{v_0}{2p_0}(p - p_0) + \frac{v_0}{2q_0}(q - q_0)$, and $W_v < 0$. ∎

The partial derivatives have closed forms in the phase: with $a = 2q - 1$, $b = \sqrt{p - v^2}$, $I_0(y) = \frac{1}{b} \arctan\frac{by}{1 + vy}$ and $I_1(y) = \frac{1}{2p} [\ln(1 + 2vy + py^2) - 2v\,I_0(y)]$,

$$W_q = \tfrac{1}{2}\,\mathbb{E}\,\frac{1}{\sqrt{1 - a^2}} \arctan\frac{R \sqrt{1 - a^2}}{1 - aR}, \qquad W_v = -\tfrac{1}{2} \big[I_0(1) + \mathbb{E}\,I_0(R)\big],$$

$$W_p = -\frac{1}{8p} \big[\mathbb{E} \ln(1 - p/R) + \mathbb{E} \ln(1 - pR) + 2 \ln(1 - p)\big] - \tfrac{1}{4} \big[I_1(1) + \mathbb{E}\,I_1(R)\big],$$

from $\int_0^y \frac{dw}{1 + 2vw + pw^2} = I_0(y)$, $\int_0^y \frac{w\,dw}{1 + 2vw + pw^2} = I_1(y)$ and $\partial_b \mathrm{D}(r, b) = \frac{1}{\sqrt{1 - b^2}} \arctan\frac{r \sqrt{1 - b^2}}{1 - br}$.

## 4. The pole configuration and the minimum of the family

The origin of $\mathcal{C}_s$ is $A_{\mathrm{P}}$. $W_s$ is continuously differentiable up to the origin, with

$$W_s(p, q, v) = W_s(0, 0, 0) + \mathsf{b}_s\,p + \mathsf{a}_s\,q - \mathsf{c}_s\,v + o(p + q + v),$$

$$\mathsf{a}_s = \tfrac{1}{4} \big(1 - \tfrac{2s}{π}\big), \qquad \mathsf{b}_s = \tfrac{1}{8} \big(\tfrac{4}{d} - 1 - \mathbb{E}\,R^2\big), \qquad \mathsf{c}_s = \tfrac{1}{2} (1 + \mathbb{E}\,R),$$

all three positive: $\partial_q$ of the second term at $q = 0$ is $\frac{1}{2} \mathbb{E} \frac{R}{1 + R} = \frac{1}{4} \mathbb{E} (1 - x)$ with $\mathbb{E}\,x = \frac{2s}{π}$; $\partial_p$ collects $\frac{1}{8} \mathbb{E} (R^{-1} + R) + \frac{1}{4} - \frac{1}{8} - \frac{1}{8} \mathbb{E} R^2$ with $\mathbb{E} (R^{-1} + R) = \frac{4}{d} - 2$; and $\partial_v$ is $-\frac{1}{2} - \frac{1}{2} \mathbb{E} R$.

*Claim.* $A_{\mathrm{P}}$ is the minimizer of the family if and only if $Δ_{\mathrm{P}}(s) := 4\,\mathsf{a}_s \mathsf{b}_s - \mathsf{c}_s^2 ≥ 0$.

*Proof.* $W_s$ is convex, so the origin minimizes it on $\mathcal{C}_s$ if and only if its derivative there is nonnegative along every direction $(p, q, v)$ of the cone $v^2 ≤ pq$. The smallest value of $\mathsf{b}_s p + \mathsf{a}_s q - \mathsf{c}_s v$ at given $p$, $q$ is at $v = \sqrt{pq}$, and $\mathsf{b}_s p + \mathsf{a}_s q - \mathsf{c}_s \sqrt{pq} ≥ 0$ for all $p, q ≥ 0$ exactly when $\mathsf{c}_s^2 ≤ 4 \mathsf{a}_s \mathsf{b}_s$. ∎

With $J = \frac{2 \arccos s}{π d}$: $\mathsf{c}_s = \mathbb{E} \frac{1}{1 + x} = J$, and $\mathbb{E} R^2 = 1 + 4sJ'$ with $J' = \frac{dJ}{ds} = \frac{sJ - 2/π}{d^2}$, so that

$$Δ_{\mathrm{P}}(s) = \big(1 - \tfrac{2s}{π}\big) \Big(\frac{1}{2d} - \frac{1}{4} - \frac{s J'}{2}\Big) - J^2.$$

*Theorem (the minimizer of the family).* $Δ_{\mathrm{P}}$ has exactly one zero $s_{\mathrm{P}}$ in $(0, 1)$, and $0.90320 < s_{\mathrm{P}} < 0.90322$, that is $64.58° < ι_{\mathrm{P}} < 64.59°$.

- For $s_{\mathrm{P}} ≤ s < 1$ the minimizer of the family is $A_{\mathrm{P}}$.
- For $0 < s < s_{\mathrm{P}}$ the minimizer has $0 < ϱ < e^{-β}$ and $0 < c < 1$: its cap points are off the poles and strictly outside the band, and its equatorial points are neither antipodal nor coincident. It is the only stationary point of the family with $0 < ϱ < e^{-β}$ and $0 < c < 1$.

*Proof.* By interval enclosure (§12), $Δ_{\mathrm{P}} < 0$ on $(0, \frac{9}{10}]$, $Δ_{\mathrm{P}}' > 0$ on $[\frac{9}{10}, \frac{91}{100}]$, $Δ_{\mathrm{P}} > 0$ on $[\frac{91}{100}, \frac{19}{20}]$, and $Δ_{\mathrm{P}}(0.90320) < 0 < Δ_{\mathrm{P}}(0.90322)$. For $s ≥ \frac{19}{20}$: $J$ is decreasing, so $-\frac{sJ'}{2} ≥ 0$, and $Δ_{\mathrm{P}}(s) ≥ (1 - \frac{2}{π}) \big(\frac{1}{2 d(19/20)} - \frac{1}{4}\big) - J(\tfrac{19}{20})^2 > 0.07$. This gives the zero and the first item.

Let $s < s_{\mathrm{P}}$, so that the origin is not the minimizer, and consider the sides of the rectangle of $(p, q)$. On $p = 0$, $G_s(0, q) = W_s(0, q, 0)$ increases in $q$, so the smallest value on this side is at the origin and the minimizer is not on it. On $q = 0$ with $p > 0$, $\partial_q G_s = W_q + W_v \frac{\sqrt{p}}{2 \sqrt{q}} \to -\infty$ as $q \to 0$. On $q = 1$, $W_q = \frac{1}{2} \mathbb{E} \frac{R}{1 - R} = +\infty$ while $W_v$ is bounded. On $p = p_s$, where the cap points are on the edge of the band,

$$8p\,\partial_p G_s ≥ \mathbb{E}\big[-\ln(1 - p/R) - \ln(1 - pR)\big] - 2 \ln(1 - p) - 2 \ln(1 + \sqrt{p}) - 2\,\mathbb{E} \ln(1 + \sqrt{p}\,R),$$

from $\partial_ϱ \mathrm{D}(ϱ y, -c) = -\frac{\ln(1 + 2cϱy + ϱ^2y^2)}{2ϱ}$ and $c ≤ 1$. The right side is positive at $p = p_s$: for $s ≤ \frac{1}{10}$ because $1 - p_s ≤ \frac{2}{11} < \frac{1}{4}$ makes $-2 \ln(1 - p) > 4 \ln 2$, which exceeds the two negative terms, and for $\frac{1}{10} ≤ s ≤ \frac{91}{100}$ by interval enclosure (§12). So the convex function $G_s$ decreases when $p$ leaves $p_s$, and the minimizer is not on this side. The minimizer is therefore in the open rectangle, and a stationary point there is the minimizer by §3. ∎

The minimizer depends continuously on $s$, by uniqueness and compactness. As $s$ increases to $s_{\mathrm{P}}$ it tends to $A_{\mathrm{P}}$: the cap points reach the poles and the equatorial points become antipodal together.

*Claim (rate at $s_{\mathrm{P}}$).* As $s \uparrow s_{\mathrm{P}}$ the minimizer satisfies

$$ϱ^2 = \mathsf{K}\,(s_{\mathrm{P}} - s) + O\big((s_{\mathrm{P}} - s)^2\big), \qquad \frac{c}{ϱ} \to η_{\mathrm{P}} = \frac{\mathsf{c}_s}{2 \mathsf{a}_s}\Big|_{s_{\mathrm{P}}}, \qquad \mathsf{K} = \frac{Δ_{\mathrm{P}}'(s_{\mathrm{P}})}{8\,\mathsf{a}_{s_{\mathrm{P}}}\,\mathsf{J}_{\mathrm{P}}} > 0,$$

with $\mathsf{J}_{\mathrm{P}} = \frac{1}{2}\,δ^{\mathsf{T}} \nabla^2 W_{s_{\mathrm{P}}}(0)\,δ$ for $δ = (1, η_{\mathrm{P}}^2, η_{\mathrm{P}})$. So $ϱ$ and $c$ vanish like $\sqrt{s_{\mathrm{P}} - s}$, and the colatitude $2 \arctan ϱ$ of the cap points like $2 \sqrt{\mathsf{K} (s_{\mathrm{P}} - s)}$.

*Proof.* Near $s_{\mathrm{P}} < 1$, $R$ is bounded away from 0 and $W_s$ is analytic in a neighbourhood of the origin, also for small negative $p$. Put $q = pη^2$, $v = pη$ and $Φ(s, p, η) = W_s(p, pη^2, pη) - W_s(0, 0, 0) = p\,L_s(η) + p^2\,\mathsf{J}_s(η) + O(p^3)$, with $L_s(η) = \mathsf{b}_s + \mathsf{a}_s η^2 - \mathsf{c}_s η$ and $\mathsf{J}_s(η) = \frac{1}{2} (1, η^2, η) \nabla^2 W_s(0) (1, η^2, η)^{\mathsf{T}} > 0$, the Hessian being positive definite (§3). An interior stationary point of the family solves $\partial_p Φ = 0$ and $p^{-1} \partial_η Φ = 0$, that is

$$L_s(η) + 2p\,\mathsf{J}_s(η) + O(p^2) = 0, \qquad L_s'(η) + p\,\mathsf{J}_s'(η) + O(p^2) = 0.$$

At $s_{\mathrm{P}}$, $L_s$ has the double zero $η_{\mathrm{P}}$, so $(p, η) = (0, η_{\mathrm{P}})$ is a solution, and the Jacobian in $(p, η)$ there is $\begin{pmatrix} 2\mathsf{J}_{\mathrm{P}} & 0 \\ \mathsf{J}_{\mathrm{P}}' & 2\mathsf{a}_s \end{pmatrix}$, invertible. The implicit function theorem gives a smooth solution $(p(s), η(s))$, with $p'(s_{\mathrm{P}}) = -\frac{\partial_s L_s(η_{\mathrm{P}})}{2 \mathsf{J}_{\mathrm{P}}}$. Since $\min_η L_s = \frac{Δ_{\mathrm{P}}(s)}{4 \mathsf{a}_s}$ and $Δ_{\mathrm{P}}(s_{\mathrm{P}}) = 0$, $\partial_s L_s(η_{\mathrm{P}}) = \frac{Δ_{\mathrm{P}}'(s_{\mathrm{P}})}{4 \mathsf{a}_s}$, which is positive (§4). So $p(s) > 0$ for $s < s_{\mathrm{P}}$ close to $s_{\mathrm{P}}$, the solution is a stationary point of $G_s$ in the open rectangle, and by §3 it is the minimizer. ∎

## 5. Comparison with Mercator: attainment from 51.17°

Let $A_1 = A(ϱ_1, c_1)$ with $ϱ_1 = \frac{19243}{100000}$ and $c_1 = \frac{11}{25}$: equatorial points at longitudes $\pm 63.90°$, cap points at latitudes $\pm 68.21°$.

*Claim.* For fixed $ϱ ≤ e^{-β(s'')}$ and $c ≥ 0$, and $s' < s''$,

$$\big[\mathcal{V}_s(A(ϱ, c)) - \mathcal{V}_s(A_{\mathrm{M}})\big]_{s'}^{s''} ≤ \int_{s'}^{s''} \Big(2 \operatorname{Cov}(f_\ast, d_\ast) - \mathbb{E}\,\frac{Z \ln(1 - ϱ^2/R)}{4 (1 - x^2)} + \mathbb{E}\,\frac{Z \ln(1 + 2cϱR + ϱ^2R^2)}{2 (1 - x^2)} - \frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}})\Big)\,ds, \qquad d_\ast = \frac{Z (\frac{1}{2} - x)}{1 - x^2}.$$

*Proof.* As in `first-attainment.md` §2: $\frac{1}{4} \mathbb{E}[\mathrm{Li_2}(R) + \mathrm{D}(R, 2c^2 - 1)] + \frac{1}{8} \mathbb{E}\,\mathrm{Li_2}(ϱ^2 R)$ is nonincreasing in $s$, having nonnegative coefficients in $R$, and the integrand is the derivative of the remaining terms. ∎

*Theorem (attainment from $\frac{779}{1000}$).* For $\frac{779}{1000} ≤ s ≤ 1$, that is $ι ≥ 51.17°$, every minimizer of $\mathcal{V}_s$ is a p2 configuration, and the infimum of the variance over p2 configurations is attained.

*Proof.* At $s = \frac{779}{1000}$, $\mathcal{V}_s(A_1) - \mathcal{V}_s(A_{\mathrm{M}}) < -2.8 \times 10^{-5}$, and on $[\frac{779}{1000}, \frac{4}{5}]$ the integrand of the claim for $A_1$ is below $-0.120$, both by interval enclosure (§12). So $\mathcal{V}_s(A_1) < \mathcal{V}_s(A_{\mathrm{M}})$ on that interval, and Mercator is not a minimizer there. For $s ≥ \frac{39}{50}$ this is `first-attainment.md` §2. A minimizer is Mercator or a p2 configuration. ∎

*Theorem (the minimum of the family against Mercator).*

- $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s > \mathcal{V}_s(A_{\mathrm{M}})$ for $0 < s ≤ \frac{389}{500}$.
- On $[\frac{389}{500}, \frac{779}{1000}]$, $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ is strictly decreasing and has exactly one zero $s_{\mathrm{e}}$, which is therefore its only zero in $(0, 1)$.
- $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s < \mathcal{V}_s(A_{\mathrm{M}})$ for $\frac{779}{1000} ≤ s < 1$.

*Proof.* For $s ≤ \frac{31}{50}$ every p2 configuration has a larger variance than Mercator (`mercator-limit.md` §2). On $[\frac{31}{50}, \frac{389}{500}]$ the lower bound of the lemma of §3, enclosed over intervals of $s$ at anchors near the minimizer, exceeds $\mathcal{V}_s(A_{\mathrm{M}})$ at the upper end of each interval (§12); at $\frac{389}{500}$ it gives $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}}) > 1.5 \times 10^{-4}$. On each of 20 equal intervals $[s', s'']$ of $[\frac{389}{500}, \frac{779}{1000}]$ the minimizer $(p, q)$ lies, for every $s$ of the interval, in a box around an anchor given by the inequality of §3 with enclosed residuals, and over that box and interval the integrand of the claim is below $-0.118$ (§12). For $s' ≤ s_1 < s_2 ≤ s''$ the minimizer at $s_1$ is a member of the family at $s_2$, so $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_{s_2} ≤ \mathcal{V}_{s_2}$ of that member, and the claim gives $[\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})]_{s_1}^{s_2} < 0$. The difference is positive at $\frac{389}{500}$ and at most $\mathcal{V}_s(A_1) - \mathcal{V}_s(A_{\mathrm{M}}) < 0$ at $\frac{779}{1000}$. The third item holds on $[\frac{779}{1000}, \frac{4}{5}]$ because $A_1$ is a member of the family, and from $\frac{4}{5}$ on by the claim below. ∎

*Claim ($A_{\mathrm{P}}$ against Mercator).* $\mathcal{V}_s(A_{\mathrm{P}}) < \mathcal{V}_s(A_{\mathrm{M}})$ for $\frac{4}{5} ≤ s < 1$.

*Proof.* On $[\frac{4}{5}, \frac{97}{100}]$ by interval enclosure of $\operatorname{Var} f_\ast + \frac{1}{8} \mathbb{E}\,\mathrm{Li_2}(R^2)$ (§12). For the rest, with $Y = \lvert T \rvert$: $f_\ast = \frac{Y}{2} - \ln\cosh Y$ has derivative $\frac{1}{2} - \tanh Y$ in $[-\frac{1}{2}, \frac{1}{2}]$, so $\operatorname{Var} f_\ast ≤ \frac{1}{4} \operatorname{Var} Y$; $Y = \ln\cosh Y + \ln(1 + x)$, where the first term has variance $\mathcal{V}_s(A_{\mathrm{M}})$, the zonal field of Mercator being $-\ln\cosh T$, and the second has range at most $\ln 2$; and $\mathrm{Li_2}(z) ≤ \frac{π^2}{6} z$ on $[0, 1]$. Hence

$$\mathcal{V}_s(A_{\mathrm{P}}) ≤ \tfrac{1}{4} \big(\sqrt{\mathcal{V}_s(A_{\mathrm{M}})} + \tfrac{\ln 2}{2}\big)^2 + \tfrac{π^2}{48}\,\mathbb{E}\,R^2.$$

The difference $\mathcal{V}_s(A_{\mathrm{M}}) - \frac{1}{4} (\sqrt{\mathcal{V}_s(A_{\mathrm{M}})} + \frac{\ln 2}{2})^2 - \frac{π^2}{48} \mathbb{E} R^2$ is increasing in $s$ once $3 \sqrt{\mathcal{V}_s(A_{\mathrm{M}})} > \frac{\ln 2}{2}$, since $\mathcal{V}_s(A_{\mathrm{M}})$ increases and $\mathbb{E} R^2$ decreases; at $s = \frac{97}{100}$ it is above 0.0137 and $3 \sqrt{\mathcal{V}_s(A_{\mathrm{M}})} - \frac{\ln 2}{2} > 1$ (§12). ∎

Numerically $s_{\mathrm{e}} = 0.778818$, 51.15°. $s_{\mathrm{e}}$ is the inclination from which this family contains a configuration as good as Mercator; it bounds the onset of attainment from above, and by `identification.md` it is that onset: below it Mercator is the only minimizer. The ranges of $s$ and the attainment of the infimum over p2 configurations:

| range | infimum of the variance over p2 configurations |
|---|---|
| $0 < s ≤ \frac{13}{20}$, $ι ≤ 40.54°$ | $\mathcal{V}_s(A_{\mathrm{M}})$, not attained; Mercator is the only minimizer |
| $\frac{13}{20} < s < \frac{779}{1000}$ | not decided in this note; by `identification.md`, $\mathcal{V}_s(A_{\mathrm{M}})$ and not attained below $s_{\mathrm{e}}$, attained from $s_{\mathrm{e}}$ on |
| $\frac{779}{1000} ≤ s ≤ 1$, $ι ≥ 51.17°$ | attained; every minimizer is a p2 configuration |

## 6. Comparison with the two-ring family

*Theorem.* There is $s_{\mathrm{er}}$ with $0.940 < s_{\mathrm{er}} < 0.944$ such that

$$\begin{aligned} \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s &> \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s && \text{for } 0 < s < s_{\mathrm{e}}, \\ \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s &< \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s && \text{for } s_{\mathrm{e}} < s < s_{\mathrm{er}}, \\ \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s &> \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s && \text{for } s_{\mathrm{er}} < s < 1, \end{aligned}$$

with equality at $s_{\mathrm{e}}$ and $s_{\mathrm{er}}$. For the polar orbit the variance of $A_{\mathrm{P}}$ is also above $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$.

*Proof.* $s_{\mathrm{e}} < \frac{779}{1000} < s_{\mathrm{a}}$. For $s ≤ s_{\mathrm{a}}$, $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s = \mathcal{V}_s(A_{\mathrm{M}})$, and §5 gives the signs up to $s_{\mathrm{a}}$. For $s ≥ s_{\mathrm{a}}$, $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ is the variance of the minimum of the two-ring family, and $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s ≤ \mathcal{V}_s(A_{\mathrm{P}})$ with equality for $s ≥ s_{\mathrm{P}}$ (§4). The following hold by interval enclosure (§12).

- On $[\frac{163}{200}, \frac{187}{200}]$, $\mathcal{V}_s(A_{\mathrm{P}})$ is below the smallest value of $\hat{F}(s, ω)$ over the phase bracket that contains the minimum, hence below $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$.
- On $[\frac{187}{200}, \frac{19}{20}]$, where $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s = \mathcal{V}_s(A_{\mathrm{P}})$, the difference $\mathcal{V}_s(A_{\mathrm{P}}) - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ has a positive derivative, above 0.126; it is negative at $s = 0.940$ and positive at $0.944$.
- On $[\frac{19}{20}, \frac{997}{1000}]$, $\mathcal{V}_s(A_{\mathrm{P}}) > \hat{F}(s, \frac{5}{8}) ≥ \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$.
- On $[\frac{997}{1000}, 1]$: $\mathcal{V}_s(A_{\mathrm{P}}) ≥ \operatorname{Var} f_\ast > 0.0368$, while $\hat{F}(s, \frac{5}{8}) < 0.0349$.

In the second item the two derivatives are as follows. For $A_{\mathrm{P}}$, with $\frac{d}{ds} \frac{1}{8} \mathrm{Li_2}(R^2) = \frac{Z \ln(1 - R^2)}{2 (1 - x^2)}$ and $1 - R^2 = \frac{4x}{(1 + x)^2}$,

$$\frac{d}{ds} \mathcal{V}_s(A_{\mathrm{P}}) = 2 \operatorname{Cov}\Big(f_\ast, \frac{Z (\frac{1}{2} - x)}{1 - x^2}\Big) + \tfrac{1}{2}\,\mathbb{E}\,\frac{Z\,[\ln Z + \ln(4s) - 2 \ln(1 + x)]}{1 - x^2}.$$

For the member of phase $ω$ of the two-ring family let $y = s \sin ω$, $Y = \lvert T \rvert = \operatorname{artanh} x$, $t = \operatorname{artanh} y$, $μ = \max(Y, t)$ and $g = μ - \ln\cosh Y$, so that $\hat{F}(s, ω) = \operatorname{Var} g + \frac{1}{8} \mathbb{E}[\mathrm{Li_2}(e^{-4\lvert Y - t \rvert}) + \mathrm{Li_2}(e^{-4(Y + t)})] + \frac{1}{4} \mathbb{E}\,\mathrm{Li_2}(-e^{-4μ})$ (`two-ring-family.md` §7). At fixed phases, $\dot{Y} = \frac{Z}{1 - x^2}$, $\dot{t} = \frac{\sin ω}{1 - y^2}$, and $\dot{μ}$ is $\dot{t}$ where $Z < \sin ω$ and $\dot{Y}$ elsewhere. $\lvert Y - t \rvert$ and $Y + t$ are nondecreasing in $s$, as in `classification.md` §2, so the two terms with positive coefficients are nonincreasing, and $\frac{d}{ds} \frac{1}{4} \mathrm{Li_2}(-e^{-4μ}) = \dot{μ} \ln(1 + e^{-4μ})$. Hence

$$\partial_s \hat{F}(s, ω) ≤ 2 \operatorname{Cov}(g, \dot{g}) + \mathbb{E}\big[\dot{μ} \ln(1 + e^{-4μ})\big], \qquad \dot{g} = \dot{μ} - \frac{xZ}{1 - x^2},$$

and at the minimum of the family the derivative of $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ is this partial derivative, the phase being stationary and depending smoothly on $s$ (`two-ring-family.md` §6). The difference of the first expression and the bound, the latter taken over the phase bracket, is what is enclosed. In the last item, for two independent phases restricted to $[\frac{3π}{16}, \frac{π}{2}]$, an event of probability $(\frac{5}{8})^2$: $\operatorname{Var} f_\ast = \frac{1}{2} \mathbb{E} (f_\ast - f_\ast')^2 ≥ (\frac{5}{8})^2 \operatorname{Var}[f_\ast \mid \text{the restriction}]$, and on that range $x ≥ \frac{1}{2}$, where $f_\ast$ and $\partial_s f_\ast = \frac{Z (\frac{1}{2} - x)}{1 - x^2}$ both decrease in $Z$, since $\frac{d}{dx} \frac{x (\frac{1}{2} - x)}{1 - x^2} = \frac{1 - 4x + x^2}{2 (1 - x^2)^2} < 0$ for $x > 2 - \sqrt{3}$; so every squared difference increases with $s$ and the conditional variance at $s = \frac{997}{1000}$ bounds it from below. ∎

Numerically $s_{\mathrm{er}} = 0.941742$, 70.35°. Between $s_{\mathrm{a}}$ and $s_{\mathrm{er}}$ the minimum of the two-ring family is a strict local minimum of $\mathcal{V}_s$ (`two-ring-family.md` §8) and is not a minimizer; above $s_{\mathrm{er}}$ the same holds for $A_{\mathrm{P}}$ (§9). Which of the two, if either, is an optimal p2 configuration at an inclination is not decided here.

## 7. Stationarity and the Hessian among all p2 configurations

The reflection $σ$ in the equator and the reflection $τ$ in the plane of the meridians 0 and $π$ map a member $A(ϱ, c)$ to itself, $σ$ exchanging the two cap points and $τ$ the two equatorial points, and they preserve $\mathcal{V}_s$. In the coordinates $(t_1, \dots, t_4, λ_1, \dots, λ_4)$ of the four cone points, equatorial points first, with unit vectors $e_1, \dots, e_8$, the two reflections act on the displacements from a member by

$$σ: (δt_1, δt_2, δt_3, δt_4; δλ_1, δλ_2, δλ_3, δλ_4) \mapsto (-δt_1, -δt_2, -δt_4, -δt_3; δλ_1, δλ_2, δλ_4, δλ_3),$$

$$τ: (δt_1, δt_2, δt_3, δt_4; δλ_1, δλ_2, δλ_3, δλ_4) \mapsto (δt_2, δt_1, δt_3, δt_4; -δλ_2, -δλ_1, -δλ_3, -δλ_4).$$

The displacements split into four pairs according to the signs under $(σ, τ)$:

| signs | displacements | name |
|---|---|---|
| $(+, +)$ | $e_3 - e_4$, $e_5 - e_6$ | the family: $t_c$ and $θ$ |
| $(-, +)$ | $e_1 + e_2$, $e_3 + e_4$ | latitude shifts: both equatorial points, or both cap points, to the north |
| $(-, -)$ | $e_1 - e_2$, $e_7 - e_8$ | mixed tilt: the equatorial points to opposite sides, the cap points to opposite longitudes |
| $(+, -)$ | $e_5 + e_6 - e_7 - e_8$, $e_5 + e_6 + e_7 + e_8$ | twist of the equatorial pair against the cap pair, and the common rotation |

*Claim.* At a member with $0 < ϱ < e^{-β}$ and $0 < c < 1$, where $\mathcal{V}_s$ is twice differentiable, the gradient of $\mathcal{V}_s$ lies in the span of the family, and the Hessian has no entries between different pairs of the table. In particular the minimizer of the family for $s < s_{\mathrm{P}}$ is a stationary point of $\mathcal{V}_s$ among all p2 configurations, the family block of its Hessian is positive definite, and the common rotation is a null direction.

*Proof.* The gradient is invariant under $σ$ and $τ$, and the invariant displacements are those of the first row. The Hessian commutes with both, so it maps each simultaneous eigenspace into itself. The family block is positive definite by §3, and $\mathcal{V}_s$ is invariant under rotation. ∎

**Second derivatives.** The entries of the Hessian are taken from `configuration-variations.md` §4 in coordinates: for a pair of cone points $j ≠ l$, with $r = r_j r_l$, $λ_{jl} = λ_j - λ_l$, $N = 1 - 2r \cos λ_{jl} + r^2$, $P = \frac{1 - r^2}{N}$, $ε_j = \operatorname{sgn}(t_j - T)$, $g_j = \lvert T - t_j \rvert - \ln\cosh T$ and the density $h_i$ of $T$.

**The blocks along the branch.** Write the minimizer as $q = pη^2$, $v = pη$, and let

$$N_+ = 1 + 2pη + p, \qquad N_- = 1 + 2pηR + pR^2, \qquad P_{\mathrm{e}} = \mathbb{E}\,\frac{1 - R^2}{(1 + R)^2 - 4qR},$$

$$S_+ = \frac{2 (η + 1)}{N_+}, \qquad S_- = 2\,\mathbb{E}\,\frac{ηR + R^2}{N_-}, \qquad S = \tfrac{1}{2} (S_+ + S_-).$$

The three kinds of pairs enter as follows. The equatorial pair has $r = R$, $\cos λ_{jl} = 2q - 1$, both $ε = -\operatorname{sgn} T$, mean of $P$ equal to $P_{\mathrm{e}}$, and at $T = 0$: $N = 4 (1 - q)$ and $g_l - \mathbb{E} g_l = -M$. The cap pair has $r = p$, $\cos λ_{jl} = 1$, $ε = \pm 1$ and $P = \frac{1 + p}{1 - p}$. An equatorial point with a cap point has $r = ϱ$ on one half of the track and $ϱR$ on the other, $\cos λ_{jl} = -c$, mean of $P$ equal to $P_{\mathrm{x}} = \frac{1}{2} \big(\frac{1 - p}{N_+} + \mathbb{E} \frac{1 - pR^2}{N_-}\big) = 1 - pS$, and at $T = 0$: $N = N_+$ and $g_l - \mathbb{E} g_l = G$, with $G = -\frac{1}{2} \mathbb{E} \ln(1 - x^2)$. With the density $\frac{1}{πs}$ at the equator, the diagonal entry of an equatorial ordinate is

$$\frac{κ}{16} + \tfrac{1}{8} \Big(P_{\mathrm{e}} - 1 + \tfrac{2}{πs} \big[-M + \ln(4 (1 - q))\big]\Big) + \tfrac{1}{4} \Big(P_{\mathrm{x}} - 1 + \tfrac{2}{πs} \big[G + \ln N_+\big]\Big),$$

and the entry between the two equatorial ordinates is $\frac{1}{8} P_{\mathrm{e}}$. Inserting $κ$ and projecting on $e_1 \pm e_2$ gives the first diagonal entries of the two blocks,

$$\mathsf{e}_\pm = -\tfrac{1}{2} + \tfrac{1}{8} P_{\mathrm{e}} + \tfrac{1}{4} (1 - pS) + \frac{\ln(8s) + \frac{1}{2} \ln(1 - q) - M + G + \ln N_+}{2πs} \pm \tfrac{1}{8} P_{\mathrm{e}}.$$

The diagonal entry of a cap ordinate is $\frac{1}{4} \mathbb{E}\big[\frac{p/R}{1 - p/R} + \frac{pR}{1 - pR}\big] + \frac{1}{8} \big(\frac{1 + p}{1 - p} - 1\big) + \frac{1}{4} (P_{\mathrm{x}} - 1)$ and the entry between the two is $\frac{1}{8} \big(1 - \frac{1 + p}{1 - p}\big)$, which along $e_3 + e_4$ gives $p\,\mathsf{C}$; each entry between an equatorial and a cap ordinate is $\pm\frac{1}{16} \big(\mathbb{E} \frac{1 - pR^2}{N_-} - \frac{1 - p}{N_+}\big)$, which projects to $\pm\frac{p}{8} (S_+ - S_-)$. The longitudes form a graph Laplacian with weights $\frac{1}{8} (1 - \mathbb{E} P)$ on the pairs: along $e_7 - e_8$ it gives $p\,\mathsf{L}$, and along the twist $\frac{1}{2} (1 - P_{\mathrm{x}}) = \frac{pS}{2}$. The entries between an equatorial ordinate and a cap longitude are $\pm\frac{\sqrt{1 - q}}{8} \big(\mathbb{E} \frac{ϱR}{N_-} - \frac{ϱ}{N_+}\big)$, with signs $+, -, -, +$ for $(t_1, λ_3)$, $(t_1, λ_4)$, $(t_2, λ_3)$, $(t_2, λ_4)$. Here

$$\mathsf{C} = \tfrac{1}{4} \Big(\mathbb{E}\Big[\frac{1}{R - p} + \frac{R}{1 - pR}\Big] - S\Big), \qquad \mathsf{L} = \tfrac{1}{4} \Big(S - \frac{2}{1 - p}\Big).$$

So the latitude-shift block has diagonal $\mathsf{e}_+$, $p\,\mathsf{C}$ and off-diagonal entry $\pm\frac{p}{8}(S_+ - S_-)$; the mixed-tilt block, in the basis $\frac{e_1 - e_2}{\sqrt{2}}$, $\frac{e_7 - e_8}{\sqrt{2}}$, is

$$\begin{pmatrix} \mathsf{e}_- & \mathsf{m} \\ \mathsf{m} & p\,\mathsf{L} \end{pmatrix}, \qquad \mathsf{m} = \tfrac{1}{4} \sqrt{p (1 - q)}\,\Big(\mathbb{E}\,\frac{R}{N_-} - \frac{1}{N_+}\Big);$$

and the twist entry is $\frac{pS}{2} > 0$. The determinants are $p\,δ_{\mathrm{L}}$ and $p\,δ_{\mathrm{T}}$ with

$$δ_{\mathrm{L}} = \mathsf{e}_+ \mathsf{C} - \tfrac{p}{64} (S_+ - S_-)^2, \qquad δ_{\mathrm{T}} = \mathsf{e}_- \mathsf{L} - \tfrac{1 - q}{16} \Big(\mathbb{E}\,\frac{R}{N_-} - \frac{1}{N_+}\Big)^2,$$

which stay regular as $p \to 0$. §12 compares the blocks and both determinants with central differences of the variance.

**Smoothness and the first variations.** The second derivatives are continuous, and $\mathcal{V}_s$ is $C^\infty$ near a p2 configuration whose cone points lie off the edge of the band (`configuration-variations.md` §2). The first variations are those of `configuration-variations.md` §3. For this family, while $t_2 < t_1$ the signs $(ε_1, ε_2, ε_3, ε_4)$ are $(+,+,+,-)$, $(+,-,+,-)$, $(-,-,+,-)$ on the three pieces of the phase $U$ cut at $U_2$ and $U_1$, and their means are $\frac{2 U_1}{π}$, $\frac{2 U_2}{π}$, $1$, $-1$; with the first term of the identity (1) there removed, the integrand on each piece, the piece rescaled to $[0, 1]$, is analytic up to both ends.

## 8. The Hessian along the branch of minimizers

For $s < s_{\mathrm{P}}$ the minimizer of the family is a nondegenerate critical point of $\mathcal{V}_s$ modulo rotation exactly when $δ_{\mathrm{L}} ≠ 0$ and $δ_{\mathrm{T}} ≠ 0$, the family block and the twist entry being positive, and its number of negative eigenvalues is that of the latitude-shift and mixed-tilt blocks.

*Theorem (the degeneracies of the branch).* Along the minimizers of the family, $0 < s < s_{\mathrm{P}}$:

- $δ_{\mathrm{L}}$ has exactly one zero $s_1$, with $0.1192 < s_1 < 0.1197$; it is negative below and positive above.
- $δ_{\mathrm{T}}$ has exactly two zeros $s_2 < s_3$, with $0.1228 < s_2 < 0.1234$ and $0.3606 < s_3 < 0.3610$; it is positive below $s_2$, negative between them and positive above $s_3$.
- All three zeros are simple, and the Hessian has, modulo rotation, 3 negative eigenvalues for $s < s_1$, 2 for $s_1 < s < s_2$, 1 for $s_2 < s < s_3$ and none for $s_3 < s < s_{\mathrm{P}}$.

So for $s_3 < s < s_{\mathrm{P}}$, from 21.17° up to 64.58°, the minimizer of the family is a nondegenerate strict local minimum of $\mathcal{V}_s$ among all p2 configurations, modulo rotation, and for $s < s_3$ it is a saddle.

*Proof.* By interval enclosure in one program, with the expressions of §7 (§12). The stationarity equations are written as $F_1 = W_p - η^2 W_q = 0$, $F_2 = 2η W_q + W_v = 0$ in $(p, η)$, which stay regular at $p = 0$. On each of 376 intervals of $s$ covering $(0, s_{\mathrm{P}})$, a box in $(p, η)$ is shown to contain the solution for every $s$ of the interval by the inclusion of Krawczyk,

$$-\mathsf{M} F(s, z_0) + (I - \mathsf{M}\,\partial_z F)(B - z_0) \subset \operatorname{int}(B - z_0),$$

for an anchor $z_0$, a box $B$ and a fixed matrix $\mathsf{M}$, with $\partial_z F$ enclosed over $B$ by automatic differentiation in interval arithmetic; the solution is the minimizer by §3, the box satisfying $p > 0$, $η > 0$, $pη^2 < 1$ and $p < p_s$. Over the boxes, the signs of $δ_{\mathrm{L}}$ and $δ_{\mathrm{T}}$, or of their derivatives along the branch, are as follows.

| range of $s$ | verified | intervals |
|---|---|---|
| $(0, 0.05]$ | $\mathsf{e}_+ < 0$, $\mathsf{C} > 0$, $\mathsf{e}_- < 0$, $\mathsf{L} < 0$, $δ_{\mathrm{T}} > 0$ | 10 |
| $[0.05, 0.10]$ | $δ_{\mathrm{L}} < 0$, $δ_{\mathrm{T}} > 0$ | 10 |
| $[0.10, 0.12]$ | $δ_{\mathrm{L}}' > 0$, $δ_{\mathrm{T}} > 0$ | 20 |
| $[0.12, 0.13]$ | $δ_{\mathrm{L}}' > 0$, $δ_{\mathrm{T}}' < 0$ | 10 |
| $[0.13, 0.32]$ | $δ_{\mathrm{L}} > 0$, $δ_{\mathrm{T}} < 0$ | 64 |
| $[0.32, 0.40]$ | $δ_{\mathrm{L}} > 0$, $δ_{\mathrm{T}}' > 0$ | 80 |
| $[0.40, 0.90]$ | $δ_{\mathrm{L}} > 0$, $δ_{\mathrm{T}} > 0$ | 181 |
| $[0.90, s_{\mathrm{P}})$ | $δ_{\mathrm{L}} > 0$, $δ_{\mathrm{T}} > 0$, and $p' < 0$ along the solution through $(0, η_{\mathrm{P}})$ at $s_{\mathrm{P}}$ | 1 |

On the first range $\ln(8s)$ is bounded by $\ln 0.4$, which gives one negative eigenvalue in the latitude-shift block and two in the mixed-tilt block. Signs at $s$ = 0.10, 0.12, 0.13, 0.35, 0.37 and at the ends of the brackets place the zeros, and the signs of the derivatives make each unique and simple. At a simple zero of a $2 \times 2$ determinant one eigenvalue changes sign, which gives the count. ∎

A simple zero of the Hessian alone does not establish a bifurcating branch; `frozen/equatorial-pair-family-9.md` treats the three degeneracies.

## 9. The pole configuration among all p2 configurations

At $A_{\mathrm{P}}$ the coordinates $(t, λ)$ are singular for the two poles. Let $w_{\mathrm{N}} = e^{-t_{\mathrm{N}} + \mathrm{i}λ_{\mathrm{N}}}$ and $w_{\mathrm{S}} = e^{t_{\mathrm{S}} + \mathrm{i}λ_{\mathrm{S}}}$ be the stereographic coordinates of the two cone points near the poles, both 0 at $A_{\mathrm{P}}$, and take the orthonormal displacements

$$ϑ = \tfrac{δt_1 - δt_2}{\sqrt{2}}, \quad ϑ' = \tfrac{δt_1 + δt_2}{\sqrt{2}}, \quad α = \tfrac{δλ_1 - δλ_2}{\sqrt{2}}, \quad X_\pm = \tfrac{\operatorname{Re} w_{\mathrm{N}} \pm \operatorname{Re} w_{\mathrm{S}}}{\sqrt{2}}, \quad Y_\pm = \tfrac{\operatorname{Im} w_{\mathrm{N}} \pm \operatorname{Im} w_{\mathrm{S}}}{\sqrt{2}},$$

and the common rotation $\frac{δλ_1 + δλ_2}{\sqrt{2}}$, which does not move the poles. With $\mathsf{d}_s = -\frac{1}{4} + \frac{\ln(8s) - M + G}{2πs}$, $\mathsf{j}_s = \frac{2}{d} - 1$ and $\mathsf{k}_s = \frac{1}{2} (1 + \mathbb{E} R^2)$, the Hessian of $\mathcal{V}_s$ at $A_{\mathrm{P}}$ in these coordinates is the sum of

$$H_{α, X_+} = \begin{pmatrix} \mathsf{a}_s & -\frac{1}{2} \mathsf{c}_s \\ -\frac{1}{2} \mathsf{c}_s & \mathsf{b}_s \end{pmatrix}, \qquad H_{ϑ, Y_-} = \begin{pmatrix} \mathsf{d}_s & \frac{1}{4} (1 - \mathbb{E} R) \\ \frac{1}{4} (1 - \mathbb{E} R) & \frac{1}{4} (\mathsf{j}_s + \mathsf{k}_s - 1) \end{pmatrix},$$

and the entries $\mathsf{d}_s + \frac{s}{2π}$ for $ϑ'$, $\frac{1}{4} (\mathsf{j}_s - \mathsf{k}_s - 1)$ for $X_-$, $\frac{1}{4} (\mathsf{j}_s + \mathsf{k}_s + 1)$ for $Y_+$ and 0 for the rotation. The first block is the quadratic form $\mathsf{b}_s ϱ^2 + \mathsf{a}_s c^2 - \mathsf{c}_s ϱ c$ of §4, with $X_+ = -\sqrt{2}\,ϱ$ and $α = -\sqrt{2}\,c$ to first order on the family; its determinant is $\frac{1}{4} Δ_{\mathrm{P}}$. §12 compares all entries with central differences.

*Derivation.* The cap points contribute $(e^{T} w_{\mathrm{N}})^n + (e^{-T} w_{\mathrm{S}})^n$ to $\mathcal{A}_n$, of degree $n$ in $w_{\mathrm{N}}$, $w_{\mathrm{S}}$, and nothing to the zonal field beyond a constant; so only $n = 1, 2$ of $\frac{1}{8} \sum_n \mathbb{E} \lvert \mathcal{A}_n \rvert^2 / n^2$ enter the second order. At $A_{\mathrm{P}}$, $\mathcal{A}_1 = 0$ and $\mathcal{A}_2 = -2R$. With $r_0 = e^{-\lvert T \rvert}$, the first variation of $\mathcal{A}_1$ is

$$\sqrt{2}\,\Big[-r_0\,α + \cosh T\,X_+ + \sinh T\,X_- + \mathrm{i} \big(r_0 \operatorname{sgn} T\,ϑ + \cosh T\,Y_+ + \sinh T\,Y_-\big)\Big],$$

and $\frac{1}{8} \mathbb{E} \lvert \cdot \rvert^2$ of it gives, with $\mathbb{E} \cosh 2T = \mathsf{j}_s$ and the terms odd in $T$ averaging to 0, the entries $\frac{1}{4} (\mathsf{j}_s + 1)$ for $X_+$, $Y_+$ and $\frac{1}{4} (\mathsf{j}_s - 1)$ for $X_-$, $Y_-$, the entry $-\frac{1}{2} \mathbb{E} (r_0 \cosh T) = -\frac{1}{4} (1 + \mathbb{E} R)$ between $α$ and $X_+$, and $\frac{1}{2} \mathbb{E} (r_0 \lvert \sinh T \rvert) = \frac{1}{4} (1 - \mathbb{E} R)$ between $ϑ$ and $Y_-$. The cross term of $\mathcal{A}_2$ is $-\frac{1}{8} \mathbb{E}\big[R \operatorname{Re}(e^{2T} w_{\mathrm{N}}^2 + e^{-2T} w_{\mathrm{S}}^2)\big]$, and $\mathbb{E} (R e^{\pm 2T}) = \mathsf{k}_s$, which adds $-\frac{1}{4} \mathsf{k}_s$ to the entries of $X_\pm$ and $+\frac{1}{4} \mathsf{k}_s$ to those of $Y_\pm$. The entries of $ϑ$, $ϑ'$, $α$ alone are those of §7 at $p = q = 0$, where $P_{\mathrm{x}} = 1$, $N_+ = 1$ and $P_{\mathrm{e}} = \mathbb{E}\,x = \frac{2s}{π}$: $\mathsf{e}_- = \mathsf{d}_s$, $\mathsf{e}_+ = \mathsf{d}_s + \frac{s}{2π}$ and $\frac{1}{4} (1 - P_{\mathrm{e}}) = \mathsf{a}_s$. Finally $\frac{1}{4} (\mathsf{j}_s + 1 - \mathsf{k}_s) = \mathsf{b}_s$ and $\frac{1}{2} (1 + \mathbb{E} R) = \mathsf{c}_s$. ∎

*Theorem (the pole configuration).*

- For $0 < s < s_{\mathrm{P}}$, $A_{\mathrm{P}}$ is a saddle of $\mathcal{V}_s$.
- For $s_{\mathrm{P}} < s < 1$, $A_{\mathrm{P}}$ is a nondegenerate strict local minimum of $\mathcal{V}_s$ among all p2 configurations, modulo rotation.
- At $s = s_{\mathrm{P}}$, $A_{\mathrm{P}}$ is a strict local minimum modulo rotation, and its Hessian has exactly one further null direction, in the plane of $α$ and $X_+$.

*Proof.* The quadratic form $\mathsf{b}_s ϱ^2 + \mathsf{a}_s c^2 - \mathsf{c}_s ϱ c$ has $\mathsf{a}_s, \mathsf{b}_s > 0$ and is indefinite for $Δ_{\mathrm{P}} < 0$, positive definite for $Δ_{\mathrm{P}} > 0$ and semidefinite with a one-dimensional kernel at $s_{\mathrm{P}}$; the variance along the family, with $c$ of either sign, realizes it. This is the first item. For $\frac{9}{10} ≤ s < 1$ the block $H_{ϑ, Y_-}$ and the three remaining entries are positive, by bounds enclosed on $[\frac{9}{10}, \frac{19}{20}]$ and $[\frac{19}{20}, 1)$ (§12): $\mathsf{d}_s$ is bounded below through $M ≤ \ln(1 + \frac{2s}{π})$ and $G ≥ -\ln\frac{1 + d}{2}$, $\frac{1}{2} ≤ \mathsf{k}_s ≤ 1$, and $\frac{1}{4} (1 - \mathbb{E} R) ≤ \frac{s}{π + 2s}$. With the expressions above this gives the second item. At $s_{\mathrm{P}}$ the null direction lies in the subspace fixed by $σ$ and $τ$, on which $\mathcal{V}_s$ is $W_s$ with $v$ of either sign; $W_s(p, q, -v) ≥ W_s(p, q, v)$, so by §4 the origin is the strict minimum there. The first derivatives of $\mathcal{V}_s$ in the other displacements vanish along the fixed subspace by the two reflections, and the Hessian in them is positive definite at $A_{\mathrm{P}}$, hence in a neighbourhood. So $\mathcal{V}_s$ exceeds its value at the nearest point of the fixed subspace by a positive definite quadratic form in the other displacements, and that value exceeds $\mathcal{V}_s(A_{\mathrm{P}})$ off the origin. ∎

The first item holds without the program. For the polar orbit no local minimum has a cone point at a pole (`classification.md` §3), so $A_{\mathrm{P}}$ is not one at $s = 1$.

## 10. Numerical observations

Values in this section are numerical and enter no proof (§12).

| $s$ | $ι$ | $ϱ$ | $c$ | latitude of the cap points | $θ$ | $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ | $\mathcal{V}_s(A_{\mathrm{M}})$ | minimum of the two-ring family |
|---|---|---|---|---|---|---|---|---|
| 0.2 | 11.54° | 0.4641 | 0.5796 | 40.21° | 54.58° | 0.051136 | 0.000052 | |
| 0.4 | 23.58° | 0.3926 | 0.5659 | 47.13° | 55.54° | 0.031791 | 0.000949 | |
| 0.62 | 38.32° | 0.2926 | 0.5269 | 57.38° | 58.20° | 0.025913 | 0.007311 | |
| 0.7 | 44.43° | 0.2470 | 0.4956 | 62.25° | 60.29° | 0.025773 | 0.014003 | |
| 0.778 | 51.08° | 0.1932 | 0.4410 | 68.13° | 63.83° | 0.026574 | 0.026409 | 0.042015 |
| 0.779 | 51.17° | 0.1924 | 0.4400 | 68.22° | 63.89° | 0.026592 | 0.026629 | 0.041998 |
| 0.8 | 53.13° | 0.1752 | 0.4173 | 70.12° | 65.34° | 0.027007 | 0.031752 | 0.041575 |
| 0.83 | 56.10° | 0.1473 | 0.3740 | 73.24° | 68.04° | 0.027791 | 0.041140 | 0.040736 |
| 0.85 | 58.21° | 0.1255 | 0.3339 | 75.70° | 70.50° | 0.028467 | 0.049238 | 0.040054 |
| 0.88 | 61.64° | 0.0827 | 0.2384 | 80.54° | 76.21° | 0.029789 | 0.065481 | 0.038896 |
| 0.9 | 64.16° | 0.0307 | 0.0942 | 86.48° | 84.60° | 0.030950 | 0.080373 | 0.038062 |
| 0.91 | 65.51° | 0 | 0 | 90° | 90° | 0.031680 | 0.089598 | 0.037634 |
| 0.95 | 71.81° | 0 | 0 | 90° | 90° | 0.038412 | 0.148140 | 0.035908 |

- **Against Mercator.** $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s = \mathcal{V}_s(A_{\mathrm{M}})$ at $s = 0.778818$, 51.15°. The variance of the family minimum varies little, between 0.0258 and 0.0310 from $s = 0.62$ to $0.9$, while Mercator's grows from 0.0073 to 0.0804. $A_{\mathrm{P}}$ alone is above Mercator at $s = 0.795$, by 0.0005, and below it at $0.8$, by 0.0009.
- **Against the two-ring family.** $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s = \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ at $s = 0.941742$, 70.35°, where the minimizer is $A_{\mathrm{P}}$; the difference $\mathcal{V}_s(A_{\mathrm{P}}) - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ is −0.00046 at $s = 0.940$ and +0.00063 at $0.944$.
- **At $s_{\mathrm{P}}$.** $ϱ / \sqrt{s_{\mathrm{P}} - s} = 0.5425$, $0.5424$, $0.5424$ and $c / \sqrt{s_{\mathrm{P}} - s} = 1.658$, $1.674$, $1.678$ at $s_{\mathrm{P}} - s = 4 \times 10^{-3}$, $10^{-3}$, $2.5 \times 10^{-4}$, against $\sqrt{\mathsf{K}} = 0.542$ and $η_{\mathrm{P}} \sqrt{\mathsf{K}} = 1.678$ from $\mathsf{J}_{\mathrm{P}} = 8.39$, $Δ_{\mathrm{P}}' = 2.093$ and $η_{\mathrm{P}} = 3.096$.
- **Cap points inside the band.** With the two cap points allowed at any ordinate $t_c ≥ 0$, the smallest variance found from starts inside and outside the band is the minimum of the family, at $s$ = 0.3, 0.62, 0.778, 0.9.
- **The zeros of §8.** Numerically $s_1 = 0.119427$, $s_2 = 0.123072$, $s_3 = 0.360776$, that is 6.86°, 7.07° and 21.15°.

## 11. Evaluation

`formalization/crossing/` holds the programs for the enclosures of §4 to §8 and §9. The programs of the first three items below work in binary64 interval arithmetic with outward steps, on the functions of `transverse_certificate.py`, `mixed_projection_certificate.py` and `check_four_point_competitor.py`.

- **§4, §5.** `check_two_band_points.py` for $Δ_{\mathrm{P}}$ and the cap edge, with $\mathbb{E} R$ and $\mathbb{E} R^2$ from 2048 panels of the phase on intervals of $s$ and the closed form at the two bracket points; `check_two_band_comparison.py` for the value and the supporting hyperplane at the two anchors, with 32768 panels; `check_two_band_ordering_fixed.py` for the two derivative bounds of §5, the comparison on $[\frac{31}{50}, \frac{389}{500}]$, and $A_{\mathrm{P}}$ against Mercator on 170 intervals of $[\frac{4}{5}, \frac{97}{100}]$ with the bound at $\frac{97}{100}$. `check_two_band_ordering.py` is the same program without the intersection of the enclosure of $R^2$ with $[0, 1]$ and stops in its fourth part.
- **§6.** `certify_equatorial_ring_ordering.py`, on the functions of `check_equatorial_ring_ordering.py`, in five parts: `below` for $[\frac{163}{200}, \frac{187}{200}]$, with phase brackets of the two-ring minimum from `transverse-certificate.json`, refined by signs of the normalized slope; `derivative` and `bracket` for $[\frac{187}{200}, \frac{19}{20}]$; `above` for $[\frac{19}{20}, \frac{997}{1000}]$; `tail` for the rest.
- **§8.** `check_equatorial_transverse_roots.py`, by regions of $s$: enclosures of the branch by the inclusion of Krawczyk, with first derivatives by automatic differentiation in interval arithmetic and the functions $\frac{\ln(1 + z)}{z}$ and $\frac{\arctan \sqrt{z}}{\sqrt{z}}$ enclosed through series, so that the expressions of §7 are evaluated without division by $p$. `check_two_band_stability.py` covers $[\frac{389}{500}, \frac{779}{1000}]$ with the enclosure of the minimizer from §3. `check_equatorial_pole_and_refined.py` gives the signs at the ends of three brackets of §8 and the bounds of §9.
- Floating-point proposals of anchors, boxes and the matrix $\mathsf{M}$ come from `explore_two_band_points.py` and SciPy and enter no bound. `two_band_hessian.py` evaluates the entries of the Hessian in floating point. The programs write their coverage and margins to the `equatorial-*.json` files.

Two programs written separately on mpmath interval arithmetic check §4 to §6. `check_equatorial_pair.py` covers $Δ_{\mathrm{P}}$ and $Δ_{\mathrm{P}}'$ from the closed form in $\arccos s$, bisecting intervals of $s$ until the sign is decided; the cap edge on 256 panels; at the two anchors the series of `first-attainment.md` §2 with as many terms as the argument requires, up to 4096, and the closed forms of §3 for the derivatives; the two derivative bounds of §5; and the comparison on $[\frac{31}{50}, \frac{389}{500}]$, with anchors interpolated from a table in the program. `check_equatorial_pair_ordering.py` covers $A_{\mathrm{P}}$ against Mercator, with the bound at $\frac{97}{100}$, and against the two-ring family on $[\frac{163}{200}, \frac{187}{200}]$, at $s = 0.940$ and $0.944$, and on $[\frac{19}{20}, \frac{997}{1000}]$; for the two-ring family it uses the enclosure of `check_transition.py` and the normalized slope of `check_transverse.py`. Every integrand these two programs average is monotone in the phase apart from $f_\ast$, and is bounded on a panel by its values at the two ends. The second also covers the derivative on $[\frac{187}{200}, \frac{19}{20}]$, with plain intervals on each panel. They do not cover the range above $\frac{997}{1000}$, §8, `frozen/equatorial-pair-family-9.md` or `equatorial-pair-family.md` §9.

`numerics/conformal/checks/occupancy_equatorial_pair_check.py` evaluates the family in floating point: $W_s$ with a 48-point Gauss–Legendre rule in $u$ on the phase nodes of `numerics/conformal/checks/occupancy_collision_check.py`, the minimizer by bounded quasi-Newton descent from three starts, the Hessian in the eight coordinates by central differences of the general evaluation with step $2 \times 10^{-4}$, the Hessian at $A_{\mathrm{P}}$ in the coordinates of §9 with step $2 \times 10^{-3}$, and, for the branches below $s_3$ of `frozen/equatorial-pair-family-9.md`, a quasi-Newton descent of the general evaluation in the eight coordinates followed by a simplex descent, whose results are tabulated in `frozen/equatorial-pair-symmetry-breaking.md`.

## 12. Validation

Runs of 2026-12-05. `formalization/crossing/result_equatorial_pair.txt` is the output of `check_equatorial_pair.py`, which takes about 5 min on two processes, and `result_equatorial_pair_ordering.txt` that of `check_equatorial_pair_ordering.py`, which takes about 4 min. The binary64 programs take between 1 s and 51 s each and reproduce their recorded outputs; bounds that depend on floating-point anchors differ from the recorded ones in the seventh digit at most.

| statement | binary64 programs, intervals with outward steps | `check_equatorial_pair.py`, mpmath intervals |
|---|---|---|
| $Δ_{\mathrm{P}} < 0$ on $(0, \frac{9}{10}]$ | 360 intervals, below −0.00481 | 365 intervals, below −0.00143 |
| $Δ_{\mathrm{P}}' > 0$ on $[\frac{9}{10}, \frac{91}{100}]$ | 20 intervals, above 1.9946 | 20 intervals, above 1.9509 |
| $Δ_{\mathrm{P}} > 0$ on $[\frac{91}{100}, \frac{19}{20}]$ | 16 intervals, above 0.01311 | 18 intervals, above 0.00087 |
| $Δ_{\mathrm{P}}$ for $s ≥ \frac{19}{20}$ | above 0.071841 | above 0.071841 |
| $Δ_{\mathrm{P}}(0.90320)$, $Δ_{\mathrm{P}}(0.90322)$ | −2.21282e-5, +1.97348e-5 | −2.21282e-5, +1.97348e-5 |
| cap-edge bound, $\frac{1}{10} ≤ s ≤ \frac{91}{100}$, 324 intervals | above 0.3504, 1024 panels | above 0.2149, 256 panels |
| $s = \frac{389}{500}$, anchor $(\frac{19321}{100000}, \frac{441}{1000})$: $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ | above 1.4922e-4 | above 1.5041e-4 |
| $s = \frac{779}{1000}$: $\mathcal{V}_s(A_1) - \mathcal{V}_s(A_{\mathrm{M}})$ | in [−6.618e-5, −3.076e-5], lower end from the hyperplane | $\mathcal{V}_s(A_1) - \mathcal{V}_s(A_{\mathrm{M}})$ in [−4.553e-5, −2.846e-5]; $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ above −6.580e-5 |
| integrand of §5 for $A_1$ on $[\frac{779}{1000}, \frac{4}{5}]$, 21 intervals | below −0.12091 | below −0.12059 |
| the same over the box of the minimizer, 20 intervals of $[\frac{389}{500}, \frac{779}{1000}]$ | below −0.11999 | below −0.11887; box within 5.2e-4 in $p$ and 5.6e-3 in $q$ of the anchor |
| $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ on $[\frac{31}{50}, \frac{389}{500}]$ | above 1.834e-5, 27 intervals | above 4.305e-5, 27 intervals |
| $\mathcal{V}_s(A_{\mathrm{M}}) - \mathcal{V}_s(A_{\mathrm{P}})$ on $[\frac{4}{5}, \frac{97}{100}]$, 170 intervals | above 8.428e-4 | above 7.996e-4 |
| bound of §5 at $s = \frac{97}{100}$ | above 0.013718 | above 0.013706; $3 \sqrt{\mathcal{V}_s(A_{\mathrm{M}})} - \frac{\ln 2}{2}$ above 1.015 |
| $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{P}})$ on $[\frac{163}{200}, \frac{187}{200}]$ | above 3.179e-5, 176 intervals | above 4.259e-4, 140 intervals |
| $\mathcal{V}_s(A_{\mathrm{P}}) - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ at $s = 0.940$ | in [−5.973e-4, −3.228e-4] | below −1.567e-4 |
| the same at $s = 0.944$ | in [4.910e-4, 7.661e-4] | above 5.146e-4 |
| derivative of $\mathcal{V}_s(A_{\mathrm{P}}) - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ on $[\frac{187}{200}, \frac{19}{20}]$ | above 0.12668, 16 intervals | above 0.11333, 18 intervals |
| $\mathcal{V}_s(A_{\mathrm{P}}) - \hat{F}(s, \frac{5}{8})$ on $[\frac{19}{20}, \frac{997}{1000}]$ | above 1.951e-3, 128 intervals | above 1.730e-3, 47 intervals |
| $[\frac{997}{1000}, 1]$: $\operatorname{Var} f_\ast$ restricted; $\hat{F}(s, \frac{5}{8})$ | above 0.036851; below 0.034825 | not covered |
| blocks of §7 on $[\frac{389}{500}, \frac{779}{1000}]$, 20 intervals | latitude shifts: entries above 0.20834, 0.01575, determinant above 0.00301; mixed tilt: 0.06802, 0.01465, 0.00054; twist above 0.06792 | not covered |
| §8, 376 intervals of $(0, s_{\mathrm{P}})$: the signs of the table of §8 | all verified; smallest bounds of $δ_{\mathrm{L}}$, $δ_{\mathrm{T}}$ away from their zeros 0.00474 and 0.00073 | not covered |
| §8, $δ_{\mathrm{L}}$ at $s$ = 0.1192, 0.1197 | in [−2.065e-4, −1.595e-4], [1.944e-4, 2.423e-4] | not covered |
| §8, $δ_{\mathrm{T}}$ at $s$ = 0.1228, 0.1234 | in [1.362e-4, 1.733e-4], [−2.027e-4, −1.658e-4] | not covered |
| §8, $δ_{\mathrm{T}}$ at $s$ = 0.3598, 0.3618 | in [−1.158e-4, −2.99e-5], [3.31e-5, 1.196e-4] | not covered |
| §8, last interval: $p'$ along the solution through $(0, η_{\mathrm{P}})$ | below −0.1868 | not covered |
| §9, $[\frac{9}{10}, \frac{19}{20}]$ and $[\frac{19}{20}, 1)$: lower bounds of $\mathsf{d}_s$, of the entry of $Y_-$, of the determinant of $H_{ϑ, Y_-}$, of the entry of $X_-$ | 0.0569, 0.772, 0.00849, 0.397; and 0.0614, 1.226, 0.0375, 0.851 | not covered |

The two columns divide the intervals of $s$ differently, and the smallest bounds occur where an interval reaches closest to a zero. The phase bracket of the two-ring minimum at $s = 0.940$ is $[0.615928, 0.616329]$ in the binary64 program and $[0.6155, 0.6167]$ in the second, each with normalized slopes of opposite signs at its ends. `check_two_band_ordering.py` passes its first three parts and stops in the fourth with an `AssertionError` in the series routine, whose argument $R^2$ is enclosed by an interval reaching above 1; `check_two_band_ordering_fixed.py` passes all five.

`numerics/conformal/checks/occupancy_equatorial_pair_check.py` writes `occupancy_equatorial_pair_check.log` and runs in about 2.5 min.

| check | result |
|---|---|
| formula of §2 against the general evaluation, five members at $s$ = 0.5 to 0.9, and $A_{\mathrm{P}}$ at 0.8 | within 8e-9 |
| midpoint convexity of $W_s$ on 400 random pairs of points of $\mathcal{C}_s$ at $s$ = 0.3, 0.6, 0.78, 0.9 | $\frac{1}{2} [W(a) + W(b)] - W(\frac{a + b}{2})$ at least +1.9e-5 |
| $\partial_v W_s$ at the same points | at most −0.534 |
| $\mathsf{a}_s$, $\mathsf{b}_s$, $\mathsf{c}_s$: closed forms against quadrature and against one-sided differences of $W_s$ at the origin, $s$ = 0.3, 0.6, 0.9, 0.95 | six digits; four digits |
| zero of $Δ_{\mathrm{P}}$ | 0.9032105725, 64.5833°; slope 2.093 |
| cap-edge bound at $s$ = 0.1, 0.5, 0.78, 0.9 | 5.74, 1.42, 0.65, 0.39 |
| supporting hyperplane at $s = 0.778$: anchor value, lower bound, minimum, each minus $\mathcal{V}_s(A_{\mathrm{M}})$ | +1.6560e-4, +1.6416e-4, +1.6560e-4 |
| the same at $s = 0.779$ | −3.703e-5, −5.242e-5, −3.704e-5 |
| largest Hessian entry between two pairs of §7, eleven values of $s$ | 1.4e-9 |
| eigenvalue of the common rotation | 0 to five decimals |
| blocks at $s = 0.778$: latitude shifts, mixed tilt, twist | eigenvalues 0.01487, 0.21050; 0.00766, 0.07608; 0.06864, so determinants 0.00313 and 0.00058 |
| family block at $s$ = 0.2, 0.62, 0.778, 0.9 | smaller eigenvalue 0.1141, 0.0404, 0.0156, 0.00003 |
| $\mathsf{J}_{\mathrm{P}}$ from second differences of $W_s$ at $p$ = 4e-3, 2e-3, 1e-3; $\sqrt{\mathsf{K}}$, $η_{\mathrm{P}} \sqrt{\mathsf{K}}$ | 8.440, 8.404, 8.387; 0.5419, 1.6779, against the observed 0.5424, 1.678 |
| negative eigenvalues modulo rotation at $s$ = 0.05, 0.10, 0.1192 / 0.1197, 0.121, 0.1228 / 0.1234, 0.13, 0.25, 0.3598 / 0.3618, 0.45 | 3, 3, 3 / 2, 2, 2 / 1, 1, 1, 1 / 0, 0 |
| determinants of the two blocks over $p$ at $s$ = 0.1192, 0.1197; 0.1228, 0.1234; 0.3598, 0.3618, by central differences | −1.83e-4, +2.18e-4; +1.55e-4, −1.84e-4; −7.3e-5, +7.6e-5, inside the enclosures above |
| Hessian at $A_{\mathrm{P}}$ by central differences against the entries of §9, $s$ = 0.85, 0.9, 0.9032, 0.92, 0.95, 0.99 | all entries agree to 1e-5; smallest eigenvalue modulo rotation −0.0218, −0.0015, 0.0000, +0.0082, +0.0256, +0.0619 |
| $\mathcal{V}_s(A_{\mathrm{M}}) - \mathcal{V}_s(A_{\mathrm{P}})$ at $s$ = 0.79, 0.795, 0.8, 0.9, 0.97 | −0.00197, −0.00054, +0.00094, +0.04942, +0.15894 |
| $\mathcal{V}_s(A_{\mathrm{P}}) - \inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$ at $s$ = 0.9, 0.935, 0.94, 0.944, 0.95, 0.997 | −0.00711, −0.00167, −0.00046, +0.00063, +0.00251, +0.06487 |

The determinants and the twist at $s = 0.778$ lie above the lower bounds of `check_two_band_stability.py`, 0.00301, 0.00054 and 0.06792.

## 13. Scope and open items

All statements concern four cone points of weight $\frac{1}{2}$ under $μ_i$ for a non-equatorial, non-polar orbit, and the family with the two cap points on or outside the edge of the band; the polar orbit enters only in the last statement of the theorem of §6.

- **Proved:** the variance of the family; the convex extension, its strict convexity and monotonicity, the uniqueness of the minimizer and the strong convexity of $G_s$; the supporting-hyperplane bound; the criterion $Δ_{\mathrm{P}} ≥ 0$ with the closed forms; the exclusion of three sides of the rectangle and the bound at the cap edge; the rate at $s_{\mathrm{P}}$, given $Δ_{\mathrm{P}}'(s_{\mathrm{P}}) > 0$; the monotonicity argument and the bound for $A_{\mathrm{P}}$ at high inclination of §5; the argument for the range above $\frac{997}{1000}$ of §6; the two derivatives of §6; the stationarity among all p2 configurations, the block structure of the Hessian, the block entries along the branch; the Hessian at $A_{\mathrm{P}}$, the saddle below $s_{\mathrm{P}}$, given the sign of $Δ_{\mathrm{P}}$, and the strict minimum at $s_{\mathrm{P}}$, given the positivity of the other entries.
- **Resting on interval arithmetic, in two independent programs:** the zero $s_{\mathrm{P}}$ and its bracket; the sign of the cap-edge bound; the comparison of $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ with $\mathcal{V}_s(A_{\mathrm{M}})$ at all inclinations and the zero $s_{\mathrm{e}}$; the attainment from $\frac{779}{1000}$, which uses in addition the classification of the minimizers of `classification.md` and the result for $A_\ast$ of `first-attainment.md`; and the comparison with the two-ring family below $\frac{997}{1000}$.
- **Resting on one program:** the two numbers of the range above $\frac{997}{1000}$ in §6; the signs of the theorem of §8; the positivity of the entries of §9 outside the plane of $α$ and $X_+$; all these in binary64 interval arithmetic.
- **Numerical:** §10 and the tabulated checks.

**Coverage.** The questions asked of each family in the notes, and where this note answers them.

| question | what this note establishes | status |
|---|---|---|
| the variance | the restriction of a strictly convex function $W_s$ on a convex set (§2, §3) | proved |
| attainment within the family | exactly one minimizer at each inclination; it is $A_{\mathrm{P}}$ from $s_{\mathrm{P}}$ on (§3, §4) | proved; the bracket of $s_{\mathrm{P}}$ computer-assisted, two programs |
| stationary points of the family | none besides the minimizer with the cap points strictly outside the band (§3); members with the cap points inside the band are outside the note | proved |
| stationarity among all p2 configurations | the minimizer is stationary (§7) | proved |
| stability in all directions | the Hessian in four blocks (§7); along the branch it degenerates at exactly $s_1 < s_2 < s_3$, the minimizer being a nondegenerate strict local minimum modulo rotation for $s_3 < s < s_{\mathrm{P}}$ and a saddle below $s_3$ (§8); $A_{\mathrm{P}}$ a saddle below $s_{\mathrm{P}}$ and a strict local minimum above (§9); the branches that leave the family (`frozen/equatorial-pair-family-9.md`, `frozen/equatorial-pair-family-10.md`) | the entries proved; the signs by one program each; `frozen/equatorial-pair-family-9.md` and `frozen/equatorial-pair-family-10.md` as stated in `frozen/equatorial-pair-symmetry-breaking.md` |
| comparison with Mercator and the other families | one crossing $s_{\mathrm{e}}$ with Mercator, between $\frac{389}{500}$ and $\frac{779}{1000}$ (§5); one further crossing $s_{\mathrm{er}}$ with the two-ring family, between 0.940 and 0.944 (§6); with the pole–triangle family in `pole-triangle-family.md` | with Mercator, computer-assisted, two programs; with the two-ring family, the same below $\frac{997}{1000}$ and one program above; with the pole–triangle family, numerical |
| optimality among all p2 configurations | the infimum over p2 configurations is attained for $s ≥ \frac{779}{1000}$ (§5). Global optimality from $s_{\mathrm{e}}$ to $\frac{779}{1000}$ is proved in `identification.md` | computer-assisted |

Not addressed:

- The attainment of the infimum over p2 configurations for $\frac{13}{20} < s < \frac{779}{1000}$, between 40.54° and 51.17°, which this note does not decide: this family has no member as good as Mercator below $s_{\mathrm{e}}$. The classification is continued in `mercator-limit.md` and `identification.md`.
- The comparison with the family of `pole-triangle-family.md`, one cone point at a pole and three on a parallel, whose best member has numerically a smaller variance than $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ from $s = 0.8060$ on.
- How far above $\frac{779}{1000}$ the minimizer of the family remains optimal and whether the two-ring minimum is ever optimal. Below $s_3$ the first is not a local minimum, and just below $s_3$ the two branches of `frozen/equatorial-pair-family-9.md` have a smaller variance (`numerics/conformal/checks/occupancy_equatorial_pair_check.log`, part 12), below $s_{\mathrm{er}}$ the second is not a minimizer, and above $s_{\mathrm{er}}$ the first is not a minimizer. The question is stated in `open-questions.md` §2.
- The continuation of the branches of `frozen/equatorial-pair-family-9.md` and `frozen/equatorial-pair-family-10.md`, which is not pursued; `frozen/equatorial-pair-symmetry-breaking.md` lists what is open there.
- Members with the cap points inside the band, where the formula of §2 does not hold, and configurations with two cone points in the band without the two reflections.
- The polar orbit, for which the band is the whole sphere, the family reduces to $A_{\mathrm{P}}$, and $A_{\mathrm{P}}$ is not a local minimum.
- A check of the interval enclosures by a proof assistant.
