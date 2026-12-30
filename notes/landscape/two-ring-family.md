# The two-ring family of p2 configurations: its variance for all ring latitudes

Companion note to `report.md`, 2026-12-04. It continues `configuration-theory.md`, which establishes the local theory of Peirce's square under the occupancy measure and introduces the family of two rings of two opposite cone points on meridians at right angles. This note follows the variance of the apparent-speed dispersion along that family from the square to the collision of the rings at the poles: its closed form, its Mercator limit, and the number and kind of its stationary points for every inclination. All statements are about this one-parameter family; no optimum over all configurations is established.

## Result

For p2 under the occupancy measure of effective inclination $ι$, $s = \sin ι$, let $\mathcal{V}_s(A)$ be the variance of $\ln k$ of a configuration $A$ of four cone points (`configuration-theory.md` §3), $A_{\mathrm{r}}(t)$ the configuration $(t, 0°), (-t, 90°), (t, 180°), (-t, 270°)$, given as (Mercator ordinate, longitude), $\mathcal{C}_{\mathrm{r}}$ the family of these for $t ≥ 0$, and $F_s(t) = \mathcal{V}_s(A_{\mathrm{r}}(t))$ the variance of a member.

- For every $t ≥ 0$ the variance of the two-ring family has a closed real form. It decreases strictly once the rings are beyond the turning latitude, the highest latitude the track reaches ($\lvert φ \rvert = ι$), so every stationary point has its rings inside the band, and its limit as the rings reach the poles is the variance of Mercator, $\frac{1}{2} \mathrm{Li_2}(\tan^4\frac{ι}{2})$; the infimum over the family is the smaller of that limit and the minimum inside the band (§2, §3). The stationary points with separated rings are counted exactly: none up to $ι_-$; one, a maximum, from $ι_-$ to $ι_+$; two, a minimum followed by a maximum, above $ι_+$; and only the minimum for the polar orbit. All are nondegenerate in the family, and each kind forms one smooth branch without folds. The count is by hand up to 19.47° ($s ≤ \frac{1}{3}$) and with interval arithmetic beyond. There is exactly one inclination $ι_{\mathrm{a}}$, between 54.58° and 56.10°, below which the infimum over the family is the Mercator limit and is not attained, and from which on it is attained at the minimum (§5, §6, §7). The minimum is a nondegenerate strict local minimum among all p2 configurations, modulo rotation, at every inclination above $ι_+$ (§8). For near-polar orbits the family has a maximum at Mercator distance $π^2 (\sqrt{2} - 1)^2 / (16 β^2)$ below the turning latitude, to leading order (§4).
- For the polar orbit the ring latitude of the minimum lies between 35.9032529° and 35.9032530° and the variance between 0.0339079474869961064 and 0.0339079474869961196 (§7, computer-assisted).

## 1. Prerequisites

The note uses the following, by section of the note cited.

- `configuration-theory.md` §3: the two-ring family and its variance $F_s(t) = \frac{1}{4} [\mathcal{D}_i(t) + K(t, t, π) + 2 K(t, -t, \frac{π}{2})]$, an even function of $t$; $M(s) = \mathbb{E} \ln(1 + s \lvert \sin U \rvert)$; the second variation $Λ(s) = F_s''(0)$ with exactly two zeros $s_- < s_+$, at $ι_- ≈ 5.34°$ and $ι_+ ≈ 43.98°$, positive between them; and $\mathcal{J}(s) = π s\,Λ(s)$, which increases strictly and then decreases strictly.
- `configuration-theory.md` §5, §6: the smoothness and evenness of $F_s$ near $t = 0$, the fourth variation $Γ$ with $Γ(s_-) < 0 < Γ(s_+)$, and the two pitchforks: maxima of the family born at $ι_-$ and minima $t_c(s)$ born at $ι_+$.
- `configuration-theory.md` §7: the Hessian in all eight coordinates at a member of the family, its bounded forms and the criterion $\mathfrak{D} > 0$ for local minimality, used in §8 and for the eigenvalues of §9.
- `occupancy-covariance-kernel.md` §2, §5, §10: the occupancy measure $μ_i$ with $X = s \sin U$, $U$ uniform on $[-\frac{π}{2}, \frac{π}{2}]$; the Mercator ordinate $T = \operatorname{artanh} X$ with density $h_i$ on $\lvert T \rvert < β = \operatorname{artanh} s$; and the variance $\frac{1}{2} \mathrm{Li_2}(\tan^4\frac{ι}{2})$ of Mercator.
- `kernel-diagonal.md` §4, §6: the coefficient $c_i$ of the density at the turning latitude, the continuity of convolutions with $h_i$ there, and the estimates for $H_β(v) = h_i(β - v)/c_i$ in the near-polar limit.

The orbit is non-equatorial; it is non-polar except where the polar orbit, $s = 1$, is named.

## 2. The reduced variance

Write $m = \max(\lvert T \rvert, t)$ and $L_t(T) = m - \ln\cosh T$.

*Claim.* For a non-equatorial and non-polar orbit and $t ≥ 0$,

$$F_s(t) = \operatorname{Var}[L_t] + \tfrac{1}{4}\,\mathbb{E}\,\mathrm{Li_2}\big(e^{-4\lvert T - t \rvert}\big) + \tfrac{1}{4}\,\mathbb{E}\,\mathrm{Li_2}\big(-e^{-4m}\big),$$

and $F_s$ is continuously differentiable on $t > 0$ with, for $p = \mathbb{P}(\lvert T \rvert < t)$,

$$F_s'(t) = 2 \operatorname{Cov}\big[L_t, \mathbf{1}_{\lvert T \rvert < t}\big] + \mathbb{E}\big[\operatorname{sgn}(t - T) \ln\big(1 - e^{-4\lvert T - t \rvert}\big)\big] + p \ln\big(1 + e^{-4t}\big).$$

Here $p = \frac{2}{π} \arcsin\frac{\tanh t}{s}$ for $t < β$ and $p = 1$ for $t ≥ β$.

*Proof.* The zonal contribution is $\operatorname{Var}[L_t]$ (`occupancy-covariance-kernel.md` §5). The azimuthal terms of the diagonal and of the opposite pair of a ring are $2\,\mathbb{E}\,\mathrm{Li_2}\big(e^{-2\lvert T - t \rvert}\big)$ and $2\,\mathbb{E}\,\mathrm{Li_2}\big(-e^{-2\lvert T - t \rvert}\big)$, and $\mathrm{Li_2}(w) + \mathrm{Li_2}(-w) = \frac{1}{2} \mathrm{Li_2}(w^2)$. For a pair across the rings the term is $2\,\mathbb{E} \operatorname{Re} \mathrm{Li_2}(\mathrm{i} e^{-2m})$, and $2 \operatorname{Re} \mathrm{Li_2}(\mathrm{i}w) = \mathrm{Li_2}(\mathrm{i}w) + \mathrm{Li_2}(-\mathrm{i}w) = \frac{1}{2} \mathrm{Li_2}(-w^2)$. The weights $\frac{1}{4}$, $\frac{1}{4}$, $\frac{1}{2}$ give the formula. For the derivative, $\partial_t m = \mathbf{1}_{\lvert T \rvert < t}$ and $\frac{d}{dw} \mathrm{Li_2}(w) = -\ln(1 - w)/w$. The logarithm is integrable against $h_i$, also at the turning latitude, and the derivative is continuous by the convolution argument of `kernel-diagonal.md` §4. ∎

**Outside the band.** *Claim.* $F_s'(t) < 0$ for every $t ≥ β$. Every stationary point of the family with $t > 0$ therefore has its rings strictly inside the band.

*Proof.* For $t ≥ β$ the variance term is constant and $p = 1$, so $F_s'(t) = \mathbb{E} \ln\big(1 - e^{-4(t - T)}\big) + \ln\big(1 + e^{-4t}\big) < -e^{-4t}\,\mathbb{E}\,e^{4T} + e^{-4t} = e^{-4t}\,\big(1 - \mathbb{E} \cosh 4T\big) < 0$, using $\ln(1 - x) < -x$, $\ln(1 + x) < x$ and the symmetry of $T$. ∎

## 3. The Mercator limit and the infimum

As $t \to \infty$ the two points of each ring merge at a pole. For $t > β$ the two dilogarithm terms are at most $\frac{1}{4} \mathrm{Li_2}(e^{-4(t - β)})$ and $\frac{1}{4} e^{-4t}$ in absolute value, so

$$\lim_{t \to \infty} F_s(t) = \mathcal{V}_s(A_{\mathrm{M}}) = \operatorname{Var}[\ln\cosh T] = \tfrac{1}{2}\,\mathrm{Li_2}\big(\tan^4\tfrac{ι}{2}\big).$$

This is the variance of Mercator, the configuration $A_{\mathrm{M}}$ (`occupancy-covariance-kernel.md` §8): two cone points of weight $\frac{1}{2}$ at a pole add up to the weight 1 of a cylindrical end, and $\ln\cosh T = -\frac{1}{2} \ln(1 - X^2)$ is Mercator's $\ln k$. The two-ring family thus runs from Peirce's square at $t = 0$ to Mercator at $t = \infty$. Mercator is not a p2 configuration, and the limit is not attained in the family. $\mathcal{V}_s(A_{\mathrm{M}})$ is strictly increasing in $s$, from $\mathcal{V}_s(A_{\mathrm{M}}) \sim \frac{1}{32} s^4$ at small $s$ to $\frac{π^2}{12}$ for the polar orbit.

*Claim.* For $t ≥ β$,

$$F_s(t) - \mathcal{V}_s(A_{\mathrm{M}}) = \frac{1}{4} \sum_{n=1}^{\infty} \frac{e^{-4nt}}{n^2}\,\big[\mathbb{E} \cosh(4nT) + (-1)^n\big],$$

with every coefficient positive. On $t > β$ the gap is positive and completely monotone: its derivatives alternate in sign at every order. As $t \to \infty$ at fixed $s$ it is $\frac{1}{4} [\mathbb{E} \cosh 4T - 1]\,e^{-4t}\,(1 + o(1))$.

*Proof.* For $t ≥ β$, $\operatorname{Var}[L_t] = \mathcal{V}_s(A_{\mathrm{M}})$, $\lvert T - t \rvert = t - T$ and $m = t$, so the gap is $\frac{1}{4}\,\mathbb{E}\,\mathrm{Li_2}(e^{-4(t - T)}) + \frac{1}{4}\,\mathrm{Li_2}(-e^{-4t})$; expand both dilogarithms and use the symmetry of $T$. $\mathbb{E} \cosh(4nT) > 1$. The support of $T$ is bounded, so for $t > β$ the series may be differentiated term by term. ∎

*Consequence.* Let $I(s) = \min_{0 ≤ t ≤ β} F_s(t)$. Since $F_s$ decreases strictly on $t ≥ β$ to $\mathcal{V}_s(A_{\mathrm{M}})$,

$$\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s = \inf_{t ≥ 0} F_s(t) = \min\{I(s),\ \mathcal{V}_s(A_{\mathrm{M}})\},$$

and the infimum is attained at a finite $t$ exactly when $I(s) ≤ \mathcal{V}_s(A_{\mathrm{M}})$. Because $F_s(β) > \mathcal{V}_s(A_{\mathrm{M}})$, a finite minimizer is the square or a stationary point inside the band. A stationary point whose variance exceeds $\mathcal{V}_s(A_{\mathrm{M}})$ is not a global minimum of the family. The stationary points inside the band are counted in §6, which reduces $I(s)$ to the variance of one member of the family.

**Lower bounds on the number of stationary points.** *Claim.* For $s_- < s ≤ s_+$ the family has at least one stationary point with $0 < t < β$. For $s$ slightly above $s_+$ it has at least two.

*Proof.* $F_s'(t) = Λ(s)\,t + O(t^3)$ is positive for small $t > 0$ when $Λ > 0$, and also at $s_+$, where $Λ = 0$ and $Γ > 0$ (`configuration-theory.md` §6); $F_s'(β) < 0$. Slightly above $s_+$ the minimum $t_c(s)$ of `configuration-theory.md` §6 is a stationary point, $F_s'$ is positive just beyond it, and negative at $β$. ∎

The exact number, for every $s$, is determined in §6.

## 4. Near-polar orbits

Let $β \to \infty$ and $t = β - δ$, with $c_i$ the coefficient of the density of $T$ at the turning latitude (`kernel-diagonal.md` §4).

*Theorem.* Uniformly for $a$ in compact subsets of $[0, \infty)$,

$$\frac{F_s'(β - a/β^2)}{c_i} \longrightarrow 8 \sqrt{a} - 2π\,(\sqrt{2} - 1), \qquad \text{with the single zero } a_\ast = \frac{π^2 (\sqrt{2} - 1)^2}{16} ≈ 0.10583.$$

For all large $β$ the family has a local maximum with $β^2 (β - t)$ between any fixed $a_1 < a_\ast < a_2$, and every sequence of stationary points with $β \to \infty$ and $β^2 (β - t)$ bounded satisfies $β^2 (β - t) \to a_\ast$.

*Proof.* The three terms of $F_s'$ are treated with the estimates of `kernel-diagonal.md` §6 for $H_β(v) = h_i(β - v)/c_i$: $H_β(v) = v^{-1/2}(1 + O(v))$ uniformly near 0, $H_β(v)\,e^{-v}$ bounded on $1 ≤ v ≤ β$ uniformly in $β$, $H_β \to H_\infty = \sqrt{2}\,e^{2v}/\sqrt{e^{2v} - 1}$ pointwise, and $c_i$ of order $e^{-β}$.

Zonal term. $2 \operatorname{Cov}[L_t, \mathbf{1}_{\lvert T \rvert < t}] = 2\,\mathbb{P}(\lvert T \rvert > t)\,\big(\mathbb{E} L_t - \mathbb{E}[L_t \mid \lvert T \rvert > t]\big)$. Here $\mathbb{P}(\lvert T \rvert > t) = 4 c_i \sqrt{δ}\,(1 + O(δ))$; on $\lvert T \rvert > t$, $L_t = \ln(1 + \tanh\lvert T \rvert) ∈ [0, \ln 2]$; and $\mathbb{E} L_t = t + \mathbb{E}(\lvert T \rvert - t)^{+} - \ln\frac{2}{1 + \cos ι} = β + O(1)$. The term is $8 c_i\,β \sqrt{δ}\,\big(1 + O(β^{-1}) + O(δ)\big)$.

Term of the ring. With $\ell_4(r) = \ln(1 - e^{-4r})$, it is $c_i \int_0^{2β} \operatorname{sgn}(v - δ)\,\ell_4(\lvert v - δ \rvert)\,H_β(v)\,dv$. The splitting at a fixed $η$ and at $β$ used in `kernel-diagonal.md` §6 applies with $\ell_4$ in place of $\ell$, and gives, jointly as $β \to \infty$ and $δ \to 0$, the limit $\int_0^{\infty} \ell_4\,H_\infty\,dv$. With $w = \sqrt{e^{2v} - 1}$, $1 - e^{-4v} = \frac{w^2 (w^2 + 2)}{(w^2 + 1)^2}$ and $H_\infty\,dv = \sqrt{2}\,dw$, so the limit is $\sqrt{2} \int_0^{\infty} \ln\frac{w^2 (w^2 + 2)}{(w^2 + 1)^2}\,dw = \sqrt{2}\,π\,(0 + \sqrt{2} - 2) = -2π (\sqrt{2} - 1)$, by $\int_0^{\infty} \ln\frac{w^2 + b^2}{w^2 + d^2}\,dw = π (b - d)$.

Term across the rings. $0 ≤ p \ln(1 + e^{-4t}) ≤ e^{-4(β - δ)}$, which is $o(c_i)$.

At $δ = a/β^2$ the sum is the stated limit, which increases strictly in $a$ and changes sign at $a_\ast$; the intermediate value theorem gives a stationary point in $(a_1, a_2)$ at which $F_s'$ passes from positive to negative as $t$ increases. ∎

In latitude, the rings of such a maximum are below the turning latitude by $a_\ast \cos ι / \ln^2(2/\cos ι)$ to leading order, where $\cos ι \sim 90° - ι$ in radians. The constant is smaller than the $\frac{π^2}{8}$ of the diagonal (`kernel-diagonal.md` §6) by the factor $\frac{1}{2} (\sqrt{2} - 1)^2 = 0.0858$: the maximum of the family lies much closer to the turning latitude than the maximum of the self-term of one cone point. The theorem gives existence and position. That the maximum is nondegenerate and unique, and belongs to the branch born at $ι_-$, follows from the count of stationary points in §6.

## 5. The slope in the phase coordinate

For $0 < ω < \frac{π}{2}$ let $y = s \sin ω$ and $t(ω) = \operatorname{artanh} y$, the ring that the track crosses at the phase $ω$, where the phase is the argument of latitude of orbital mechanics, reduced to the first quadrant; then $p = \frac{2ω}{π}$. Let $N_s(t) = \mathbb{E} L_t$, $W_s(ω) = \mathbb{E}[\operatorname{sgn}(y - X) \ln(1 - X y)]$, and $\mathrm{Cl_2}(θ) = \sum_{n ≥ 1} \sin(nθ)/n^2$ the Clausen function.

*Claim.* The first variation divided by $p$, $\mathcal{G}_s(ω) = F_s'(t(ω))/p$, called the normalized slope below, is

$$\mathcal{G}_s(ω) = \ln(2s) + \frac{\mathrm{Cl_2}(π - 2ω)}{ω} + \frac{π\,W_s(ω)}{2ω} - \frac{π\,t(ω)}{ω} - 2 N_s(t(ω)) + 2 \ln\cosh t(ω) + \ln\big(2 \cosh 2t(ω)\big).$$

It is continuously differentiable on $0 < ω < \frac{π}{2}$ and extends continuously to the ends, with $\mathcal{G}_s(0) = \frac{π s}{2} Λ(s)$ and $\mathcal{G}_s(\frac{π}{2}) = F_s'(β) < 0$. Its zeros are the stationary points of the family with $0 < t < β$.

*Proof.* With $X = \tanh T$ and $y = \tanh t$, $1 - X y = \frac{\cosh(T - t)}{\cosh T \cosh t}$ and $\lvert X - y \rvert = \frac{\lvert \sinh(T - t) \rvert}{\cosh T \cosh t}$, so that $C_t = 1 - X y + \lvert X - y \rvert = \frac{e^{\lvert T - t \rvert}}{\cosh T \cosh t}$ and

$$1 - e^{-4\lvert T - t \rvert} = \frac{4\,\lvert X - y \rvert\,(1 - X y)}{C_t^2}.$$

The term of the ring in $F_s'$ is therefore $\mathbb{E}[\operatorname{sgn}(y - X) \ln(4 \lvert X - y \rvert)] + W_s - 2\,\mathbb{E}[\operatorname{sgn}(t - T) \ln C_t]$. For the first part, $\mathbb{E} \operatorname{sgn}(y - X) = p$ and $\lvert \sin u - \sin ω \rvert = 2\,\lvert \sin\frac{u - ω}{2} \rvert \cos\frac{u + ω}{2}$; the primitives of $\ln\lvert 2 \sin\frac{x}{2} \rvert$ and $\ln(2 \cos\frac{x}{2})$ are $-\mathrm{Cl_2}(x)$ and $-\mathrm{Cl_2}(x + π)$, and the six end values combine by the oddness and periodicity of $\mathrm{Cl_2}$ to

$$\mathbb{E}[\operatorname{sgn}(y - X) \ln(4 \lvert X - y \rvert)] = p \ln(2s) + \tfrac{2}{π}\,\mathrm{Cl_2}(π - 2ω).$$

For the last part, $\ln C_t = \lvert T - t \rvert - \ln\cosh T - \ln\cosh t$ and the symmetry of $T$ give $\mathbb{E}[\operatorname{sgn}(t - T) \ln C_t] = t - \mathbb{E}[\ln\cosh T;\ \lvert T \rvert < t] - p \ln\cosh t$. The zonal term is $2\,\mathbb{E}[L_t;\ \lvert T \rvert < t] - 2 p N_s = 2 p t - 2\,\mathbb{E}[\ln\cosh T;\ \lvert T \rvert < t] - 2 p N_s$. In the sum the truncated expectations cancel. Dividing by $p$ and using $2t + \ln(1 + e^{-4t}) = \ln(2 \cosh 2t)$ gives the formula. At $ω \to 0$, $F_s'(t) = Λ t + O(t^3)$ (`configuration-theory.md` §5) with $t = s ω + O(ω^3)$. ∎

## 6. The number of stationary points

Let

$$\mathcal{B}_1(s) = \frac{π s}{3 (1 - s^2)} + s\,\big(6s - \tfrac{4}{π}\big)^{+} + \frac{π}{6} \Big[\frac{s^4}{1 - s^4} + \frac{2 s^6}{(1 - s^4)^2}\Big],$$

which is nondecreasing in $s$.

*Theorem.* For $s^2 ≤ \frac{1}{2}$ and $0 < ω < \frac{π}{2}$, $\mathcal{G}_s'(ω) ≤ ω\,\big(\mathcal{B}_1(s) - \frac{2}{3}\big)$. For $s ≤ \frac{1}{3}$, that is $ι ≤ 19.471°$, $\mathcal{G}_s$ decreases strictly, and the number of stationary points of the family with $t > 0$ is 0 for $0 < s ≤ s_-$ and 1 for $s_- < s ≤ \frac{1}{3}$.

*Proof.* For twice differentiable $f$ with $f(0) = 0$, $\big(f(ω)/ω\big)' = ω^{-2} \int_0^{ω} u\,f''(u)\,du$, so $f''(u) ≤ c\,u$ implies $(f/ω)' ≤ \frac{1}{3} c\,ω$. The derivative of $\mathcal{G}_s$ has five parts.

Clausen part. $\mathrm{Cl_2}(π - 2ω)$ vanishes at $ω = 0$ and has the derivatives $2 \ln(2 \cos ω)$ and $-2 \tan ω ≤ -2ω$, so $\big(\mathrm{Cl_2}(π - 2ω)/ω\big)' ≤ -\frac{2}{3} ω$.

Ordinate. $t'' = -\frac{s \sin ω}{1 - y^2} + \frac{2 s^3 \sin ω \cos^2 ω}{(1 - y^2)^2} ≥ -\frac{s\,ω}{1 - s^2}$, so $-π (t/ω)' ≤ \frac{π s\,ω}{3 (1 - s^2)}$.

Zonal mean and hyperbolic part. $\frac{d}{dt} N_s = p$, $\tanh t = y$ and $\tanh 2t = \frac{2y}{1 + y^2}$, so the two parts together are

$$-2 p\,t' + 2 t' (\tanh t + \tanh 2t) = t'\,\Big[2y + \frac{4y}{1 + y^2} - \frac{4ω}{π}\Big] ≤ s\,ω\,\big(6s - \tfrac{4}{π}\big)^{+},$$

by $y ≤ s ω$ and $0 < t' ≤ s$. The last holds for $s^2 ≤ \frac{1}{2}$: with $c = \cos ω$, $t' = \frac{s c}{1 - s^2 (1 - c^2)}$ and $1 - s^2 (1 - c^2) - c = (1 - c)\,[1 - s^2 (1 + c)] ≥ 0$.

Regular part of the ring. With $R = \lvert X \rvert$, pairing $X = \pm R$ gives

$$W_s'(ω) = \tfrac{2}{π} \ln(1 - y^2) + y'\,V_s(y), \qquad V_s(y) = \mathbb{E}\Big[\frac{R\,\mathbf{1}_{R > y} - R^2 y\,\mathbf{1}_{R < y}}{1 - R^2 y^2}\Big].$$

$V_s(y) ≥ -\frac{s^2 y}{1 - s^4}$. In $\frac{d}{dy} V_s$ the moving boundary contributes negatively, since the integrand drops from $\frac{y}{1 - y^4}$ to $-\frac{y^3}{1 - y^4}$ as $y$ passes $R$; the part on $R < y$ has a negative derivative, and the part on $R > y$ has derivative $\frac{2 R^3 y}{(1 - R^2 y^2)^2}$. Hence $\frac{d}{dy} V_s ≤ \frac{2 s^3 y}{(1 - s^4)^2}$. The first term of $W_s'$ decreases in $ω$, and $y'' = -y$, so

$$W_s''(ω) ≤ \frac{s^2 y^2}{1 - s^4} + \frac{2 s^5 y}{(1 - s^4)^2} ≤ ω\,\Big[\frac{s^4}{1 - s^4} + \frac{2 s^6}{(1 - s^4)^2}\Big],$$

using $y ≤ s ω$ and $\sin^2 ω ≤ ω$. With $W_s(0) = 0$, $\frac{π}{2} (W_s/ω)' ≤ \frac{π}{6}\,ω\,[\,\cdots]$.

The sum is the bound. At $s = \frac{1}{3}$, with $π < \frac{22}{7}$ in every term, $\frac{2}{3} - \mathcal{B}_1(\frac{1}{3}) ≥ \frac{5757}{246400} > 0$. For $s ≤ \frac{1}{3}$, $\mathcal{G}_s$ is strictly decreasing with $\mathcal{G}_s(\frac{π}{2}) < 0$, and $\mathcal{G}_s(0) = \frac{π s}{2} Λ(s)$ is positive exactly for $s > s_-$ in this range (`configuration-theory.md` §3). No stationary point lies at $t ≥ β$. ∎

Beyond $s = \frac{1}{3}$ no bound of this kind can reach $s_+$: on a grid $\mathcal{G}_s'$ is positive at some phases from about $s = 0.46$ (§11). The count is obtained there from the sign of $\mathcal{G}_s$ on one part of the phase interval and the sign of $\mathcal{G}_s'$ on the rest.

*Theorem.* For $\frac{1}{3} ≤ s ≤ s_+$: $\mathcal{G}_s(ω) > 0$ for $0 < ω ≤ \frac{9}{8}$, and $\mathcal{G}_s'(ω) < 0$ for $\frac{9}{8} ≤ ω < \frac{π}{2}$. The family therefore has exactly one stationary point with $t > 0$, its phase is above $\frac{9}{8}$, and $\mathcal{G}_s' < 0$ there.

The proof combines two estimates by hand with two enclosures by interval arithmetic:

| phases | statement | by |
|---|---|---|
| $0 < ω ≤ \frac{1}{4}$ | $\mathcal{G}_s > 0$ | estimate at the origin, below |
| $\frac{1}{4} ≤ ω ≤ \frac{9}{8}$ | $\mathcal{G}_s > 0$ | interval enclosure of $\mathcal{G}_s(ω) - \mathcal{G}_s(0)$ on 1534 rectangles |
| $\frac{9}{8} ≤ ω ≤ \frac{3}{2}$ | $\mathcal{G}_s' < 0$ | interval enclosure of $\mathcal{G}_s'$ on 38 rectangles |
| $\frac{3}{2} ≤ ω < \frac{π}{2}$ | $\mathcal{G}_s' < 0$ | estimate at the turning latitude, below |

Given the four rows, $\mathcal{G}_s$ is positive up to $\frac{9}{8}$, strictly decreasing from there, and negative at $\frac{π}{2}$. The rows use $3 < π < \frac{22}{7}$.

*The difference form.* The difference from the value at $ω = 0$ is written out term by term; it is called the difference form below. With $\mathcal{G}_s(0) = \ln(16 s) - 2 M(s) - π s + s^2$, $z = s\,y \sin(ω x)$ and $m_n = \int_0^{π/2} \sin^{2n+1} u\,du$,

$$\begin{aligned}\mathcal{G}_s(ω) - \mathcal{G}_s(0) ={}& 2 \int_0^1 \ln\cos(ω x)\,dx + (π s - s^2)\Big(1 - \frac{\sin ω}{ω}\Big) - \frac{A_s(y)}{ω} + \int_0^1 \big[\tfrac{1}{2} \ln(1 - z^2) - \operatorname{artanh} z\big]\,dx \\ & - \frac{4 ω^2}{π} \int_0^1 x\,t'(ω x)\,dx + \ln(1 + y^2) - 2 \ln(1 - y^2), \qquad A_s(y) = \sum_{n ≥ 1} \frac{π - s^{2n+1} m_n}{2n + 1}\,y^{2n+1}.\end{aligned}$$

This follows from the formula for $\mathcal{G}_s$ term by term: $\mathrm{Cl_2}(π - 2ω)/ω = 2 \int_0^1 \ln(2 \cos ω x)\,dx$; $2 \ln\cosh t + \ln(2 \cosh 2t) = \ln 2 + \ln(1 + y^2) - 2 \ln(1 - y^2)$; $N_s(t) = M(s) + \mathbb{E}(t - \lvert T \rvert)^{+}$ with $\mathbb{E}(t - \lvert T \rvert)^{+} = \int_0^{ω} \frac{2u}{π}\,t'(u)\,du$; pairing the phases $\pm u$, $\frac{π W_s}{2ω} = \int_0^1 \frac{1}{2} \ln(1 - z^2)\,dx + \frac{1}{ω} \int_{ω}^{π/2} \operatorname{artanh}(s\,y \sin u)\,du$; and the last integral taken over $[0, \frac{π}{2}]$, together with $t = \operatorname{artanh} y$, is expanded in powers of $y$, where the terms of first order give $(s^2 - π s) \frac{\sin ω}{ω}$. All coefficients of $A_s$ are positive, and the terms from $n = N + 1$ on sum to at most $\frac{π\,y^{2N+3}}{(2N + 3)(1 - y^2)}$.

*Estimate at the origin.* For $\underline{s} ≤ s ≤ \bar{s}$ with $\bar{s}^2 ≤ \frac{1}{2}$ and $0 < ω ≤ r$, $\mathcal{G}_s(ω) ≥ \mathcal{G}_s(0) + c_0\,ω^2$ with

$$\begin{aligned}c_0 ={}& -\frac{1}{3 (1 - r^2/2)^2} + 3\underline{s}\,\Big(\frac{1}{6} - \frac{r^2}{120}\Big) - \frac{\bar{s}^2}{6} - \frac{22\,\bar{s}^3}{21\,(1 - \bar{s}^2 r^2)} - \frac{\bar{s}^2}{2 (1 - \bar{s}^4 r^2)} - \frac{\bar{s}^4 r^2}{6 (1 - \bar{s}^4 r^4)} \\ & - \frac{2\bar{s}}{3} + 3 \underline{s}^2 \Big(1 - \frac{r^2}{6}\Big)^2 - \frac{\bar{s}^4 r^2}{2}.\end{aligned}$$

The terms bound those of the difference form in order: $\ln\cos u ≥ -\frac{u^2}{2 (1 - r^2/2)}$ from $\tan v ≤ \frac{v}{1 - v^2/2}$, of which $c_0$ uses the weaker form with the square; $\frac{ω^2}{6} - \frac{ω^4}{120} ≤ 1 - \frac{\sin ω}{ω} ≤ \frac{ω^2}{6}$; $A_s(y) ≤ \frac{π y^3}{3 (1 - y^2)}$ with $y ≤ s ω$; $\operatorname{artanh} z ≤ \frac{z}{1 - z^2}$ and $\frac{1}{2} \ln(1 - z^2) ≥ -\frac{z^2}{2 (1 - z^2)}$ with $z ≤ s^2 ω^2 x$; $t' ≤ s$; and $\ln(1 + y^2) - 2 \ln(1 - y^2) ≥ 3 y^2 - \frac{1}{2} y^4$ with $s ω (1 - \frac{r^2}{6}) ≤ y ≤ s ω$. With $r = \frac{1}{4}$:

| $[\underline{s}, \bar{s}]$ | $c_0$ | lower bound of $\mathcal{G}_s(0)$ on $[\underline{s}, \bar{s}] \cap [\frac{1}{3}, s_+]$ | conclusion on $0 < ω ≤ \frac{1}{4}$ |
|---|---|---|---|
| $[\frac{1}{3}, \frac{1}{2}]$ | −0.49874 | 0.22 | $\mathcal{G}_s ≥ 0.22 - 0.49874/16 > 0$ |
| $[\frac{1}{2}, \frac{3}{5}]$ | −0.24988 | 0.108 | $> 0$ |
| $[\frac{3}{5}, \frac{13}{20}]$ | −0.01883 | 0.051 | $> 0$ |
| $[\frac{13}{20}, \frac{7}{10}]$ | +0.03227 | 0 | $\mathcal{G}_s ≥ c_0 ω^2 > 0$ |

The lower bounds of $\mathcal{G}_s(0) = \frac{1}{2} \mathcal{J}(s)$ come from its values at the ends of each interval, since $\mathcal{J}$ increases and then decreases (`configuration-theory.md` §3), and from $\mathcal{G}_s(0) ≥ 0$ for $s_- ≤ s ≤ s_+$.

*Estimate at the turning latitude.* For $s ≤ \frac{7}{10}$ and $\frac{3}{2} ≤ ω < \frac{π}{2}$ the parts of $\mathcal{G}_s'$ satisfy: the Clausen part is $-2 \int_0^1 x \tan(ω x)\,dx ≤ -\big(\frac{2ω}{3} + \frac{2ω^3}{15} + \frac{4ω^5}{105} + \frac{34 ω^7}{2835}\big) ≤ -\frac{21}{11}$, from the first four terms of the series of the tangent; the ordinate part is $-π \big(\frac{t'}{ω} - \frac{t}{ω^2}\big) ≤ \frac{π t}{ω^2} ≤ \frac{22}{7} \cdot \frac{4}{9}$, since $t ≤ β < 1$; the regular part is $\frac{1}{ω} \big[\ln(1 - y^2) + \frac{π}{2} y' V_s - \frac{π W_s}{2ω}\big] ≤ \frac{π}{3} \frac{s^2}{10 (1 - s^4)} + \frac{s^4}{3 (1 - s^4)}$, by $y' = s \cos ω ≤ \frac{s}{10}$, $V_s ≤ \frac{s}{1 - s^4}$ and $\frac{π W_s}{2ω} ≥ -\frac{s^4}{2 (1 - s^4)}$; and the zonal and hyperbolic parts are at most $\frac{s}{10 (1 - s^2)} \big(6s - \frac{21}{11}\big)$ at $s = \frac{7}{10}$, since $\frac{4ω}{π} ≥ \frac{21}{11}$. Each bound is nondecreasing in $s$, and at $s = \frac{7}{10}$ the sum is $-\frac{73004}{2925615} < 0$.

*Interval enclosures.* On a rectangle in $(s, ω)$ with rational corners the difference form and the five parts of $\mathcal{G}_s'$ are evaluated in outward-rounded interval arithmetic. Every integral is written over $[0, 1]$ and enclosed by the mean of the interval ranges of its integrand on equal panels, so that no quadrature error is estimated. $A_s$ is summed with the tail bound above. $\mathcal{G}_s(0)$ on a rectangle is bounded below by the smaller of its enclosures at the two ends in $s$, and by 0; the rectangles reach $s = \frac{139}{200} > s_+$, and positivity of $\mathcal{G}_s$ is claimed only for $s ≤ s_+$. The rectangles cover $[\frac{1}{3}, \frac{139}{200}] \times [\frac{1}{4}, \frac{9}{8}]$ and $[\frac{1}{3}, \frac{139}{200}] \times [\frac{9}{8}, \frac{3}{2}]$ exactly. The partition, its generator and a separately written checker are in `formalization/crossing/` (§10, §11). ∎

*Theorem.* For $\frac{69}{100} ≤ s ≤ 1$: $\mathcal{G}_s$ increases strictly on $0 < ω ≤ \frac{3}{4}$; $\mathcal{G}_s > 0$ on $\frac{3}{4} ≤ ω ≤ 1$; every zero of $\mathcal{G}_s$ in $1 ≤ ω < \frac{π}{2}$ has $\mathcal{G}_s' < 0$. Consequently, for $s_+ < s < 1$ the family has exactly two stationary points with $t > 0$: one with phase below $\frac{3}{4}$, where $\mathcal{G}_s' > 0$, and one with phase above 1, where $\mathcal{G}_s' < 0$. For the polar orbit, $s = 1$, it has exactly one, with phase below $\frac{3}{4}$.

The proof again combines an estimate by hand with interval enclosures, on rectangles covering $[\frac{69}{100}, 1]$ in $s$:

| phases | statement | by |
|---|---|---|
| $0 ≤ ω ≤ \frac{3}{4}$ | $\mathcal{G}_s'(ω)/ω > 0$ | interval enclosure on 142 rectangles |
| $\frac{3}{4} ≤ ω ≤ 1$ | $\mathcal{G}_s > 0$ | interval enclosure on 1129 rectangles |
| $1 ≤ ω ≤ \frac{3}{2}$ | on each rectangle, $\mathcal{G}_s > 0$ or $\mathcal{G}_s' < 0$ | interval enclosure on 414 rectangles, 309 of the first kind and 105 of the second |
| $\frac{3}{2} ≤ ω < \frac{π}{2}$ | $\mathcal{G}_s' < 0$ | estimate at the turning latitude, below |

For $s_+ < s < 1$, $\mathcal{G}_s(0) < 0$ (`configuration-theory.md` §3) and $\mathcal{G}_s(\frac{3}{4}) > 0$, so the first row gives exactly one zero below $\frac{3}{4}$. Beyond $\frac{3}{4}$ every zero lies where $\mathcal{G}_s' < 0$; two zeros of that kind in succession are impossible, and $\mathcal{G}_s(\frac{π}{2}) < 0$, so there is exactly one. For $s = 1$ every $t$ is inside the band, and $F_1'(t) \to 0$ as $t \to \infty$: the zonal term is $O(t e^{-t})$, the term across the rings is $O(e^{-4t})$, and the term of the ring tends to 0 by dominated convergence, the density $\frac{1}{π} \operatorname{sech} T$ being bounded and tending to 0 at $t - v$ for each $v$. Hence $\mathcal{G}_1(ω) \to 0$ as $ω \to \frac{π}{2}$, and with $\mathcal{G}_1' < 0$ on the last strip $\mathcal{G}_1 > 0$ there; a zero beyond $\frac{3}{4}$ would be followed by another with $\mathcal{G}_1' ≥ 0$, which does not exist.

*The slope without division by the phase.* On the first row the difference form is differentiated and divided by $ω$ term by term, with $\operatorname{sinc} u = \frac{\sin u}{u}$, which decreases on $[0, π]$, and $ρ = s \operatorname{sinc} ω$, so that $y = ρ\,ω$:

$$\begin{aligned}\frac{\mathcal{G}_s'(ω)}{ω} ={}& -2 \int_0^1 \frac{x^2 \operatorname{sinc}(ω x)}{\cos(ω x)}\,dx + (π s - s^2) \int_0^1 x^2 \operatorname{sinc}(ω x)\,dx - \sum_{n ≥ 1} (π - s^{2n+1} m_n)\,ρ^{2n} ω^{2n-2} \Big(y' - \frac{ρ}{2n + 1}\Big) \\ & - \int_0^1 \frac{s^2 x\,[\cos(ω x) \operatorname{sinc} ω + \operatorname{sinc}(ω x) \cos ω]}{1 - s^2 \sin(ω x) \sin ω}\,dx - \frac{4}{π}\,t' + ρ\,y' \Big(\frac{2}{1 + y^2} + \frac{4}{1 - y^2}\Big).\end{aligned}$$

Here $\frac{1}{2} \ln(1 - z^2) - \operatorname{artanh} z = \ln(1 - z)$ was used for the fourth term. The terms of the series from $n = N + 1$ on are at most $π\,ρ^{2N+2} ω^{2N} (y' + ρ)/(1 - y^2)$ in absolute value. The expression is continuous at $ω = 0$.

*The slope with one coefficient of $t'$.* For the remaining rows, with $\frac{π W_s}{2ω}$ and $V_s$ written as integrals over the two parts $[0, ω]$ and $[ω, \frac{π}{2}]$ of the phase as before,

$$\mathcal{G}_s' = \Big(\frac{\mathrm{Cl_2}(π - 2ω)}{ω}\Big)' + \frac{1}{ω} \Big[2 \ln(1 + y) + \frac{π}{2}\,y' V_s - \frac{π W_s}{2ω}\Big] + \frac{(π - 2ω)\,t}{ω^2} + t'\,k_s(ω),$$

$$k_s(ω) = -\frac{(π - 2ω)^2}{π ω} - 2 (1 - y) - \frac{2 (1 - y)^2}{1 + y^2} ≤ 0.$$

This is the sum of the five parts with $\ln(1 - y^2) = 2 \ln(1 + y) - 2t$ and $\frac{(π - 2ω)^2}{π ω} = \frac{π}{ω} - 4 + \frac{4ω}{π}$. Since $t' > 0$, the last term, the only one unbounded as $s \to 1$ and $ω \to \frac{π}{2}$, may be dropped in an upper bound. For the sign of $\mathcal{G}_s$ the same substitution gives the grouping

$$\mathcal{G}_s = \ln(2s) + \frac{\mathrm{Cl_2}(π - 2ω)}{ω} + \frac{π W_s}{2ω} - 2M - \frac{(π - 2ω)^2}{π ω}\,t + \frac{4}{π} \int_0^{ω} t(u)\,du + \ln\big(2 (1 + y^2)\big) - 4 \ln(1 + y),$$

from $N_s = M + \frac{2ω}{π} t - \frac{2}{π} \int_0^{ω} t(u)\,du$.

*Estimate at the turning latitude, for all $s$.* Let $0 < s ≤ 1$, $\frac{3}{2} ≤ ω < \frac{π}{2}$ and $η = \frac{π}{2} - ω ≤ \frac{1}{14}$. Then: $\big(\frac{\mathrm{Cl_2}(π - 2ω)}{ω}\big)' ≤ \frac{2 \ln(2 \cos ω)}{ω} = \frac{2 \ln(2 \sin η)}{ω} < -\frac{19}{5} \cdot \frac{7}{11} = -\frac{133}{55}$, since $\mathrm{Cl_2}(π - 2ω) ≥ 0$, $2 \sin η ≤ \frac{1}{7}$ and $\ln 7 > \frac{19}{10}$; $\frac{π W_s}{2ω} ≥ \frac{1}{ω} \int_0^{ω} \ln\cos u\,du ≥ -\ln 2$, the mean of the decreasing function $\ln\cos$ over $[0, ω]$ being at least its mean over $[0, \frac{π}{2}]$, so $\frac{1}{ω} \big[2 \ln(1 + y) - \frac{π W_s}{2ω}\big] ≤ \frac{3 \ln 2}{ω} < \frac{7}{5}$; $V_s ≤ \frac{2}{π}\,η\,\frac{s}{1 - y^2}$ with $1 - y^2 ≥ \sin^2 η$ and $y' = s \sin η$, so $\frac{π}{2ω}\,y' V_s ≤ \frac{η}{ω \sin η} ≤ \frac{2}{3} \big(1 - \frac{η^2}{6}\big)^{-1} ≤ \frac{784}{1175}$; and $t ≤ \operatorname{artanh}(\cos η) = \ln\cot\frac{η}{2} ≤ \ln\frac{3}{η}$, so $\frac{(π - 2ω)\,t}{ω^2} ≤ \frac{2 η \ln(3/η)}{ω^2} < \frac{16}{63}$, as $η \ln\frac{3}{η}$ increases on $η ≤ \frac{1}{14}$ and $\ln 42 < 4$. The sum is $-\frac{78968}{814275} < 0$. ∎

*Consequences.* The number of stationary points of the family with $t > 0$ is

$$0 \quad (0 < s ≤ s_-), \qquad 1 \quad (s_- < s ≤ s_+), \qquad 2 \quad (s_+ < s < 1), \qquad 1 \quad (s = 1).$$

Since $F_s' = p\,\mathcal{G}_s$, at a zero $ω_0$ of $\mathcal{G}_s$

$$F_s''\big(t(ω_0)\big) = \frac{p\,\mathcal{G}_s'(ω_0)}{t'(ω_0)},$$

which is $4\ell$ in the notation of `configuration-theory.md` §7; so every stationary point with $t > 0$ is nondegenerate in the family: the one present for $s > s_-$ is a maximum, and the one added for $s > s_+$ is a minimum. $\mathcal{G}_s(ω)$ is continuously differentiable in $(s, ω)$, so by the implicit function theorem and uniqueness the maxima form one smooth branch for $s_- < s < 1$, born at $ι_-$ (`configuration-theory.md` §6), and the minima one smooth branch for $s_+ < s ≤ 1$, born at $ι_+$; neither has a fold in the family. For near-polar orbits the maximum is the one of the theorem of §4, so that $β^2 (β - t) \to a_\ast$ along the branch. Bifurcations in the directions transverse to the family are not excluded by any of this.

The variance along the family is therefore: strictly decreasing for $0 < s ≤ s_-$; increasing to the maximum and then decreasing for $s_- < s ≤ s_+$; decreasing to the minimum, increasing to the maximum and decreasing again for $s_+ < s < 1$; decreasing to the minimum and increasing from there for $s = 1$. With $t_{\min}(s)$ the minimum,

$$\inf_{t ≥ 0} F_s(t) = \begin{cases} \mathcal{V}_s(A_{\mathrm{M}}) & 0 < s ≤ s_-, \\ \min\{F_s(0),\ \mathcal{V}_s(A_{\mathrm{M}})\} & s_- < s ≤ s_+, \\ \min\{F_s(t_{\min}(s)),\ \mathcal{V}_s(A_{\mathrm{M}})\} & s_+ < s < 1, \\ F_1(t_{\min}(1)) & s = 1, \end{cases}$$

and the infimum is attained exactly when the variance of that member, the square or the minimum, is not above $\mathcal{V}_s(A_{\mathrm{M}})$. For $s ≤ \frac{2}{5}$, that is $ι ≤ 23.578°$, the infimum is $\mathcal{V}_s(A_{\mathrm{M}})$ and is not attained: $F_s(0) ≥ \frac{1}{8}\,\mathbb{E}\,\mathrm{Li_2}(e^{-8\lvert T \rvert}) ≥ \frac{1}{8} e^{-8β} = \frac{1}{8} \big(\frac{1 - s}{1 + s}\big)^4 ≥ 0.0042$ and $\mathcal{V}_s(A_{\mathrm{M}}) ≤ \frac{π^2}{12} \tan^4\frac{ι}{2} ≤ 0.0016$ there. For larger $s$ the comparison of the two is the subject of §7.

## 7. The infimum over the family and its attainment

By §6 the infimum of $F_s$ over $t ≥ 0$ is the smaller of $\mathcal{V}_s(A_{\mathrm{M}})$ and the variance of one member of the family: the square for $s ≤ s_+$ and the minimum $t_{\min}(s)$ for $s > s_+$. Write $\hat{F}(s, ω) = F_s(t(ω))$ for the variance of the member of phase $ω$, and $ω_{\min}(s) < \frac{3}{4}$ for the phase of the minimum.

*Theorem.* There is exactly one $s_{\mathrm{a}}$ in $(s_+, 1)$ with $F_s(t_{\min}(s)) = \mathcal{V}_s(A_{\mathrm{M}})$; it satisfies $\frac{163}{200} < s_{\mathrm{a}} < \frac{83}{100}$, that is $54.58° < ι_{\mathrm{a}} < 56.10°$. For $0 < s < s_{\mathrm{a}}$ the infimum of the variance over the family is $\mathcal{V}_s(A_{\mathrm{M}})$ and is not attained. For $s_{\mathrm{a}} ≤ s ≤ 1$ it is $F_s(t_{\min}(s))$, attained at the minimum, and for $s > s_{\mathrm{a}}$ at no other member.

Numerically $s_{\mathrm{a}} = 0.8289730342$, $ι_{\mathrm{a}} = 55.99338787°$, with the rings at 24.8914° and the common variance 0.040768944, $σ = 0.20191$ (§11).

The proof has four ranges of $s$:

| range | statement | by |
|---|---|---|
| $0 < s ≤ \frac{2}{5}$ | $F_s(0) > \mathcal{V}_s(A_{\mathrm{M}})$ | §6 |
| $\frac{2}{5} ≤ s ≤ \frac{139}{200}$ | $F_s(0) > \mathcal{V}_s(A_{\mathrm{M}})$ | interval enclosure on 3 intervals |
| $\frac{69}{100} ≤ s ≤ \frac{163}{200}$ | $\hat{F}(s, ω) > \mathcal{V}_s(A_{\mathrm{M}})$ for $0 ≤ ω ≤ \frac{3}{4}$ | interval enclosure on 213 rectangles |
| $\frac{163}{200} ≤ s < 1$ | $\frac{d}{ds} \big[F_s(t_{\min}(s)) - \mathcal{V}_s(A_{\mathrm{M}})\big] < -\frac{1}{100}$ | estimate below |

together with $\hat{F}(\frac{83}{100}, \frac{267}{500}) < \mathcal{V}_{83/100}(A_{\mathrm{M}})$, by interval enclosure at that point.

*Proof.* The first two rows give $F_s(0) > \mathcal{V}_s(A_{\mathrm{M}})$ for $s ≤ s_+ < \frac{139}{200}$, and the third gives $F_s(t_{\min}(s)) > \mathcal{V}_s(A_{\mathrm{M}})$ for $s_+ < s ≤ \frac{163}{200}$, since $ω_{\min} < \frac{3}{4}$. Let $Δ(s) = F_s(t_{\min}(s)) - \mathcal{V}_s(A_{\mathrm{M}})$ on $s_+ < s < 1$. It is positive at $\frac{163}{200}$ and strictly decreasing from there by the fourth row. On $0 < ω ≤ \frac{3}{4}$ the variance of the family at $s = \frac{83}{100}$ is smallest at $ω_{\min}$ (§6), so $Δ(\frac{83}{100}) ≤ \hat{F}(\frac{83}{100}, \frac{267}{500}) - \mathcal{V}_{83/100}(A_{\mathrm{M}}) < 0$. Hence $Δ$ has exactly one zero, between $\frac{163}{200}$ and $\frac{83}{100}$, and is negative beyond it. The bounds in degrees follow from $\sin 54.58° < \frac{163}{200}$ and $\frac{83}{100} < \sin 56.10°$. For the polar orbit the only stationary point with $t > 0$ is the global minimum of the family (§6). The statements on the infimum follow from §6. ∎

*The variance in the phase.* With $Z = \lvert \sin U \rvert$, $r = \operatorname{artanh}(s Z)$, $t = \operatorname{artanh}(s \sin ω)$, $m = \max(r, t)$ and $f = m - \ln\cosh r$, the symmetry of $T$ gives

$$\hat{F}(s, ω) = \operatorname{Var} f + \tfrac{1}{8}\,\mathbb{E}\big[\mathrm{Li_2}(e^{-4\lvert r - t \rvert}) + \mathrm{Li_2}(e^{-4(r + t)})\big] + \tfrac{1}{4}\,\mathbb{E}\,\mathrm{Li_2}(-e^{-4m}).$$

At fixed $ω$ the point $Z = \sin ω$ where $r = t$ does not depend on $s$. For the enclosures the expectation over $U$ is bounded by the mean of the interval ranges on equal panels; the variance is taken about a fixed centre; $\mathrm{Li_2}$ of a positive argument is bounded by partial sums and a bound of the tail, and $\mathrm{Li_2}$ of a negative argument by partial sums of its alternating series; $\mathcal{V}_s(A_{\mathrm{M}})$, which increases in $s$, is taken at the end of the interval in $s$ that makes the bound valid.

*The estimate for $s ≥ \frac{163}{200}$.* The branch of minima is smooth and $\partial_ω \hat{F} = 0$ on it, so $\frac{d}{ds}\,F_s(t_{\min}(s)) = \partial_s \hat{F}(s, ω_{\min}(s))$. Fix $ω$ with $z = \sin ω ≤ \sin\frac{3}{4} < \frac{7}{10}$ and differentiate the three terms in $s$.

Term of the ring. $\frac{d}{ds} \operatorname{artanh}(s Z) = \frac{Z}{1 - s^2 Z^2}$ increases in $Z$, so $\lvert r - t \rvert$ and $r + t$ are nondecreasing in $s$ for every $Z$, and the term is nonincreasing in $s$.

Term across the rings. With $x = s \max(Z, z)$, $e^{-4m} = \big(\frac{1 - x}{1 + x}\big)^2 = v$ and $\partial_s m = \frac{x}{s (1 - x^2)}$, so $\partial_s\,\frac{1}{4} \mathrm{Li_2}(-v) = \ln(1 + v)\,\frac{x}{s (1 - x^2)} ≤ \frac{x (1 - x)}{s (1 + x)^3} ≤ \frac{1}{10 s}$, the last because $(1 + x)^3 - 10 x (1 - x) = x^3 + (13 x^2 - 7x + 1) > 0$, the quadratic having a negative discriminant.

Zonal term. $f = t + \frac{1}{2} \ln(1 - s^2 Z^2)$ for $Z < z$ and $f = \ln(1 + s Z)$ for $Z > z$; $\partial_s f = \frac{z}{1 - s^2 z^2} - \frac{s Z^2}{1 - s^2 Z^2}$ and $\frac{Z}{1 + s Z}$ respectively. Both $f$ and $\partial_s f$ decrease in $Z$ up to $z$ and increase beyond, so their ranges are

$$R_f = \max\Big\{-\tfrac{1}{2} \ln(1 - s^2 z^2),\ \ln\frac{1 + s}{1 + s z}\Big\}, \qquad R' = \max\Big\{\frac{z}{1 - s^2 z^2},\ \frac{1}{1 + s}\Big\} - \frac{z}{1 + s z}.$$

By Grüss's inequality $\partial_s \operatorname{Var} f = 2 \operatorname{Cov}[f, \partial_s f] ≤ \frac{1}{2} R_f R'$. Here $-\frac{1}{2} \ln(1 - s^2 z^2) < -\frac{1}{2} \ln\frac{51}{100} < 0.34 < \ln(1 + s)$. If $R' ≤ \frac{1}{1 + s}$, then $R_f R' ≤ \frac{\ln(1 + s)}{1 + s} ≤ \frac{\ln 2}{2}$, as $\frac{\ln u}{u}$ increases on $u ≤ 2$. Otherwise $R' = \frac{s z^2}{1 - s^2 z^2} ≤ \frac{49}{51}$; its product with the first value of $R_f$ is below $0.34 \cdot \frac{49}{51}$, and with the second, by $\ln\frac{1 + s}{1 + s z} ≤ \frac{s (1 - z)}{1 + s z} ≤ \frac{1 - s z}{1 + s z}$, at most $\frac{s z^2}{(1 + s z)^2} ≤ \frac{49}{289}$. Both are below $\frac{\ln 2}{2}$. Hence $\partial_s \operatorname{Var} f ≤ \frac{\ln 2}{4}$ and

$$\partial_s \hat{F}(s, ω) ≤ \frac{\ln 2}{4} + \frac{1}{10 s} \qquad (s ≥ \tfrac{163}{200},\ 0 < ω ≤ \tfrac{3}{4}).$$

Mercator limit. With $q = \tan\frac{ι}{2}$, $\frac{q'}{q} = \frac{1}{s \sqrt{1 - s^2}}$ and $\frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}}) = \frac{-2 \ln(1 - q^4)}{s \sqrt{1 - s^2}}$, which increases for $s^2 ≥ \frac{1}{2}$. At $s = \frac{163}{200}$, $\sqrt{1 - s^2} < \frac{29}{50}$ and $-\ln(1 - u) ≥ u + \frac{1}{2} u^2$ give $\frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}}) > 0.3101$, while $\frac{\ln 2}{4} + \frac{1}{10 s} < \frac{7}{40} + \frac{20}{163} < 0.2977$. The difference exceeds $\frac{1}{100}$ at $\frac{163}{200}$ and, by the monotonicity of both sides, for all larger $s < 1$.

The inclinations $ι_+$ and $ι_{\mathrm{a}}$ are different events. Between them the family has a minimum with separated rings whose variance is above the Mercator limit: a local minimum of the family that is not its infimum. As $s$ increases through $s_{\mathrm{a}}$ the infimum is continuous, while the place where it is approached or attained jumps from the collision of the rings at the poles to the member with rings near 24.89°. Nothing here compares the family with configurations outside it.

**The polar orbit.** For $s = 1$, $T = \operatorname{artanh}(\sin U)$ with the phase $U$ uniform on $(-\frac{π}{2}, \frac{π}{2})$ and $\frac{dT}{dU} = \cosh T$, so the density of $T$ is $\frac{1}{π} \operatorname{sech} T$ on the whole line, and the formulas of §2 for $F_1$ and $F_1'$ hold with $p = \mathbb{P}(\lvert T \rvert < t) = \frac{4}{π} \arctan\tanh\frac{t}{2}$: the proof of §2 uses the density only through the integrability of the logarithm against it, and for $s = 1$ the density is bounded and continuous, so the derivatives of the three terms are dominated near every $t > 0$ and the expectations are differentiated under the integral. With $Y = \lvert T \rvert$, of density $\frac{2}{π} \operatorname{sech} Y$ on $Y > 0$, $m = \max(Y, t)$ and $L_t = m - \ln\cosh Y$,

$$F_1(t) = \operatorname{Var}[L_t] + \tfrac{1}{8}\,\mathbb{E}\big[\mathrm{Li_2}\big(e^{-4\lvert Y - t \rvert}\big) + \mathrm{Li_2}\big(e^{-4(Y + t)}\big)\big] + \tfrac{1}{4}\,\mathbb{E}\,\mathrm{Li_2}\big(-e^{-4m}\big),$$

$$F_1'(t) = 2 \operatorname{Cov}\big[L_t, \mathbf{1}_{Y < t}\big] + \tfrac{1}{2}\,\mathbb{E}\big[\operatorname{sgn}(t - Y) \ln\big(1 - e^{-4\lvert Y - t \rvert}\big)\big] + \tfrac{1}{2}\,\mathbb{E} \ln\big(1 - e^{-4(Y + t)}\big) + p \ln\big(1 + e^{-4t}\big).$$

*Theorem (the minimum for the polar orbit).* For $s = 1$ the rings of the one stationary point of the family lie at a latitude between 35.9032529° and 35.9032530°, and

$$0.0339079474869961064 < F_1(t_{\min}(1)) = \inf_{t ≥ 0} F_1(t) < 0.0339079474869961196.$$

The statement is computer-assisted: it rests on the enclosures of the table, by one program in ball arithmetic (§10).

| quantity | enclosure |
|---|---|
| $F_1'$ at the ordinate $t_-$ of the latitude 35.9032529° | $-2.30205953643 \times 10^{-10} \pm 4.8 \times 10^{-22}$ |
| $F_1'$ at the ordinate $t_+$ of the latitude 35.9032530° | $+2.94087116189 \times 10^{-10} \pm 1.5 \times 10^{-22}$ |
| $F_1$ at $t_0 = \frac{1}{2}(t_- + t_+)$ | $0.033907947486996119535 \pm 5.6 \times 10^{-22}$ |
| $\lvert F_1' \rvert$ on a ball of ordinates that contains $[t_-, t_+]$ | at most $6.08 \times 10^{-9}$ |
| $t_+ - t_-$ | below $2.155 \times 10^{-9}$ |

*Proof.* $F_1'$ is continuous and changes sign between $t_-$ and $t_+$, and the family has exactly one stationary point with $t > 0$ for $s = 1$, a minimum (§6); so $t_- < t_{\min}(1) < t_+$, and the infimum over the family is $F_1(t_{\min}(1))$ (§6). It is at most $F_1(t_0)$, and at least $F_1(t_0) - (t_+ - t_-) \max \lvert F_1' \rvert > F_1(t_0) - 1.31 \times 10^{-17}$ by the mean value theorem. ∎

The ordinates are $0.672189586564 < t_{\min}(1) < 0.672189588719$. In floating point with 40 digits the zero of $F_1'$ is at the ordinate 0.67218958751015, latitude 35.9032529439°, with the variance 0.033907947486996119533 (§11).

## 8. Stability of the branch of minima in all directions

The results of §6 and §7 concern the family. This section concerns the eight coordinates of the four cone points, with the Hessian and the notation $\ell$, $S$, $C$, $a$, $b$, $Q$, $\mathfrak{D}$ of `configuration-theory.md` §7.

*Theorem.* For every $s_+ < s ≤ 1$ the minimum of the family is a nondegenerate strict local minimum of the variance among all p2 configurations, modulo the common rotation in longitude: its Hessian has seven positive eigenvalues and the zero of the rotation. The two double eigenvalues of the tilt block are larger than $2 \times 10^{-4}$ along the whole branch.

*Proof.* The minimum is a stationary point in all eight coordinates (`configuration-theory.md` §6), and its phase $ω_{\min}$ is the only zero of $\mathcal{G}_s$ on $0 < ω ≤ \frac{3}{4}$, where $\mathcal{G}_s$ increases (§6). There $\ell = \frac{1}{4} F_s'' > 0$ and $p = \frac{2 ω_{\min}}{π} < \frac{3}{2π} < \frac{1}{2}$, so by the criterion of `configuration-theory.md` §7 it remains to show $\mathfrak{D} > 0$ at the minimum. At a stationary point $4\ell = \frac{p\,\mathcal{G}_s'(ω)}{t'(ω)}$ (§6). Put

$$4\ell^\ast(s, ω) = \frac{p\,ω}{t'(ω)} \cdot \frac{\mathcal{G}_s'(ω)}{ω}, \qquad \mathfrak{D}^\ast = (4\ell^\ast + C - S)(a + b) - Q^2,$$

functions of $(s, ω)$ that equal $4\ell$ and $\mathfrak{D}$ at $ω = ω_{\min}(s)$. Away from the minimum $4\ell^\ast$ is not the curvature of the family, since $F_s'' = (p\,\mathcal{G}_s)'/t'$ has the further term $p'\,\mathcal{G}_s/t'$; $\mathfrak{D}^\ast$ is used only at the minimum.

The interval $[\frac{69}{100}, 1]$ of $s$ is divided into 56 intervals with rational ends, each with a phase bracket $0 ≤ ω_l < ω_r ≤ \frac{3}{4}$. For each, interval arithmetic gives $\mathcal{G}_s(ω_l) < 0 < \mathcal{G}_s(ω_r)$ for every $s$ of the interval, so that $ω_l < ω_{\min}(s) < ω_r$, and $\mathfrak{D}^\ast > 0$ on the rectangle, hence $\mathfrak{D} > 0$ at the minimum. On the first interval, which contains $s_+$, $ω_l = 0$ and only the sign at $ω_r$ is used; the minimum exists there for $s > s_+$ only. On each rectangle the same enclosures give $\mathfrak{D}^\ast / [4 (4\ell^\ast + C - S + a + b)] > 2.07 \times 10^{-4}$, a lower bound of the smaller tilt eigenvalue at the minimum. ∎

*The enclosures.* $\mathcal{G}_s(ω)$ on an interval of $s$ is enclosed in mean-value form, its value at the midpoint from the difference form of §6 plus the displacement in $s$ times an enclosure of $\partial_s \mathcal{G}_s(ω)$ over the interval. Differentiating the difference form term by term,

$$\begin{aligned}\partial_s \mathcal{G}_s(ω) ={}& \frac{1}{s} - 2 M'(s) - π + 2s + (π - 2s)\Big(1 - \frac{\sin ω}{ω}\Big) - \frac{1}{s\,ω} \sum_{n ≥ 1} (π - 2 s^{2n+1} m_n)\,y^{2n+1} - \int_0^1 \frac{2 s \sin(ω x) \sin ω}{1 - s^2 \sin(ω x) \sin ω}\,dx \\ & - \frac{4 ω^2}{π} \int_0^1 \frac{x \cos(ω x)\,(1 + R_1^2)}{(1 - R_1^2)^2}\,dx + \frac{2 y \sin ω}{1 + y^2} + \frac{4 y \sin ω}{1 - y^2},\end{aligned}$$

with $M'(s) = \mathbb{E} \frac{Z}{1 + s Z}$, $Z = \lvert \sin U \rvert$, and $R_1 = s \sin(ω x)$. $\mathcal{G}_s'(ω)/ω$ is enclosed by the expression of §6 without division by the phase, and $S$, $C$, $a$, $b$, $Q$ by the bounded forms of `configuration-theory.md` §7.

*Consequences.* No eigenvalue of the Hessian vanishes on the branch of minima, so no further branch of stationary configurations leaves it. The bound on the tilt eigenvalues is uniform; the whole Hessian has no uniform bound, since $\ell \to 0$ at $s_+$. For $s_+ < s < s_{\mathrm{a}}$ the minimum is a strict local minimum among all p2 configurations whose variance is above the Mercator limit (§7); from $s_{\mathrm{a}}$ on it attains the infimum of the family. Neither statement excludes configurations of smaller variance away from the family, or other collisions of cone points. The stability of the branch of maxima is not addressed; numerically it has four negative eigenvalues except next to $ι_-$ (`numerics/conformal/checks/occupancy_tworing_check.log`, part 5).

## 9. Stationary points of the family: numerical continuation

The values in this section are numerical: zeros of $F_s'$ found from its sign changes on a grid in $t$, with residuals below 1e-11, and eigenvalues from the formulas of `configuration-theory.md` §7, in which $\ell = \frac{1}{4} F_s''$ is formed from the first variation of §2. The number of stationary points and the continuity of the two branches are established in §6; their positions, variances and eigenvalues are computed here.

**Counts.** On the grid the family has no stationary point with $t > 0$ at 3° and 5.3°; exactly one, a maximum of the family, at 10 inclinations from 5.35° to 43.9°; and exactly two at 10 inclinations from 44° to 89.9°, a minimum followed by a maximum. These are the counts established in §6, where the maxima are shown to continue the pair born at $ι_-$ and the minima the pair born at $ι_+$.

| ι [°] | 5.39 | 10 | 30 | 44 | 45 | 50 | 60 | 70 | 80 | 82.6 | 89 | 89.9 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| rings of the maximum [°] | 0.714 | 8.171 | 28.349 | 42.463 | 43.497 | 48.707 | 59.205 | 69.629 | 79.895 | 82.537 | 88.997 | 89.900 |
| rings of the minimum [°] | | | | 1.131 | 7.716 | 18.268 | 27.962 | 32.885 | 35.228 | 35.540 | 35.897 | 35.903 |
| σ at the minimum | | | | 0.2044 | 0.2051 | 0.2054 | 0.1986 | 0.1907 | 0.1857 | 0.1850 | 0.1842 | 0.1841 |
| $F_s$ at the minimum minus the Mercator limit | | | | 0.0284 | 0.0272 | 0.0183 | −0.0177 | −0.0920 | −0.2537 | −0.3263 | −0.6601 | −0.7677 |
| smallest tilt eigenvalue at the minimum | | | | 0.0588 | 0.0541 | 0.0378 | 0.0215 | 0.0122 | 0.0063 | 0.0054 | 0.0042 | 0.0042 |

**The branch of minima.** Its Hessian is positive definite modulo rotation (§8). Among the sampled inclinations the smallest eigenvalue is a tilt eigenvalue from 60° on, and it decreases to 0.0042 at the polar orbit, against the proved lower bound 0.0002. The rings rise from the equator to 35.90° as the orbit approaches polar. For the polar orbit itself the family has one stationary point, at 35.9033°, which is 0.639° above the latitude 35.2644° of the regular tetrahedron, with $σ = 0.18414$ and eigenvalues 0.0042, 0.0608, 0.0326, 0.1220 and 0.2597 besides the rotation. For near-polar orbits the best member of the family is therefore close to Lee edge-up, and its dispersion is well below that of the square: 0.1850 against 0.2293 at 82.6°.

**Against Mercator.** The variance of the minimum is above the limit $\frac{1}{2} \mathrm{Li_2}(\tan^4\frac{ι}{2})$ at 44°, 45° and 50° and below it from 60° on. By §7 the two are equal at exactly one inclination $ι_{\mathrm{a}}$, between 54.58° and 56.10°; its value 55.9934°, with the rings at 24.89°, is numerical. Below it the infimum of the family is not attained and is approached by members degenerating into Mercator, and above it the infimum is attained at the minimum. The square itself has the variance of Mercator at 57.554°, where it is not a stationary minimum of the family.

**The branch of maxima.** Its rings stay just below the turning latitude: 0.80° below at 60°, 0.063° at 82.6° and 0.0001° at 89.9°. In the scaling of §4, $β^2 (β - t)$ is 0.0476, 0.0638 and 0.0716 at these inclinations, on the way to $a_\ast = 0.1058$, which is reached slowly (§11). It has one negative eigenvalue only next to $ι_-$. The smaller tilt eigenvalue, which is 0.0146 at the square at $s_-$ (`configuration-theory.md` §6), vanishes at 5.3809°, 0.04° above $ι_-$, with the rings at 0.646°, and the common-shift eigenvalue at 5.5157°, with the rings at 1.342°; beyond that the branch has four negative eigenvalues at every sampled inclination. Eigenvalue crossings alone do not show that further branches leave it there.

## 10. Evaluation

`numerics/conformal/checks/occupancy_tworing.py` evaluates the reduced variance of §2, its first variation and the Hessian quantities of `configuration-theory.md` §7 by adaptive quadrature in the phase $U$, on open pieces split at 0 and at the phases of $\pm t$, with $1 - e^{-4r}$ formed by `expm1`; it also covers the polar orbit. Zeros of $F_s'$ are located from sign changes on 400 phases of the ring plus 40 points approaching the turning latitude geometrically, and refined by Brent's method. `numerics/conformal/checks/occupancy_tworing_phase.py` evaluates $\mathcal{G}_s$ from its formula and the five parts of $\mathcal{G}_s'$ by quadrature over the phase, split at $\pm ω$ and 0, with the Clausen function from mpmath. `formalization/crossing/` holds the certificate of §6 for $\frac{1}{3} ≤ s ≤ s_+$, that is, the recorded data from which every enclosure can be recomputed: the partition `single-crossing-certificate.json` with its generator `single_crossing_certificate.py` (mpmath interval arithmetic, 25 digits, 32 panels, bisection of undecided rectangles), `verify_partition.py` for the coverage, and `check_certificate.py`, written separately from the generator, which re-encloses $\mathcal{G}_s(ω) - \mathcal{G}_s(0)$ and $\mathcal{G}_s'$ on every recorded rectangle with 30 digits and 48 panels, encloses $\mathcal{G}_s(0)$ by the midpoint rule with its remainder, checks the coverage by areas and pairwise disjointness, and repeats the rational arithmetic of the two estimates. For $\frac{69}{100} ≤ s ≤ 1$ the same directory holds the partition `supercritical-two-root-certificate.json`, in which every rectangle carries the statement to be verified on it, the program `supercritical_two_root_certificate.py` that replays it (30 digits, 48 panels, 128 on the line $ω = 1$), and the separately written `check_supercritical.py` (30 digits, 64 panels, $M(s)$ enclosed between its values at the two ends of a rectangle). For the transition of §7 the same directory holds the partition `two-ring-transition-certificate.json`, the program `two_ring_transition_certificate.py` that replays it (25 digits, the number of panels recorded with each rectangle, 1024 at the point where the gap is negative), and the separately written `check_transition.py` (30 digits, twice the recorded panels, 20 terms of the dilogarithm). For the stability of §8 it holds the list `transverse-certificate.json` of 56 intervals of $s$ with their phase brackets and numbers of panels, the program `transverse_certificate.py` that generates and replays it in binary64 interval arithmetic (every operation widened outward by one unit in the last place, series with explicit remainders for the elementary functions, 1024 or 4096 panels), and the separately written `check_transverse.py` on mpmath interval arithmetic (30 digits, the same numbers of panels). `numerics/conformal/checks/occupancy_tworing_polar.py` evaluates $F_s'/c_i$ next to the turning latitude with $β$ as the parameter, at 30 digits and in the distance $v$ from the turning latitude, in the manner of `kernel-diagonal.md` §9 for the diagonal.

**The polar orbit, §7.** `formalization/two-ring-polar/polar_two_ring_enclosure.py` works at 128 bits with Arb through python-flint and its rigorous integrator, with the tolerance $2^{-90}$.

- Integrals over $0 < Y < t$ are taken in $Y$, those over $Y > t$ in $x = e^{-Y}$ on $(0, e^{-t})$, where the measure is $\frac{4}{π} \frac{dx}{1 + x^2}$ and $L_t = \ln 2 - \ln(1 + x^2)$. Every integrand is analytic on its piece.
- The dilogarithm is evaluated off its cut $[1, ∞)$; a ball that meets the cut is rejected, and the integrator bisects. Where the argument reaches 1, at $Y = t$, a piece of length $2^{-70}$ is left out on each side and bounded by $\frac{π^2}{6}$ times the density.
- The term of $F_1'$ with the logarithmic singularity is taken in $d = \lvert Y - t \rvert$: $\int_0^t \ln(1 - e^{-4d})\,[h(t - d) - h(t + d)]\,dd - \int_t^∞ \ln(1 - e^{-4d})\,h(t + d)\,dd$ with $h = \frac{2}{π} \operatorname{sech}$. The first integrand is bounded. The piece $0 < d < ε = 2^{-60}$ is left out and bounded by $\frac{4}{π} \frac{ε^2}{2} (\lvert \ln 2ε \rvert + \frac{1}{2})$, from $1 - e^{-4d} ≥ 2d$ and $\lvert h' \rvert ≤ \frac{2}{π}$.
- An integrand that returns a value for a ball on which it is not analytic would give a wrong enclosure with a small radius; the comparison with evaluations in floating point (§11) is the guard against it.

## 11. Validation

Runs of 2026-12-04.

**The whole family.** `numerics/conformal/checks/occupancy_tworing_check.py` writes `occupancy_tworing_check.log`.

| check | result |
|---|---|
| reduced variance of §2 against the kernel quadrature, 10 members at 10°, 30°, 45°, 60°, 82.6°, inside and outside the band | within 9.7e-15 |
| $F_s'$ against central differences of $F_s$, step 1e-4 | within 3.6e-7 |
| outside the band, at $t = β \times (1, 1.02, 1.3, 2, 4)$ for 5°, 30°, 60°, 82.6°, 89° | $F_s'$ negative and below the bound $e^{-4t}(1 - \mathbb{E} \cosh 4T)$ wherever it exceeds 1e-15 in size; at $4β$ for 82.6° and 89°, where both are smaller than that, they differ by rounding, at most 2.4e-18 |
| $F_s(β + 6)$ against $\operatorname{Var}[\ln\cosh T]$; the latter against $\frac{1}{2} \mathrm{Li_2}(\tan^4\frac{ι}{2})$ | within 1.6e-12; 12 decimals |
| stationary points: residual of $F_s'$ at the 30 roots of its scan, at 22 inclinations | at most 7.9e-12, at the maximum for 89.9°; at most 2.2e-13 elsewhere |
| polar orbit | one stationary point on $0 < t < 12$, at 35.903253° |

QUADPACK flagged 1120 of the 228752 integrals of the run as not reaching the requested tolerance 1e-11. Their error estimates are at most 3e-9 next to the turning latitude and 2.3e-5 in the scan for the polar orbit at $t ≈ 9.8$, where $F_s' = 1.2 \times 10^{-3}$; these evaluations enter only through signs.

The ring latitudes agree with values from a fixed-order quadrature to within 0.0011°, the largest difference being at 50° (18.26798° here).

**The phase form and the count up to $ι_+$.** `numerics/conformal/checks/occupancy_tworing_phase_check.py` writes `occupancy_tworing_phase_check.log`; it runs in under 15 s.

| check | result |
|---|---|
| signed logarithmic potential against $p \ln(2s) + \frac{2}{π} \mathrm{Cl_2}(π - 2ω)$, 4 values of $s$, 7 phases | 3.3e-14 |
| $\mathcal{G}_s(ω)$ against $F_s'(t(ω))/p$ of `numerics/conformal/checks/occupancy_tworing.py`, 8 values of $s$ from 0.05 to 0.99, 7 phases | 2.1e-13 |
| $\mathcal{G}_s(10^{-4})$ against $\frac{π s}{2} Λ(s)$; $\mathcal{G}_s(\frac{π}{2} - 10^{-7})$ against $F_s'(β)$ | 1e-8; 2.1e-6, the slope having a square-root approach at the turning latitude |
| five parts of $\mathcal{G}_s'$ summed against a central difference of $\mathcal{G}_s$, $s$ = 0.05, 0.2, 0.5, 0.9 | 4.0e-9 |
| $\mathcal{G}_s'(ω)/ω$ on 40 phases at $s$ = 0.2, 0.25, 0.3, $\frac{1}{3}$ against $\mathcal{B}_1 - \frac{2}{3}$ | at most −0.54, −0.46, −0.37, −0.30; bound −0.45, −0.33, −0.16, −0.024 |
| zonal and hyperbolic parts against $s ω (6s - \frac{4}{π})^{+}$, same points | bound holds |
| sign changes of $\mathcal{G}_s$ on the grid at 11 values of $s ≤ \frac{1}{5}$, among them $s_- \pm 10^{-4}$, and at 9 values from 0.25 to $s_+$ | 0 for $s < s_-$, 1 for $s > s_-$ |
| the zero against the scan of `numerics/conformal/checks/occupancy_tworing.py`; $p\,\mathcal{G}_s'/t'$ against a difference quotient of $F_s'$ | $t$ equal to 1.4e-14; 5 digits |
| phase of the zero and $\mathcal{G}_s'$ there, $s$ = 0.25 to $s_+$ | 1.113 to 1.333; −0.85 to −0.90 |
| $(\mathcal{G}_s(ω) - \mathcal{G}_s(0) - c_0 ω^2)/ω^2$ on 5 × 6 points of each strip of the estimate at the origin | at least 0.23 |
| largest $\mathcal{G}_s'$ on $ω ≥ 1.5$, $s$ = $\frac{1}{3}$ to 0.7 | −2.09; bound −0.025 |
| floating values of $\mathcal{G}_s(ω) - \mathcal{G}_s(0)$ and $\mathcal{G}_s'$ inside the enclosures of `check_certificate.py`, 4 × 5 points | all inside |
| $F_s(0)/\mathcal{V}_s(A_{\mathrm{M}})$ at 10 values of $s$ from 0.0931 to $s_+$ | from 43488 down to 3.12 |

At $s = 0.25$ the zero is at phase 1.113, below $\frac{9}{8}$: the split of the second theorem of §6 at $\frac{9}{8}$ is for $s ≥ \frac{1}{3}$, where the zero is at 1.185 or above.

On 40 phases, the largest $\mathcal{G}_s'(ω)/ω$ is −0.14 at $s$ = 0.4 and +0.13 at 0.5; on 50 values of $s$ from 0.20 to 0.69 it is first positive at $s = 0.46$. Where it is positive, $\mathcal{G}_s'$ changes sign once on the grid, from positive to negative, at $s$ = 0.5, 0.6, 0.65, $s_+$, 0.72, 0.8 and 0.9, and $\mathcal{G}_s$ has two sign changes at 0.72, 0.8 and 0.9. These are observations on a grid.

**The certificate for $\frac{1}{3} ≤ s ≤ s_+$.** Runs of 2026-12-04 with mpmath 1.3.0. `formalization/crossing/result.txt` is the output of `check_certificate.py`.

| | rectangles | generator: tests, smallest lower bound | checker: decided without bisection, smallest lower bound |
|---|---|---|---|
| $\mathcal{G}_s > 0$ on $\frac{1}{4} ≤ ω ≤ \frac{9}{8}$ | 1534 | 3067, 1.86e-5 | 1534, 9.06e-4 |
| $-\mathcal{G}_s' > 0$ on $\frac{9}{8} ≤ ω ≤ \frac{3}{2}$ | 38 | 75, 1.13e-2 | 38, 3.33e-2 |

The generator, run again in full, reproduces the recorded partition and bounds exactly (24 s). The checker confirms exact coverage of both domains and the sign on every recorded rectangle (27 s); its bounds are larger because of the finer panels. It also reproduces $\frac{2}{3} - \mathcal{B}_1(\frac{1}{3}) ≥ \frac{5757}{246400}$, the four values of $c_0$, the four lower bounds of $\mathcal{G}_s(0)$, the brackets $\mathcal{G}_{0.09}(0) < 0 < \mathcal{G}_{0.1}(0)$ and $\mathcal{G}_{0.69}(0) > 0 > \mathcal{G}_{0.695}(0)$, the bound $-\frac{73004}{2925615}$ and the comparison at $s = \frac{2}{5}$. What is trusted is the interval arithmetic of mpmath and the two programs; the estimates at the two ends and the difference form are proved in §6 and only their arithmetic is repeated by machine.

**The certificate for $\frac{69}{100} ≤ s ≤ 1$.** Runs of 2026-12-04 with mpmath 1.3.0. `formalization/crossing/result_supercritical.txt` is the output of `check_supercritical.py`.

| region | rectangles | statement | replay: smallest lower bound | checker: smallest lower bound |
|---|---|---|---|---|
| $0 ≤ ω ≤ \frac{3}{4}$ | 142 | $\mathcal{G}_s'/ω > 0$ | 4.36e-5 | 1.41e-2 |
| $ω = \frac{3}{4}$ | 26 | $\mathcal{G}_s > 0$ | 4.33e-3 | 2.44e-2 |
| $\frac{3}{4} ≤ ω ≤ 1$ | 1129 | $\mathcal{G}_s > 0$ | 2.84e-5 | 1.92e-2 |
| $1 ≤ ω ≤ \frac{5}{4}$ | 326 | $\mathcal{G}_s > 0$ on 284, $\mathcal{G}_s' < 0$ on 42 | 4.40e-5 | 2.13e-2, 1.62e-2 |
| $\frac{5}{4} ≤ ω ≤ \frac{3}{2}$ | 88 | $\mathcal{G}_s > 0$ on 25, $\mathcal{G}_s' < 0$ on 63 | 1.63e-4 | 3.51e-2, 2.09e-2 |
| $ω = 1$ | 27 | $\mathcal{G}_s > 0$ | 9.54e-4 | 5.66e-2 |

The replay recomputes every enclosure and passes on all 1738 rectangles (29 s); the two regions at a fixed phase repeat parts of the others. The checker confirms exact coverage of each region and the tagged statement on every rectangle without bisection (45 s); its bounds are larger mainly because $M(s)$ is enclosed more tightly. Both reproduce the bound $-\frac{78968}{814275}$ from its four terms. In `numerics/conformal/checks/occupancy_tworing_phase_check.py`, floating values of $\mathcal{G}_s$, $\mathcal{G}_s'$ and $\mathcal{G}_s'/ω$ at 3 × 5 points lie inside the enclosures of the checker; at $s$ = 0.7, 0.72, 0.8, 0.9, 0.95, 0.99, 0.999 the smallest $\mathcal{G}_s'/ω$ on 30 phases up to $\frac{3}{4}$ is between +0.23 and +0.95, $\mathcal{G}_s(\frac{3}{4})$ between 0.082 and 0.131, the first zero at phases 0.128 to 0.627 with $\mathcal{G}_s' > 0$ and the second at 1.336 to 1.566 with $\mathcal{G}_s' < 0$, both in agreement with the scan of `numerics/conformal/checks/occupancy_tworing.py`; and the largest $\mathcal{G}_s'$ found on $ω ≥ 1.5$ is −1.60 against the bound −0.097. The trust is as for the first certificate.

**The certificate for the transition.** Runs of 2026-12-05 with mpmath 1.3.0. `formalization/crossing/result_transition.txt` is the output of `check_transition.py`.

| region | rectangles | replay: smallest lower bound of $\hat{F} - \mathcal{V}_s(A_{\mathrm{M}})$ | checker: smallest lower bound |
|---|---|---|---|
| $\frac{2}{5} ≤ s ≤ \frac{139}{200}$, $ω = 0$ | 3 | 1.58e-4 | 1.94e-3 |
| $\frac{69}{100} ≤ s ≤ \frac{163}{200}$, $0 ≤ ω ≤ \frac{3}{4}$ | 213 | 2.58e-7 | 1.02e-3 |

At $(\frac{83}{100}, \frac{267}{500})$ the replay bounds the gap above by −1.12e-4 and the checker encloses it in [−5.74e-4, −2.24e-4]; the floating value is −4.03e-4. The replay passes in 15 s and the checker, with exact coverage and no bisection, in 48 s. Both reproduce the arithmetic of the estimate: $\frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}}) > 0.3101369956$ and $\partial_s \hat{F} < 0.2976993865$ at $s = \frac{163}{200}$. The trust is as for the two certificates of §6.

`numerics/conformal/checks/occupancy_tworing_phase_check.py` adds:

| check | result |
|---|---|
| floating $\hat{F} - \mathcal{V}_s(A_{\mathrm{M}})$ between the lower and upper bounds of the checker, 4 × 4 points | all |
| gap of the square on 60 values of $s$ in $[\frac{2}{5}, s_+]$ | at least 0.0284 |
| gap of the minimum at $s$ = 0.7, 0.75, 0.8, 0.815, 0.82, 0.83, 0.9, 0.99 | 0.0279, 0.0213, 0.0098, 0.0051, 0.0034, −0.0004, −0.0423, −0.3045 |
| zero of the gap | $s = 0.8289730342$, $ι = 55.99338787°$, phase 0.5326, rings at 24.891443°, variance 0.040768944 |
| $\frac{d}{ds}$ of the gap at $s$ = 0.815, 0.83, 0.9, 0.95, 0.99, 0.999 | −0.339, −0.395, −0.897, −2.21, −12.0, −81.0; bound −0.01 |
| $\partial_s \hat{F}$ at fixed phase against the derivative along the branch, same $s$ | equal to five decimals, between −0.043 and −0.028; bound 0.27 to 0.30 |
| parts of $\partial_s \hat{F}$ at $s = 0.83$: variance, ring, across | +0.0047, −0.1032, +0.0666; bounds 0.1733, 0, 0.1205 |
| $\frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}})$ by differences against its formula | five decimals |

The estimate is far from sharp: the proved bound on the derivative of the gap is −0.01 where the computed derivative is −0.34 or below.

**The certificate for the stability of the minima.** Runs of 2026-12-05. `formalization/crossing/result_transverse.txt` is the output of `check_transverse.py`.

| | replay, binary64 intervals | checker, mpmath intervals |
|---|---|---|
| intervals of $s$ tiling $[\frac{69}{100}, 1]$ | 56 | 56 |
| $\mathcal{G}_s(ω_l) < 0$, largest upper bound | on 55 | −5.15e-5 |
| $\mathcal{G}_s(ω_r) > 0$, smallest lower bound | 3.71e-5 | 4.26e-5 |
| $\mathfrak{D}^\ast$, smallest lower bound | 4.478042444e-4 | 4.4780424444e-4 |
| bound of the smaller tilt eigenvalue | 2.0776476951e-4 | 2.0776476951e-4 |
| time | 5 s | 116 s |

The two programs share the formulas and the panels and differ in the arithmetic and in the code; their bounds agree to nine digits. The replay relies on IEEE 754 binary64 with rounding to nearest and on NumPy; the checker on the interval arithmetic of mpmath. The bound of the tilt eigenvalue is not printed by the replay program and was computed from its function `tilt_entries`.

`numerics/conformal/checks/occupancy_tworing_stability_check.py` writes `occupancy_tworing_stability_check.log`:

| check | result |
|---|---|
| $4\ell = p\,\mathcal{G}_s'/t'$ at the minimum against a difference quotient of $F_s'$, $s$ = 0.7, 0.8, 0.9, 0.99 | seven decimals |
| eigenvalues at 13 members of the branch from $s = 0.6944$ to 1 | 7 positive of 8 at each; $\ell$ from 8e-6 to 0.0608; $\ell + \frac{1}{2} C$ from 0.339 to 0.260; $\frac{1}{2} a$ from 0.161 to 0.033; smaller tilt eigenvalue from 0.0589 to 0.0042 |
| $\mathfrak{D}$ at the same members | from 0.207 down to 0.0082 at the polar orbit |
| floating values of $4\ell + C - S$, $a + b$, $Q$ inside the enclosures of the checker, $s$ = $\frac{7}{10}$, $\frac{4}{5}$, $\frac{9}{10}$, 1 | all inside |

**Outside the band and near-polar orbits.** `numerics/conformal/checks/occupancy_tworing_polar_check.py` writes `occupancy_tworing_polar_check.log`.

| check | result |
|---|---|
| gap $F_s(t) - \mathcal{V}_s(A_{\mathrm{M}})$ against 40 terms of its series, at 20°, 45°, 60°, 82.6° | relative difference at most 1.7e-11 at $t = β + 0.2$ and $β + 1$; 1.6e-3 to 3.1e-3 at $t = β$, where the series converges slowly |
| coefficients $\mathbb{E} \cosh(4nT) + (-1)^n$, $n ≤ 40$ | positive, smallest 0.564 (20°, $n = 1$) |
| gap at $β + 3$ over its leading term | 1.000001 to 1.000003 |
| $\mathcal{V}_s(A_{\mathrm{M}}) / (s^4/32)$ at $s$ = 0.05, 0.02, 0.01; monotonicity on 100 values of $s$ | 1.0025, 1.0004, 1.0001; increasing |
| $F_s'/c_i$ at 30 digits against the phase quadrature of `numerics/conformal/checks/occupancy_tworing.py`, at 60°, 85°, 89° and $δ$ = 0, 0.01, 0.1 | differences at most 2.3e-10 |

| β | 3 | 5 | 10 | 20 | 50 | 100 | 1000 | 10000 |
|---|---|---|---|---|---|---|---|---|
| zonal part over $8\sqrt{a}$, at $a = a_\ast$ | 0.570 | 0.726 | 0.862 | 0.931 | 0.972 | 0.986 | 0.99861 | 0.99986 |
| ring part minus $-2π(\sqrt{2} - 1)$, at $a = 0$ | 2.8e-3 | 5.5e-5 | 2.5e-9 | 1e-15 | 1e-15 | 1e-15 | 1e-15 | 1e-15 |
| same, at $a = a_\ast$ | 1.64 | 1.24 | 0.795 | 0.487 | 0.242 | 0.139 | 0.0199 | 0.0026 |
| $β^2 (β - t)$ at the stationary point | 0.064653 | 0.068429 | 0.075544 | 0.083843 | 0.093030 | 0.097857 | 0.104521 | 0.105654 |
| $(a_\ast - β^2 (β - t))\,β / \ln β$ | 0.112 | 0.116 | 0.132 | 0.147 | 0.164 | 0.173 | 0.190 | 0.197 |

The roots have residuals below 1e-21 in $F_s'/c_i$, and the derivative of $F_s'/c_i$ with respect to $t$ is negative at each, as at a maximum. As for the diagonal, the approach to $a_\ast$ is slow, with a difference of the order of $\ln β / β$; no second-order term is claimed. At 60°, 82.6°, 85°, 89° and 89.9° the largest stationary $t$ of the scan of `numerics/conformal/checks/occupancy_tworing.py` gives the same $β^2 (β - t)$ as the 30-digit evaluation to eight digits.

**The polar orbit, §7.** Runs of 2026-12-10. `formalization/two-ring-polar/polar_two_ring_enclosure.py`, run as `uv run --locked python -I polar_two_ring_enclosure.py` with python-flint 0.9.0, ends with `PASS` in under one second; its output is `polar_two_ring_enclosure.log`. `numerics/conformal/checks/occupancy_tworing_polar_orbit_check.py`, written separately, evaluates the formulas of §7 with mpmath 1.3.0 at 40 digits by tanh-sinh quadrature on the pieces $(0, t)$, $(t, t + 1)$, $(t + 1, 60)$ and writes `occupancy_tworing_polar_orbit_check.log`.

| quantity | enclosure | 40 digits, separately coded |
|---|---|---|
| $F_1'$ at 35.9032529° | $-2.30205953643 \times 10^{-10} \pm 4.8 \times 10^{-22}$ | $-2.30205953642524 \times 10^{-10}$; by a central difference of $F_1$ with the step $10^{-12}$, $-2.30205953643 \times 10^{-10}$ |
| $F_1'$ at 35.9032530° | $+2.94087116189 \times 10^{-10} \pm 1.5 \times 10^{-22}$ | $+2.94087116189145 \times 10^{-10}$ |
| $F_1$ at the middle | $0.033907947486996119535 \pm 5.6 \times 10^{-22}$ | 0.03390794748699611953548613 |
| the minimum | between 0.0339079474869961064 and 0.0339079474869961196 | 0.03390794748699611953338975, at the latitude 35.9032529439079° |

The enclosure rests on one program in ball arithmetic; the second column is floating point and enters no proof. At the ordinates 0.5, 0.6721896 and 0.9 the variance of the second column agrees to $2.7 \times 10^{-14}$ with the binary64 evaluator `numerics/minimizer_identity/polar/polar_variance.py`, which treats the four cone points separately.

## 12. Scope and open items

All statements concern the two-ring family of p2 configurations under $μ_i$. Proved: the closed form of the variance on the whole family with its first variation, its strict decrease outside the band, its limit, the variance of Mercator, the series and complete monotonicity of the gap outside the band, the formula for the infimum over the family, the lower bounds on the number of stationary points, the existence and position of a maximum next to the turning latitude for near-polar orbits, the phase form of the slope, the exact number of stationary points for $s ≤ \frac{1}{3}$, the reduction of the number for larger $s$ to sign conditions on rectangles together with the estimates at the two ends of the phase interval, the non-attainment of the infimum of the family for $s ≤ \frac{2}{5}$ (using the count beyond $\frac{1}{3}$), and the strict decrease of the gap between the minimum and the Mercator limit for $s ≥ \frac{163}{200}$. Resting on interval arithmetic: the number of stationary points for $s > \frac{1}{3}$, their nondegeneracy, and the smoothness of the two branches; the existence and uniqueness of the inclination $ι_{\mathrm{a}}$ from which the infimum of the family is attained, with its bracket; the positivity of the Hessian of the branch of minima in all directions, modulo rotation, with the lower bound of its tilt eigenvalues. Numerical: all tabulated constants; the positions of the two branches, their variances and eigenvalues, and the polar limit (`numerics/conformal/checks/occupancy_tworing_check.log`); the digits of $ι_{\mathrm{a}}$ beyond its bracket (§11). §9 tabulates the two branches.

**Coverage.** The questions asked of each family in the notes, and where this note answers them.

| question | what this note establishes | status |
|---|---|---|
| the variance | a closed real form for every ring ordinate $t ≥ 0$ (§2) | proved |
| attainment within the family | the infimum is the smaller of the Mercator limit and the minimum inside the band (§3); it is attained from $ι_{\mathrm{a}}$ on, between 54.58° and 56.10°, and not below (§7) | the formula proved; $ι_{\mathrm{a}}$ and its bracket computer-assisted |
| stationary points of the family | counted exactly at every inclination, all nondegenerate in the family, on two smooth branches (§6) | by hand for $s ≤ \frac{1}{3}$, computer-assisted beyond |
| stationarity among all p2 configurations | for the minimum, contained in the theorem of §8 | computer-assisted |
| stability in all directions | the minimum is a nondegenerate strict local minimum modulo rotation at every inclination above $ι_+$ (§8); the eigenvalues along the branch of maxima (`numerics/conformal/checks/occupancy_tworing_check.log`, part 5) | computer-assisted; the maxima numerical |
| comparison with Mercator and the other families | with Mercator through the infimum of the family (§3, §7), the inclination of equality 55.9934° (§11); with the two other families in `equatorial-pair-family.md` and `pole-triangle-family.md` | $ι_{\mathrm{a}}$ computer-assisted; its digits numerical |
| optimality among all p2 configurations | not shown for any member at any inclination | not addressed |

Not addressed:

- A check of the interval enclosures by a proof assistant.
- An enclosure of the ring latitude of the branch of minima below the polar orbit, and a second program for the enclosure of §7 at the polar orbit; a second-order term in the approach of the branch of maxima to the turning latitude.
- Whether further stationary configurations leave the branch of maxima where its eigenvalues change sign.
- Configurations outside the family, with or without coincident cone points, and the attainment of the infimum of the variance over all p2 configurations: `closure.md`, `classification.md`, `mercator-limit.md` and `first-attainment.md`.
- The assumptions of the occupancy measure are inherited: an ideal circular orbit, and no bound on the difference between a finite track and $μ_i$.
