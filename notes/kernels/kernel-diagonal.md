# The diagonal of the occupancy-weighted kernel as a function of latitude

Companion note to `report.md`, 2026-12-04. It continues `occupancy-covariance-kernel.md`, which reduces the covariance kernel $K_μ(a, b)$ of the spherical Green's function under an axisymmetric measure to one dimension. This note studies the diagonal $K_{μ_i}(a, a)$ under the occupancy measure of a circular orbit: the self-term of one cone point, as a function of the latitude of the cone point and of the inclination. It classifies the stationary latitudes and the extremes of the diagonal completely. The diagonal is one part of the configuration variance; pair terms are treated in `occupancy-covariance-kernel.md` and configurations in `configuration-theory.md`, and nothing here ranks a configuration.

## Result

Let $D_i(y) = K_{μ_i}(a, a)$ for a cone point with $a·z = y$, under the occupancy measure of a circular orbit of effective inclination $ι = \min(i, 180° - i)$, with $s = \sin ι$ and $β = \operatorname{artanh} s$ the Mercator ordinate of the turning latitude.

- At the poles $D_i(\pm 1) = 2\,\mathrm{Li_2}(\tan^2\frac{ι}{2})$, strictly increasing and convex in $ι$ (§2).
- Beyond the turning latitude, the highest latitude the track reaches ($\lvert φ \rvert = ι$), the diagonal decreases strictly toward the pole (§3). At the turning latitude it is continuously differentiable with a negative slope toward the pole, and its second derivative does not exist (§4).
- At the equator its curvature is $-2 + \frac{4}{π s}\big[2 \ln(4s) - \mathbb{E} \ln(1 + \lvert x \rvert)\big]$, which changes sign once, at $ι_\ast ≈ 21.79°$: the equator is a local maximum of the diagonal below $ι_\ast$ and a local minimum above, where two local maxima leave it at latitudes $\pm 6.63°\,\sqrt{(ι - ι_\ast)/1°}$ to leading order (§5).
- For near-polar orbits a local maximum sits just below the turning latitude, at Mercator distance $π^2/(8 β^2)$ to leading order (§6).
- These are one branch: between the equator and the turning latitude the diagonal has no stationary point for $ι ≤ ι_\ast$ and exactly one, a nondegenerate maximum, for $ι > ι_\ast$, and none beyond the turning latitude, so its minimum over the sphere is $\min\{D_i(0), D_i(1)\}$ (§7).
- The equatorial value decreases strictly with inclination and the polar value increases, and they cross once, at $ι_{\mathrm{g}} ≈ 62.61°$: the minimum of the diagonal is at the poles below $ι_{\mathrm{g}}$ and on the equator above it (§8).

All of these are proved for non-equatorial and non-polar orbits unless a section says otherwise. The numerical values are floating-point evaluations of closed forms, and §10 records the checks.

## 1. Prerequisites

The note uses the following from `occupancy-covariance-kernel.md`, by section of that note, and nothing from its section on pair terms.

- §1, the setting. Unit sphere with the Earth's axis $z$; for a cone point $a$, $L_a(p) = \ln(2 - 2\,p·a)$ and $K_μ(a, b) = \operatorname{Cov}\nolimits_μ[L_a, L_b]$. The configuration variance is $σ_μ(k_A)^2 = \frac{1}{4} \sum_{j,l} α_j α_l\,K_μ(A_j, A_l)$, in which the diagonal entries are the self-terms.
- §2, the occupancy measure $μ_i$. With $x = p·z$: $x = s \sin u$, $u$ uniform, independent of a uniform longitude. The law $ρ_i$ of $x$ has the arcsine density on $(-s, s)$; it is a point mass for an equatorial orbit.
- §4, the kernel. With $y = a·z$, $C_a(x) = 1 - xy + \lvert x - y \rvert$ and $r_a(x) = \sqrt{(1 - x^2)(1 - y^2)} / C_a(x)$,
$$D_i(y) = \operatorname{Var}\nolimits_{ρ_i}[\ln C_a] + 2\,\mathbb{E}_{ρ_i}\big[\mathrm{Li_2}(r_a^2)\big].$$
The first term is the zonal term and the second the azimuthal term.
- §5, the Mercator coordinate. With $T = \operatorname{artanh} x$ and $t = \operatorname{artanh} y$ for a cone point off the poles, $\ln C_a = \lvert T - t \rvert - \ln\cosh T - \ln\cosh t$ and $r_a = e^{-\lvert T - t \rvert}$. The density $h_i$ of $T$ and the function $f_t$ are recalled in §4.
- §8, the poles: $K_{μ_i}(z, z) = 2\,\mathrm{Li_2}(\tan^2\frac{ι}{2})$ for a cone point at a pole.

Capital letters $X$, $T$, $U$ denote the random variables $x$, $\operatorname{artanh} x$, $u$ under $μ_i$.

## 2. The poles

Write $D_i(y) = K_{μ_i}(a, a)$ for a cone point with $a·z = y$, $s = \sin i$, $ι = \min(i, 180° - i)$ for the effective inclination, and

$$q = \tan\frac{ι}{2} = \frac{s}{1 + \sqrt{1 - s^2}}.$$

By `occupancy-covariance-kernel.md` §8, which expands $\ln(1 - s \cos u)$ in the uniform phase,

$$D_i(1) = D_i(-1) = 2\,\mathrm{Li_2}(q^2).$$

The covariance of the two polar terms and the dispersion of Mercator are in the same section of that note.

**Dependence on inclination.** $D_i(1)$ is strictly increasing and strictly convex in $ι$ on $(0°, 90°)$: $\mathrm{Li_2}$ is increasing and convex on $[0, 1]$, and $\tan^2(ι/2)$ is strictly increasing and strictly convex. With $ι$ in radians,

$$D_i(1) = \frac{ι^2}{2} + \frac{11\,ι^4}{96} + O(ι^6),$$

and $D_{90°}(1) = π^2/3$, where the derivative in $ι$ diverges logarithmically because $\mathrm{Li_2}'(w) = -\ln(1 - w)/w$. The value 1 of the area measure is crossed once, at $ι ≈ 67.0614°$: a cone point at a pole contributes less self-term than under the area measure for flatter orbits and more for steeper ones. This is a statement about one diagonal entry; it marks no change in which configuration is optimal.

| ι [°] | 0 | 15 | 30 | 45 | 60 | 75 | 82.6 | 87 | 90 |
|---|---|---|---|---|---|---|---|---|---|
| D_i(1) | 0 | 0.034816 | 0.146257 | 0.359109 | 0.732426 | 1.421137 | 2.038942 | 2.602163 | 3.289868 |

## 3. Outside the band

*Claim.* For $s < y < 1$, $D_i(y)$ is strictly decreasing in $y$; by reflection it is strictly increasing for $-1 < y < -s$.

*Proof.* For $y > s ≥ x$, $C_a = (1 + y)(1 - x)$ and $r_a^2 = \frac{1 - y}{1 + y} \cdot \frac{1 + x}{1 - x}$. The diagonal of the kernel is $D_i(y) = \operatorname{Var}\nolimits_{ρ_i}[\ln C_a] + 2\,\mathbb{E}_{ρ_i}[\mathrm{Li_2}(r_a^2)]$. Here $\ln C_a = \ln(1 + y) + \ln(1 - x)$, whose variance does not depend on $y$. For every $x$ with $\lvert x \rvert ≤ s < 1$ the factor $\frac{1 + x}{1 - x}$ is positive, so $r_a^2$ is strictly decreasing in $y$ with values in $(0, 1)$, and $\mathrm{Li_2}$ is strictly increasing there. The expectation of a family of functions each strictly decreasing in $y$ is strictly decreasing. ∎

Among cone points beyond the turning latitude the self-term is smallest at the pole. For an equatorial orbit the claim covers the whole northern hemisphere, with $D_0(y) = 2\,\mathrm{Li_2}\big(\frac{1 - y}{1 + y}\big)$; for a polar orbit it is empty. It says nothing about $\lvert y \rvert < s$.


## 4. Regularity of the diagonal at the turning latitude

Let the orbit be non-equatorial and non-polar, $0° < ι < 90°$, with $s = \sin ι$, and $β = \operatorname{artanh} s$, the Mercator ordinate of the turning latitude. Write $T = \operatorname{artanh} x$ for the ordinate of the orbit, $t$ for that of the cone point, and $\mathcal{D}_i(t) = D_i(\tanh t)$. By §1, up to a constant inside the variance,

$$\mathcal{D}_i(t) = V_i(t) + W_i(t), \qquad V_i(t) = \operatorname{Var}[f_t(T)], \quad f_t(T) = \lvert T - t \rvert - \ln\cosh T, \qquad W_i(t) = 2\,\mathbb{E}\big[\mathrm{Li_2}(e^{-2\lvert T - t \rvert})\big].$$

$T$ has the density

$$h_i(T) = \frac{\operatorname{sech}^2 T}{π \sqrt{s^2 - \tanh^2 T}} \ \text{ on } \lvert T \rvert < β, \qquad h_i(β - v) = c_i\,v^{-1/2}\big(1 + O(v)\big), \quad c_i = \frac{\sqrt{1 - s^2}}{π \sqrt{2s}},$$

since $s^2 - \tanh^2(β - v)$ is analytic in $v$ with the simple zero $2s(1 - s^2)\,v$. Write $\ell(r) = \ln(1 - e^{-2r})$ for $r > 0$; $\ell(r) = \ln(2r) + λ(r)$ with $λ$ smooth and $λ(0) = 0$.

**First derivative.** *Claim.* $\mathcal{D}_i$ is continuously differentiable on $\mathbb{R}$, with

$$V_i'(t) = 2 \operatorname{Cov}\big[f_t(T), \operatorname{sgn}(t - T)\big], \qquad W_i'(t) = 4\,\mathbb{E}\big[\operatorname{sgn}(t - T)\,\ell(\lvert T - t \rvert)\big].$$

*Proof.* $f_t(T)$ is Lipschitz in $t$, bounded on the support, and differentiable in $t$ with derivative $\operatorname{sgn}(t - T)$ except at $T = t$, a null set. Dominated convergence gives $\frac{d}{dt}\mathbb{E}[f_t] = \mathbb{E}[\operatorname{sgn}(t - T)]$ and $\frac{d}{dt}\mathbb{E}[f_t^2] = 2\,\mathbb{E}[f_t \operatorname{sgn}(t - T)]$, both continuous in $t$ because the law of $T$ has no atom. For $W_i$, $g(r) = \mathrm{Li_2}(e^{-2\lvert r \rvert})$ is absolutely continuous with $g'(r) = 2 \operatorname{sgn}(r)\,\ell(\lvert r \rvert)$, which has a logarithmic singularity at 0 and decays exponentially, so $g' ∈ L^p(\mathbb{R})$ for every $p < \infty$; and $h_i ∈ L^{p'}(\mathbb{R})$ for every $p' < 2$. With $p = 3$, $p' = \frac{3}{2}$, the convolution $Φ(t) = 2 \int g'(t - T)\,h_i(T)\,dT$ is bounded and uniformly continuous. Fubini's theorem gives $W_i(t_2) - W_i(t_1) = \int_{t_1}^{t_2} Φ$, hence $W_i' = Φ$. ∎

**Slope at the turning latitude.** At $t = β$ the sign is 1 almost surely, so $V_i'(β) = 0$ and

$$\mathcal{D}_i'(β) = 4 \int_{-β}^{β} \ln\big(1 - e^{-2(β - T)}\big)\,h_i(T)\,dT < 0.$$

The turning latitudes are not stationary points of the diagonal; by evenness $\mathcal{D}_i'(-β) > 0$.

**Outside.** *Claim.* For $δ \downarrow 0$, $\mathcal{D}_i''(β + δ) = 4π c_i\,δ^{-1/2} + O(1)$ and $\mathcal{D}_i'(β + δ) = \mathcal{D}_i'(β) + 8π c_i \sqrt{δ} + O(δ)$.

*Proof.* For $t > β$, $V_i$ is constant (§3) and $W_i$ is smooth, with $W_i''(β + δ) = 8 \int h_i(T)\,\big(e^{2(β + δ - T)} - 1\big)^{-1} dT$. Put $T = β - v$ and fix $v_0 > 0$ small. On $v > v_0$ the integrand is bounded by a multiple of $h_i$, which is integrable. On $v < v_0$ use $(e^{2r} - 1)^{-1} = \frac{1}{2r} + O(1)$ and $h_i(β - v) = c_i v^{-1/2} + O(v^{1/2})$: the cross terms are bounded uniformly in $δ$, and the leading term is $4 c_i \int_0^{v_0} \frac{v^{-1/2}}{v + δ}\,dv = 4 c_i \big(π δ^{-1/2} - \int_{v_0}^{\infty} \frac{v^{-1/2}}{v + δ}\,dv\big) = 4π c_i\,δ^{-1/2} + O(1)$. Integrating over $(0, δ)$, with $W_i'$ continuous at $β$, gives the second statement. ∎

**Inside.** *Claim.* For $δ \downarrow 0$, $\mathcal{D}_i'(β - δ) = \mathcal{D}_i'(β) + 16 c_i \sqrt{δ}\,\ln(1/δ) + O(\sqrt{δ})$.

*Proof.* With $T = β - v$, $t - T = v - δ$, and

$$W_i'(β - δ) - W_i'(β) = 4 \int_0^{2β} \big[\operatorname{sgn}(v - δ)\,\ell(\lvert v - δ \rvert) - \ell(v)\big]\,h_i(β - v)\,dv.$$

On $v > v_0$ the bracket is $O(δ)$, because $\ell'$ is bounded away from 0, and the contribution is $O(δ)$. On $v < v_0$ split $h_i = c_i v^{-1/2} + h_1$ with $\lvert h_1 \rvert ≤ C v^{1/2}$, and $\ell = \ln(2r) + λ$.

- Leading term. With $v = δ w$,
$$4 c_i \sqrt{δ} \int_0^{v_0/δ} w^{-1/2} \Big[\big(\operatorname{sgn}(w - 1) - 1\big) \ln(2δ) + \operatorname{sgn}(w - 1) \ln\lvert w - 1 \rvert - \ln w\Big]\,dw.$$
The first part is $-2 \ln(2δ) \int_0^1 w^{-1/2}\,dw = -4 \ln(2δ)$. The second has integrable singularities at 0 and 1 and is $O(w^{-3/2})$ at infinity, so its integral is bounded uniformly in $δ$. The term equals $16 c_i \sqrt{δ} \ln(1/δ) + O(\sqrt{δ})$.
- $λ$ with $c_i v^{-1/2}$. $λ$ is Lipschitz with $λ(0) = 0$, so the bracket is $O(δ)$ for all $v$, and the contribution is $O(δ)$.
- $h_1$. For $v < 2δ$, $\lvert h_1 \rvert ≤ C \sqrt{δ}$ and $\int_0^{2δ} \big(\lvert \ell(\lvert v - δ \rvert) \rvert + \lvert \ell(v) \rvert\big)\,dv = O(δ \ln(1/δ))$. For $v > 2δ$, $\lvert \ell(v - δ) - \ell(v) \rvert ≤ C δ / v$ and $\int v^{1/2}\,δ / v\,dv = O(δ)$.

For the zonal part, $\operatorname{sgn}(t - T) = 1 - 2 \cdot \mathbf{1}_{T > t}$, so $\lvert V_i'(β - δ) \rvert ≤ 8 \sup \lvert f_t \rvert\,\mathbb{P}(T > β - δ) = O(\sqrt{δ})$, and $V_i'(β) = 0$. ∎

**Consequences.**

- $\mathcal{D}_i'$ has a cusp at $β$, a strict local minimum of the slope: both one-sided increments are positive, of order $\sqrt{δ}$ outside and $\sqrt{δ} \ln(1/δ)$ inside. The difference quotient of $\mathcal{D}_i'$ tends to $+\infty$ from outside and to $-\infty$ from inside, so $\mathcal{D}_i$ is not twice differentiable at $β$, and $\mathcal{D}_i'$ is not Hölder continuous of exponent $\frac{1}{2}$ there.
- $\mathcal{D}_i'$ is Hölder continuous of every exponent $α < \frac{1}{2}$ on $\mathbb{R}$. For $W_i'$: the translate of $g'$ satisfies $\lVert g'(\cdot + ε) - g' \rVert_{L^p} ≤ C ε^{1/p} \ln(1/ε)$ for small $ε$, the part $\lvert r \rvert < 2ε$ contributing $ε \ln^p(1/ε)$ to the $p$-th power of the norm and the part $\lvert r \rvert > 2ε$, where $\lvert g'' \rvert ≤ C / \lvert r \rvert$ near 0, contributing $O(ε)$. Hölder's inequality with $h_i ∈ L^{p'}$ and $2 < p < 1/α$ gives $\lvert W_i'(t + ε) - W_i'(t) \rvert ≤ C ε^{α}$. For $V_i'$: $f_t$ is Lipschitz in $t$ and the distribution function of $T$ is Hölder of exponent $\frac{1}{2}$, so $V_i'$ is Hölder of exponent $\frac{1}{2}$.
- The statements hold in the coordinate $y = \tanh t$ and in latitude, which are smooth changes of variable at a finite $β$. The equatorial orbit, where $β = 0$ and the law of $T$ is a point mass, and the polar orbit, where $β = \infty$, are outside this analysis.
- All of this concerns the diagonal. The regularity of the pair terms and of $σ_{μ_i}(k_A)$ as a function of the configuration is not established here.

## 5. Curvature at the equator and the stationary points born there

Notation and assumptions as in §4: a non-equatorial and non-polar orbit, $X = s \sin U$, $T = \operatorname{artanh} X$ with density $h_i$, and $g(r) = \mathrm{Li_2}(e^{-2\lvert r \rvert})$, so that $W_i = 2\,g * h_i$. On $r > 0$,

$$g' = 2 \ln(1 - e^{-2r}), \quad g'' = 2(\coth r - 1), \quad g''' = -2 \operatorname{csch}^2 r, \quad g'''' = 4 \coth r \operatorname{csch}^2 r.$$

Put

$$h_0 = h_i(0) = \frac{1}{π s}, \qquad h_2 = h_i''(0) = h_0\,(s^{-2} - 2), \qquad M(s) = \mathbb{E} \ln(1 + \lvert X \rvert) = \frac{2}{π} \int_0^{π/2} \ln(1 + s \sin u)\,du.$$

$\mathcal{D}_i$ is even, so the equator $t = 0$ is a stationary point at every inclination. Write $κ(ι) = \mathcal{D}_i''(0)$ and $γ(ι) = \mathcal{D}_i''''(0)$.

**Smoothness near the equator.** $h_i$ is analytic on $\lvert T \rvert < β$. Fix a smooth cutoff $χ$ equal to 1 near 0 and supported inside $(-β, β)$. Then $g * (χ h_i)$ is smooth because $g$ is integrable and $χ h_i$ is smooth, and $g * ((1 - χ) h_i)$ is smooth near $t = 0$ because $g$ is smooth away from 0; written in the phase $U$, the second integral has no moving endpoint, so both are smooth jointly in $(ι, t)$. The zonal part is smooth near 0 after splitting its integrals at $T = t$. Derivatives may be moved onto $χ h_i$, never onto the kernel under the integral sign.

**Curvature.** *Claim.*

$$κ(ι) = V_i''(0) + W_i''(0), \qquad V_i''(0) = 2 - 4 h_0 M(s) > 0, \qquad W_i''(0) = 8 h_0 \ln(4s) - 4 < 0,$$

$$κ(ι) = -2 + 4 h_0 \big[2 \ln(4s) - M(s)\big].$$

*Proof.* Zonal part. Let $m(t) = \mathbb{E} \operatorname{sgn}(t - T)$ and $A(t) = -\ln\cosh t - \mathbb{E} f_t(T)$. Writing $\mathbb{E}[f_t \operatorname{sgn}(t - T)]$ as the integral over $T < t$ minus the integral over $T > t$ and differentiating, with $f_t(t) = -\ln\cosh t$ and $m' = 2 h_i$, the formula of §4 gives for $\lvert t \rvert < β$

$$V_i''(t) = 2\big(1 - m(t)^2\big) + 4 h_i(t)\,A(t).$$

At $t = 0$, $m = 0$ and $f_0(T) = \lvert T \rvert - \ln\cosh T = \ln(1 + \lvert X \rvert)$, so $A(0) = -M$. Since $M ≤ \mathbb{E} \lvert X \rvert = 2s/π$, $4 h_0 M ≤ 8/π^2 < 2$.

Azimuthal part. Split $h_i = h_0 \mathbf{1}_{[-β, β]} + (h_i - h_0)$. The constant part contributes $2 h_0\,\frac{d^2}{dt^2} \int_{-β}^{β} g(t - T)\,dT = 4 h_0\,g'(β)$ at $t = 0$. The remainder vanishes to second order at 0, which makes $g''$ integrable against it, and contributes $2 \int g''(T)\,(h_i(T) - h_0)\,dT$:

$$W_i''(0) = 8 h_0 \ln(1 - e^{-2β}) + 16 \int_0^{β} \frac{h_i(T) - h_0}{e^{2T} - 1}\,dT.$$

With $T = \operatorname{artanh}(s \sin u)$: $h_i\,dT = du/π$, $(e^{2T} - 1)^{-1} = (1 - X)/(2X)$, $dT = s \cos u\,du / (1 - X^2)$ and $1 - e^{-2β} = 2s/(1 + s)$, so

$$W_i''(0) = 8 h_0 \ln\frac{2s}{1 + s} + \frac{8}{π} \int_0^{π/2} \left[\frac{1 - \cos u}{s \sin u} - 1 + \frac{\cos u}{1 + s \sin u}\right] du = 8 h_0 \ln\frac{2s}{1 + s} + 8 h_0 \ln 2 - 4 + 8 h_0 \ln(1 + s),$$

using $\int_0^{π/2} \frac{1 - \cos u}{\sin u}\,du = \ln 2$ and $\int_0^{π/2} \frac{\cos u}{1 + s \sin u}\,du = \frac{\ln(1 + s)}{s}$. The maximum of $\ln(4s)/s$ is $4/e$, so $8 h_0 \ln(4s) ≤ 32/(π e) < 4$. ∎

The zonal term makes the equator a minimum and the azimuthal term makes it a maximum; the sign of $κ$ is decided between them.

**Critical inclination.** *Claim.* There is exactly one inclination $ι_\ast$ with $κ(ι_\ast) = 0$; $κ < 0$ below it and $κ > 0$ above it, $\sin ι_\ast < \frac{1}{2}$, and $κ'(ι_\ast) > 0$.

*Proof.* $κ = 4 h_0\,Ψ(s)$ with $Ψ(s) = 2 \ln(4s) - M(s) - \frac{π s}{2}$. Differentiating under the integral, $Ψ''(s) = -\frac{2}{s^2} + \frac{2}{π} \int_0^{π/2} \frac{\sin^2 u}{(1 + s \sin u)^2}\,du < -\frac{2}{s^2} + 1 < 0$ on $(0, 1]$, so $Ψ$ is strictly concave. $Ψ(0^+) = -\infty$, and $M(s) ≤ 2s/π$ gives $Ψ(\frac{1}{2}) ≥ 2 \ln 2 - \frac{1}{π} - \frac{π}{4} > 0$ and $Ψ(1) ≥ 2 \ln 4 - \frac{2}{π} - \frac{π}{2} > 0$. A strictly concave function that is negative near 0 and positive at $\frac{1}{2}$ and at 1 has exactly one zero $s_\ast$ in $(0, 1]$, it lies in $(0, \frac{1}{2})$, and the chord to $s = 1$ gives $Ψ'(s_\ast) ≥ Ψ(1)/(1 - s_\ast) > 0$. Then $κ'(ι_\ast) = 4 h_0\,Ψ'(s_\ast) \cos ι_\ast > 0$. ∎

**Fourth derivative.** *Claim.*

$$V_i''''(0) = -24 h_0^2 - 4 h_0 - 4 h_2 M(s), \qquad W_i''''(0) = 8 h_2 \big[\ln(4s) - 2\big],$$

$$γ(ι) = -24 h_0^2 - 4 h_0 + 4 h_2 \big[2 \ln(4s) - M(s) - 4\big].$$

*Proof.* Zonal part. Differentiate $V_i'' = 2(1 - m^2) + 4 h_i A$ twice, with $m(0) = 0$, $m'(0) = 2 h_0$, $h_i'(0) = A'(0) = 0$ and $A''(0) = -1 - 2 h_0$: $V_i''''(0) = -4 m'(0)^2 + 4\big(h_2 A(0) + h_0 A''(0)\big)$.

Azimuthal part. Split $h_i = P\,\mathbf{1}_{[-β, β]} + R$ with $P(T) = h_0 + \frac{h_2}{2} T^2$; $R$ is even and $O(T^4)$ at 0. For the polynomial part, four integrations by parts in $\int_{-β}^{β} g(t - T) P(T)\,dT$ leave only boundary terms at $T = \pm β$, because $P''' = 0$. For $R$, the derivatives pass to $g$ because $R^{(k)} g^{(3-k)} \to 0$ at 0 for $k = 0, \ldots, 3$. Together,

$$\tfrac{1}{4} W_i''''(0) = h_0\,g'''(β) + \frac{h_2}{2} \big[β^2 g'''(β) - 2β\,g''(β) + 2 g'(β)\big] + \int_0^{β} g''''(T)\,R(T)\,dT.$$

Since $\int_ε^{β} g'''' P = \big[g''' P - g'' P' + g' P''\big]_ε^{β}$, the right-hand side is the limit as $ε \downarrow 0$ of $I(ε) + C(ε)$, where $C(ε) = h_0\,g'''(ε) + \frac{h_2}{2}\big[ε^2 g'''(ε) - 2ε\,g''(ε) + 2 g'(ε)\big]$ and, with $\coth T = 1/X$, $\operatorname{csch}^2 T = (1 - X^2)/X^2$ and $\sin u_ε = \tanh ε / s$,

$$I(ε) = \int_ε^{β} g''''\,h_i\,dT = \frac{4}{π s^3} \int_{u_ε}^{π/2} \big(\csc^3 u - s^2 \csc u\big)\,du = \frac{2}{π s^3} \cot u_ε \csc u_ε - 2 h_2 \ln\tan\frac{u_ε}{2}.$$

Expanding, $I = \frac{2 h_0}{ε^2} - 2 h_2 \ln ε + \frac{4 h_0}{3} - \frac{h_0}{s^2} + 2 h_2 \ln(2s) + o(1)$ and $C = -\frac{2 h_0}{ε^2} + 2 h_2 \ln ε + \frac{2 h_0}{3} - 3 h_2 + 2 h_2 \ln 2 + o(1)$. The sum is $2 h_0 - h_0 s^{-2} - 3 h_2 + 2 h_2 \ln(4s) = 2 h_2 [\ln(4s) - 2]$. ∎

*Corollary.* $γ(ι) < 0$ for $0° < ι ≤ 45°$: there $h_2 ≥ 0$ and $2 \ln(4s) - M - 4 < 2 \ln(2\sqrt{2}) - 4 < 0$. In particular, with $2 \ln(4 s_\ast) - M(s_\ast) = \frac{π s_\ast}{2}$,

$$γ(ι_\ast) = -24 h_0^2 - 4 h_0 - (16 - 2π s_\ast)\,h_2 < 0.$$

**Stationary points near the equator.** *Claim.* There is a neighbourhood of $(ι_\ast, 0)$ in which the stationary points of $\mathcal{D}_i$ are the equator and, for $ι > ι_\ast$ only, one pair $\pm t_\ast(ι)$ with

$$t_\ast(ι) = c_\ast \sqrt{ι - ι_\ast} + O\big((ι - ι_\ast)^{3/2}\big), \qquad c_\ast = \sqrt{\frac{-6\,κ'(ι_\ast)}{γ(ι_\ast)}},$$

angles in radians. The pair are local maxima, with $\mathcal{D}_i''(\pm t_\ast) = -2 κ(ι) + O\big((ι - ι_\ast)^2\big)$. The equator is a nondegenerate local maximum for $ι < ι_\ast$, a degenerate strict local maximum at $ι_\ast$, and a nondegenerate local minimum for $ι > ι_\ast$.

*Proof.* By evenness and joint smoothness, $Q(ι, t) = \mathcal{D}_i'(t)/t$, extended by $Q(ι, 0) = κ(ι)$, is smooth and even in $t$, with $Q = κ(ι) + \frac{γ(ι)}{6} t^2 + O(t^4)$. The stationary points other than the equator are the zeros of $Q$. $Q(ι_\ast, 0) = 0$ and $\partial_ι Q(ι_\ast, 0) = κ'(ι_\ast) > 0$, so the implicit function theorem gives the zero set near $(ι_\ast, 0)$ as a graph $ι = ι(t)$, even in $t$, with $ι(t) = ι_\ast - \frac{γ(ι_\ast)}{6 κ'(ι_\ast)} t^2 + O(t^4)$. The coefficient of $t^2$ is positive, so $ι(t)$ is strictly increasing in $\lvert t \rvert$ near 0 and inverts to $\pm t_\ast(ι)$ for $ι > ι_\ast$. On the branch $\mathcal{D}_i'' = κ + \frac{γ}{2} t^2 + O(t^4) = -2κ + O(t^4)$. At $ι_\ast$, $\mathcal{D}_i(t) - \mathcal{D}_i(0) = \frac{γ(ι_\ast)}{24} t^4 + O(t^6) < 0$. ∎

The diagonal is a self-term to be made small, so this is a pitchfork in which the equator turns from the locally worst latitude for a cone point into a locally best one as the inclination rises through $ι_\ast$, and two locally worst latitudes move away from it.

| quantity | value |
|---|---|
| $s_\ast$ | 0.371264601006 |
| $ι_\ast$ | 21.7936296581° |
| $β_\ast$ | 0.389889080309 |
| $κ'(ι_\ast)$, per radian | 10.5755161819 |
| $γ(ι_\ast)$ = zonal + azimuthal | −82.6478346950 = −24.8149011796 − 57.8329335154 |
| $c_\ast$ | 0.876214977128 |
| latitude of the pair, degrees | $6.63241952\,\sqrt{ι - ι_\ast}$ with $ι$ in degrees, to leading order |

These are floating-point evaluations of the closed forms at 30 digits, without interval enclosures.

| ι [°] | 5 | 15 | 30 | 45 | 60 | 82.6 |
|---|---|---|---|---|---|---|
| κ | −33.5726 | −2.3974 | 0.8447 | 1.0969 | 1.0314 | 0.9348 |
| γ | −12003.88 | −300.755 | −26.9557 | −6.6640 | −2.8129 | −1.5929 |

The statement is local; §7 counts the stationary points in the whole band. Neither says anything about pair terms.

## 6. Near-polar orbits: the stationary point next to the turning latitude

Notation as in §4. Let $β \to \infty$, that is $s = \tanh β \uparrow 1$, and look at $t = β - δ$ with $δ ≥ 0$.

**Density profile.** With $A(v) = \cosh v - s \sinh v$,

$$h_i(β - v) = c_i\,H_β(v), \qquad H_β(v) = \frac{\sqrt{2s}}{A \sqrt{1 - A^2}}, \qquad 0 < v < 2β,$$

because $\cosh(β - v) = A \cosh β$ and $s^2 - \tanh^2(β - v) = \operatorname{sech}^2 β\,(A^{-2} - 1)$. $H_β(2β - v) = H_β(v)$. For fixed $v$, $A \to e^{-v}$ and

$$H_β(v) \to H_\infty(v) = \frac{\sqrt{2}\,e^{2v}}{\sqrt{e^{2v} - 1}}.$$

Three bounds hold for all large $β$, with constants independent of $β$. Near 0, $1 - A = s \sinh v - (\cosh v - 1) = s v\,(1 + O(v))$, so $H_β(v) = v^{-1/2}(1 + O(v))$ uniformly. On $1 ≤ v ≤ β$, $e^{-v} ≤ A ≤ e^{-v} + e^{v - 2β} ≤ \frac{1}{2}$, so $H_β(v) ≤ C e^{v}$. And $c_i = \operatorname{sech} β / (π \sqrt{2s})$ is of order $e^{-β}$.

**Azimuthal slope.** *Claim.* If $β \to \infty$ and $δ \to 0$ jointly, then $W_i'(β - δ) / c_i \to -4\sqrt{2}\,π$.

*Proof.* By §4, $W_i'(β - δ)/c_i = 4 \int_0^{2β} \operatorname{sgn}(v - δ)\,\ell(\lvert v - δ \rvert)\,H_β(v)\,dv$. Fix $η > 0$ and take $δ ≤ η/2$. On $0 < v < η$ the integral is at most $C \int_0^{η} \lvert \ell(\lvert v - δ \rvert) \rvert\,v^{-1/2}\,dv ≤ C \sqrt{η}\,(1 + \lvert \ln η \rvert)$. On $η < v < β$, $\lvert \ell(v - δ) \rvert ≤ C_η e^{-2v}$ and $H_β ≤ C \max(v^{-1/2}, e^{v})$, so the integrand is dominated by an integrable function and converges pointwise to $\ell\,H_\infty$. On $β < v < 2β$, $t - T ≥ β - δ$, so $\lvert \ell \rvert ≤ 2 e^{-2(β - δ)}$, while $\int_β^{2β} H_β = 1/(2 c_i) = O(e^{β})$; the contribution is $O(e^{-β})$. Letting $β \to \infty$ and then $η \to 0$, the limit is $4 \int_0^{\infty} \ell\,H_\infty\,dv$. With $w = \sqrt{e^{2v} - 1}$, $\ell = -\ln(1 + w^{-2})$ and $H_\infty\,dv = \sqrt{2}\,dw$, so the integral is $-\sqrt{2} \int_0^{\infty} \ln(1 + w^{-2})\,dw = -\sqrt{2}\,π$. ∎

**Zonal slope.** *Claim.* For $β$ large and $0 < δ ≤ 1$, $V_i'(β - δ)/c_i = 16\,β \sqrt{δ}\,\big(1 + O(β^{-1}) + O(δ)\big)$.

*Proof.* With $P_δ = \mathbb{P}(T > t)$ and $\operatorname{sgn}(t - T) = 1 - 2 \cdot \mathbf{1}_{T > t}$, the formula of §4 becomes $V_i'(t) = 4 P_δ\,\big(\mathbb{E} f_t - \mathbb{E}[f_t \mid T > t]\big)$. The uniform expansion of $H_β$ gives $P_δ = c_i \int_0^{δ} H_β = 2 c_i \sqrt{δ}\,(1 + O(δ))$. On $T > t$, $f_t = -t + \ln(1 + \tanh T)$, with the logarithm in $[0, \ln 2]$. And $\mathbb{E} f_t = \mathbb{E} \lvert T - t \rvert - \mathbb{E} \ln\cosh T = t + 2\,\mathbb{E} (T - t)^{+} - \ln\frac{2}{1 + \cos ι}$, since $\mathbb{E} T = 0$ and $\mathbb{E} \ln\cosh T = -\frac{1}{2} \mathbb{E} \ln(1 - s^2 \sin^2 U) = \ln\frac{2}{1 + \cos ι}$; here $0 ≤ 2\,\mathbb{E} (T - t)^{+} ≤ 2δ$ and the last term lies in $[0, \ln 2]$. So the difference of the means is $2β + O(1)$. ∎

**Balance.** Put $δ = a / β^2$. By the two claims, uniformly for $a$ in compact subsets of $[0, \infty)$,

$$\frac{\mathcal{D}_i'(β - a/β^2)}{c_i} \longrightarrow 16 \sqrt{a} - 4\sqrt{2}\,π, \qquad \text{with the single zero } a_\ast = \frac{π^2}{8}.$$

*Consequences.*

- Existence. Fix $0 < a_- < a_\ast < a_+$. For all large $β$, $\mathcal{D}_i'$ is positive at $β - a_+/β^2$ and negative at $β - a_-/β^2$, so $\mathcal{D}_i$ has a local maximum strictly between them.
- Rate. Every sequence of stationary points $t_\ast$ with $β - t_\ast \to 0$ satisfies $β^2 (β - t_\ast) \to \frac{π^2}{8}$: at a stationary point $16\,β \sqrt{δ}\,(1 + o(1)) = 4\sqrt{2}\,π + o(1)$.
- In latitude, with $φ = \arcsin(\tanh t)$, $dφ/dt = \operatorname{sech} t$, and $β = \ln\frac{1 + s}{\cos ι}$, where $\cos ι \sim 90° - ι$ in radians:
$$ι - φ_\ast \sim \frac{π^2 \cos ι}{8 β^2} \sim \frac{π^2}{8} \cdot \frac{\cos ι}{\ln^2(2/\cos ι)}.$$
The maximum sits below the turning latitude by a fraction $π^2 / (8 β^2)$ of the distance from the turning latitude to the pole, and the fraction tends to 0.

By §7 this maximum is strict, it is the only stationary point between the equator and the turning latitude, and it is the continuation of the pair born at $ι_\ast$ (§5).

The convergence is slow. At fixed $a > 0$ the zonal part is within a factor $1 + O(1/β)$ of $16\sqrt{a}$, while the azimuthal part carries the interior term $16 \sqrt{δ} \ln(1/δ) = 32 \sqrt{a}\,\ln β / β + \ldots$ of §4. A correction of order $\ln β / β$ to $a_\ast$ is therefore expected, and the computed roots are compatible with it; no second-order expansion is claimed.

| β | 3 | 5 | 10 | 20 | 50 | 100 | 1000 | 10000 |
|---|---|---|---|---|---|---|---|---|
| 90° − ι | 5.70° | 0.772° | 0.0052° | 2.4e-7° | 2.2e-20° | 4.3e-42° | 5.8e-433° | 1.3e-4341° |
| $β^2 (β - t_\ast)$ | 0.32817417 | 0.44106536 | 0.59581116 | 0.75776946 | 0.94536815 | 1.05001307 | 1.20257375 | 1.22940824 |
| $(a_\ast - β^2 (β - t_\ast))\,β / \ln β$ | 2.47 | 2.46 | 2.77 | 3.18 | 3.69 | 3.99 | 4.51 | 4.66 |
| $(ι - φ_\ast)$ over $π^2 \cos ι / (8 β^2)$ | 0.271 | 0.361 | 0.484 | 0.615 | 0.766 | 0.851 | 0.975 | 0.997 |

For orbits that occur in practice the limit is far away: $β = 3$ is an inclination of 84.3°, and there the maximum lies 0.21° below the turning latitude, about a quarter of the leading-order estimate.

## 7. The stationary points of the diagonal: global count

Assumptions as in §4: a non-equatorial and non-polar orbit. The local results of §5 and §6 are joined here by a count of the stationary points on the whole band.

**Phase coordinate.** For a cone point inside the northern half of the band write $y = s \sin ω$ with the phase $0 ≤ ω ≤ \frac{π}{2}$, so $t = \operatorname{artanh}(s \sin ω)$, and

$$S_s(ω) = \tfrac{1}{4}\,\mathcal{D}_i'(t), \qquad p_< = \mathbb{P}(X < y) = \tfrac{1}{2} + \tfrac{ω}{π}, \qquad p_> = \mathbb{P}(X > y) = \tfrac{1}{2} - \tfrac{ω}{π}.$$

The derivative in $\mathcal{D}_i'$ is in $t$; derivatives of $S_s$ are in $ω$ at fixed $s$. Let $\mathrm{Cl_2}(θ) = \sum_{n ≥ 1} \sin(nθ)/n^2$ be the Clausen function and $F_s(b) = \frac{1}{π} \int_0^{b} \ln(1 + s \cos u)\,du$.

*Claim.*

$$S_s(ω) = (p_< - p_>) \ln s + \frac{2}{π}\,\mathrm{Cl_2}(π - 2ω) - p_<^2 \ln(1 + y) + p_>^2 \ln(1 - y) - p_<\,F_s\big(\tfrac{π}{2} + ω\big) + p_>\,F_s\big(\tfrac{π}{2} - ω\big).$$

*Proof.* Let $C = 1 - Xy + \lvert X - y \rvert$; $\operatorname{sgn}(t - T) = \operatorname{sgn}(y - X)$. By §1, $f_t = \ln C - \ln\cosh t$ and $1 - e^{-2\lvert T - t \rvert} = 2 \lvert X - y \rvert / C$, so the formulas of §4 give

$$\begin{aligned} S_s &= \tfrac{1}{2} \operatorname{Cov}[\ln C, \operatorname{sgn}(y - X)] + \mathbb{E}\big[\operatorname{sgn}(y - X) \ln(2\lvert X - y \rvert)\big] - \mathbb{E}[\operatorname{sgn}(y - X) \ln C] \\ &= \mathbb{E}\big[\operatorname{sgn}(y - X) \ln(2\lvert X - y \rvert)\big] - \tfrac{1}{2}\,\mathbb{E}[\operatorname{sgn}(y - X) \ln C] - \tfrac{1}{2}\,\mathbb{E}[\operatorname{sgn}(y - X)]\,\mathbb{E}[\ln C]. \end{aligned}$$

Parametrize $X = s \cos u$ with $u$ uniform on $[0, π]$, and put $θ = \frac{π}{2} - ω$, so that $X < y$ exactly when $u > θ$. On $X < y$, $C = (1 + y)(1 - X)$, and on $X > y$, $C = (1 - y)(1 + X)$; with $\mathbb{E}[\ln(1 - X);\,X < y] = F_s(\frac{π}{2} + ω)$ and $\mathbb{E}[\ln(1 + X);\,X > y] = F_s(\frac{π}{2} - ω)$, and $\mathbb{E}\,\operatorname{sgn}(y - X) = p_< - p_>$, the two terms with $C$ combine to $-p_<\big(p_< \ln(1 + y) + F_s(\frac{π}{2} + ω)\big) + p_>\big(p_> \ln(1 - y) + F_s(\frac{π}{2} - ω)\big)$. For the first term, $\ln(2 \lvert X - y \rvert) = \ln s + \ln(2 \lvert \cos u - \cos θ \rvert)$ and $\ln(2 \lvert \cos u - \cos θ \rvert) = -2 \sum_{n ≥ 1} \frac{\cos(nu) \cos(nθ)}{n}$ in $L^2(0, π)$. Since $\frac{1}{π}\big(\int_θ^{π} - \int_0^{θ}\big) \cos(nu)\,du = -\frac{2 \sin(nθ)}{π n}$, the term is $(p_< - p_>) \ln s + \frac{2}{π} \sum_n \frac{\sin(2nθ)}{n^2}$. ∎

**Second derivative.** With $F_s(\frac{π}{2} + ω)' = \frac{1}{π} \ln(1 - y)$, $F_s(\frac{π}{2} - ω)' = -\frac{1}{π} \ln(1 + y)$ and $\frac{d}{dω} \mathrm{Cl_2}(π - 2ω) = 2 \ln(2 \cos ω)$, two differentiations give

$$S_s''(ω) = -\frac{4}{π} \tan ω + \frac{s \cos ω}{π} \left[\frac{1 + 3 p_>}{1 - y} - \frac{1 + 3 p_<}{1 + y}\right] + p_<^2\,\frac{y + s^2}{(1 + y)^2} + p_>^2\,\frac{y - s^2}{(1 - y)^2}.$$

**Concavity.** *Claim.* $S_s''(ω) < 0$ for all $0 < s < 1$ and $0 < ω < \frac{π}{2}$.

This is concavity of the slope in the phase. $\mathcal{D}_i$ itself is not concave: it is convex at the equator for $ι > ι_\ast$.

*Proof.* Write $ξ = \sin ω$, $ζ = \cos ω$, $ϱ = \frac{1}{π}$ and $m = \frac{2ω}{π}$, so $p_< = \frac{1 + m}{2}$, $p_> = \frac{1 - m}{2}$. Multiplying by the positive factor $ζ\,(1 - s^2 ξ^2)^2$ clears the denominators and leaves a polynomial of degree 4 in $s$, which in the Bernstein basis is

$$ζ\,(1 - s^2 ξ^2)^2\,S_s''(ω) = \sum_{k=0}^{4} B_k(ω) \binom{4}{k} s^k (1 - s)^{4-k},$$

$$B_0 = -4ϱξ, \qquad B_1 = -4ϱξ - \tfrac{3}{4} ϱ m ζ^2 + \tfrac{1}{8} (1 + m^2)\,ξζ,$$

$$B_2 = -ϱξ\big(\tfrac{19}{6} - \tfrac{ξ^2}{2}\big) - \tfrac{3}{2} ϱ m ζ^2 + \tfrac{1}{4} (1 + m^2)\,ξζ + mζ\big(\tfrac{1}{6} - \tfrac{ξ^2}{3}\big),$$

$$B_3 = ζ\,J - ϱ ζ^2 N, \qquad J = \tfrac{1}{8} (1 + m^2)\,ξ (1 + ξ^2) + m\big(\tfrac{1}{2} - ξ^2\big), \quad N = \tfrac{3}{2} ξ + \tfrac{3}{4} m (3 - ξ^2),$$

$$B_4 = ζ^3 \big[G(ξ, m) - ϱ ζ (3m - ξ)\big], \qquad G(ξ, m) = m - \tfrac{1}{2} (1 + m^2)\,ξ.$$

The basis polynomials are positive on $0 < s < 1$, so it suffices that every $B_k$ is negative. Three elementary facts are used: $2ϱξ ≤ m ≤ ξ$ and $1 - ζ ≤ m$, from $\sin ω ≤ ω$ and the concavity of sine and cosine on $[0, \frac{π}{2}]$; and $m/ξ$ is increasing in $ω$, with the value $\frac{1}{\sqrt{2}}$ at $ω = \frac{π}{4}$.

- $B_0 < 0$.
- $B_1 ≤ ξ\,(-4ϱ + \frac{1}{4}) < 0$, from $m ≤ 1$ and $ζ ≤ 1$.
- $B_2 ≤ ξ\,(-\frac{8}{3} ϱ + \frac{1}{2} + \frac{1}{6}) < 0$, from $\frac{19}{6} - \frac{ξ^2}{2} ≥ \frac{8}{3}$, $m ≤ ξ$ and $π < 4$.
- $B_3$, $ω ≤ \frac{π}{4}$. $J$ is increasing in $m$ because $ξ^2 ≤ \frac{1}{2}$, so $J ≤ J\rvert_{m = ξ} = \frac{1}{8} ξ ζ^2 (5 - ξ^2)$ and $J/ζ ≤ \frac{5}{8} ξ$. And $ϱN ≥ ϱ\,(\frac{3}{2} ξ + \frac{3}{4} \cdot 2ϱξ \cdot 2) = ξ\,(\frac{3}{2} ϱ + 3ϱ^2) > \frac{5}{8} ξ$.
- $B_3$, $ω ≥ \frac{π}{4}$. Put $d = ξ - m$; then $0 ≤ d ≤ ξ + ζ - 1 ≤ ζ$. Since $J\rvert_{m} - J\rvert_{m = ξ} = d\,\big(ξ^2 - \frac{1}{2}\big) - \frac{1}{8} ξ (1 + ξ^2)\,d\,(ξ + m) ≤ ζ\,(ξ^2 - \frac{1}{2})$ and $ξ (5 - ξ^2) ≤ 4$, $J/ζ ≤ \frac{ζ}{2} + \frac{1}{2} - ζ^2 ≤ \frac{9}{16}$. And $ϱN ≥ ϱ\,\big(\frac{3}{2\sqrt{2}} + \frac{3}{4}\big) > \frac{9}{16}$, from $ξ ≥ \frac{1}{\sqrt{2}}$, $m ≥ \frac{1}{2}$ and $3 - ξ^2 ≥ 2$.
- $B_4$, $ω ≤ \frac{π}{4}$. $G$ is increasing in $m$ because $mξ < 1$, and $m ≤ \frac{ξ}{\sqrt{2}} < \frac{3}{4} ξ$, so $G ≤ G(ξ, \frac{3}{4} ξ) = \frac{1}{32} ξ (9ζ^2 - 1) ≤ \frac{1}{4} ξζ$. And $ϱζ (3m - ξ) ≥ ϱ (6ϱ - 1)\,ξζ > \frac{1}{4} ξζ$.
- $B_4$, $ω ≥ \frac{π}{4}$. $G ≤ G(ξ, ξ) = \frac{1}{2} ξ ζ^2$ and $3m - ξ ≥ \big(\frac{3}{\sqrt{2}} - 1\big) ξ$, so the bracket is at most $ξζ\,\big[\frac{ζ}{2} - ϱ \big(\frac{3}{\sqrt{2}} - 1\big)\big] < 0$, from $ζ ≤ \frac{1}{\sqrt{2}}$ and $π < 6 - 2\sqrt{2}$.

Every numerical comparison follows from $3 < π < \frac{22}{7}$ and $\sqrt{2} < \frac{99}{70}$; the narrowest are $\frac{22}{7} < 6 - \frac{99}{35}$ and $\big(\frac{35}{33} + \frac{3}{4}\big) \frac{7}{22} > \frac{9}{16}$. ∎

**Count.** *Theorem.* For a non-equatorial and non-polar orbit,

$$\#\{\,t ∈ (0, β) : \mathcal{D}_i'(t) = 0\,\} = \begin{cases} 0, & ι ≤ ι_\ast, \\ 1, & ι > ι_\ast. \end{cases}$$

For $ι > ι_\ast$ the stationary point $t_\ast(ι)$ is a strict maximum with $\mathcal{D}_i''(t_\ast) < 0$. The diagonal has no stationary point with $t ≥ β$.

*Proof.* $S_s(0) = 0$; $S_s'(0) = \frac{s}{4}\,κ(ι)$, because $dt/dω = s$ at $ω = 0$; and $S_s(\frac{π}{2}) = \frac{1}{4} \mathcal{D}_i'(β) < 0$ (§4). By concavity $\frac{d}{dω}\big(ω S_s' - S_s\big) = ω S_s'' < 0$, so $ω S_s' - S_s < 0$ and $S_s(ω)/ω$ is strictly decreasing on $(0, \frac{π}{2}]$, from the limit $\frac{s}{4} κ$ at 0 to a negative value at $\frac{π}{2}$. If $κ ≤ 0$ it is negative throughout and $S_s$ has no zero. If $κ > 0$ it has exactly one zero $ω_\ast$, with $S_s'(ω_\ast) < S_s(ω_\ast)/ω_\ast = 0$, and $\mathcal{D}_i''(t_\ast) = 4 S_s'(ω_\ast)\,\frac{dω}{dt} < 0$. The sign of $κ$ is that of $ι - ι_\ast$ (§5). For $t ≥ β$ the slope is negative by §3 and §4. ∎

*Consequences.*

- One branch. For $ι > ι_\ast$ the zero is nondegenerate, so by the implicit function theorem $t_\ast(ι)$ is a smooth function on $(ι_\ast, 90°)$. Being the only stationary point in $(0, β)$, it is the branch of §5 near $ι_\ast$ and the maximum of §6 near 90°: $t_\ast \sim c_\ast \sqrt{ι - ι_\ast}$ at one end and $β^2 (β - t_\ast) \to \frac{π^2}{8}$ at the other hold for the same branch. Whether its latitude increases monotonically with inclination is not claimed.
- Shape. For $ι ≤ ι_\ast$, $D_i$ decreases strictly from the equator to each pole; at $ι_\ast$ the equatorial maximum is degenerate. For $ι > ι_\ast$ the equator is a strict local minimum, $D_i$ increases strictly to the latitude $\pm φ_\ast = \pm\arcsin(\tanh t_\ast)$, where it attains its maximum over the sphere, and decreases strictly from there to the pole.
- Extremes. For every non-equatorial and non-polar orbit,
$$\max_y D_i(y) = \begin{cases} D_i(0), & ι ≤ ι_\ast, \\ D_i(\sin φ_\ast), & ι > ι_\ast, \end{cases} \qquad \min_y D_i(y) = \min\{D_i(0),\ D_i(1)\}, \quad D_i(1) = 2\,\mathrm{Li_2}\big(\tan^2\tfrac{ι}{2}\big).$$
For $ι ≤ ι_\ast$ the minimum is at the poles. These are statements about latitudes: an extremal latitude other than a pole is a whole parallel of cone-point positions.

| ι [°] | 22 | 25 | 30 | 45 | 60 | 70 | 82.6 | 85 | 89 |
|---|---|---|---|---|---|---|---|---|---|
| latitude of the maximum [°] | 3.021 | 12.337 | 20.840 | 40.174 | 57.490 | 68.646 | 82.292 | 84.825 | 88.981 |
| $t_\ast / β$ | 0.134 | 0.481 | 0.677 | 0.870 | 0.936 | 0.961 | 0.985 | 0.989 | 0.996 |
| $D_i$ at the maximum | 1.6185 | 1.5181 | 1.3926 | 1.2309 | 1.3163 | 1.5381 | 2.1950 | 2.4221 | 3.0069 |
| $D_i$ at the equator | 1.6185 | 1.5124 | 1.3603 | 1.0369 | 0.8458 | 0.7694 | 0.7192 | 0.7150 | 0.7116 |
| $D_i$ at the pole | 0.0763 | 0.0995 | 0.1463 | 0.3591 | 0.7324 | 1.1377 | 2.0389 | 2.3156 | 2.9852 |

In these samples the pole holds the minimum up to 60° and the equator from 70° on; §8 locates the passage.

## 8. The diagonal at the equator and at the poles: where the minimum is

By §7 the minimum of the diagonal over the sphere is the smaller of its values at the equator and at the poles. Write them as functions of $s = \sin ι$:

$$D^{\mathrm{e}}(s) = D_i(0), \qquad D^{\mathrm{p}}(s) = D_i(\pm 1) = 2\,\mathrm{Li_2}\big(\tan^2\tfrac{ι}{2}\big).$$

At $y = 0$, $C_a = 1 + \lvert x \rvert$ and $r_a^2 = (1 - \lvert x \rvert)/(1 + \lvert x \rvert)$, so with $Z = \lvert \sin U \rvert$, $U$ uniform, and $\lvert X \rvert = sZ$,

$$D^{\mathrm{e}}(s) = \operatorname{Var}[\ln(1 + sZ)] + 2\,\mathbb{E}\left[\mathrm{Li_2}\!\left(\frac{1 - sZ}{1 + sZ}\right)\right].$$

Both functions are continuous on $[0, 1]$, with $D^{\mathrm{e}}(0) = D^{\mathrm{p}}(1) = \frac{π^2}{3}$ and $D^{\mathrm{p}}(0) = 0$.

**The equatorial value decreases.** *Claim.* For $0 < s < 1$,

$$\frac{d D^{\mathrm{e}}}{ds} ≤ -\frac{2\,(1 - \ln 2)}{π} < 0.$$

*Proof.* Zonal part. $\frac{d}{ds} \operatorname{Var}[\ln(1 + sZ)] = 2 \operatorname{Cov}\big[\ln(1 + sZ), \frac{Z}{1 + sZ}\big]$. Both entries are nonnegative and increasing in $Z$, so the covariance is positive and at most $\mathbb{E}\big[\ln(1 + sZ)\,\frac{Z}{1 + sZ}\big] ≤ \ln(1 + s)\,\mathbb{E}\big[\frac{Z}{1 + sZ}\big]$.

Azimuthal part. For $0 < x < 1$ and $w = \frac{1 - x}{1 + x}$, $\frac{d}{dx}\,2\,\mathrm{Li_2}(w) = \frac{4 \ln\frac{2x}{1 + x}}{1 - x^2}$, from $\mathrm{Li_2}'(w) = -\ln(1 - w)/w$ and $1 - w = \frac{2x}{1 + x}$. Since $-\ln(1 - w) ≥ w$, this derivative is at most $-\frac{4}{(1 + x)^2}$. Differentiation under the expectation is justified by the bound $C Z\,(1 + \lvert \ln Z \rvert)$ on the differentiated integrand, locally uniform in $s$. With $x = sZ$,

$$\frac{d}{ds}\,2\,\mathbb{E}\big[\mathrm{Li_2}(w)\big] = 4\,\mathbb{E}\left[\frac{Z \ln\frac{2sZ}{1 + sZ}}{1 - s^2 Z^2}\right] ≤ -4\,\mathbb{E}\left[\frac{Z}{(1 + sZ)^2}\right] ≤ -\frac{4}{1 + s}\,\mathbb{E}\left[\frac{Z}{1 + sZ}\right].$$

Together, $\frac{d D^{\mathrm{e}}}{ds} ≤ \big[2 \ln(1 + s) - \frac{4}{1 + s}\big]\,\mathbb{E}\big[\frac{Z}{1 + sZ}\big]$. The bracket increases with $s$ and is at most $2 \ln 2 - 2$, and $\mathbb{E}\big[\frac{Z}{1 + sZ}\big] ≥ \frac{1}{2}\,\mathbb{E} Z = \frac{1}{π}$. ∎

The variance of the means around the parallels grows with inclination, and the variance around each parallel falls faster.

**Crossing.** *Theorem.* There is exactly one $s_{\mathrm{g}} ∈ (0, 1)$ with $D^{\mathrm{e}}(s_{\mathrm{g}}) = D^{\mathrm{p}}(s_{\mathrm{g}})$; $D^{\mathrm{e}} > D^{\mathrm{p}}$ below it and $D^{\mathrm{e}} < D^{\mathrm{p}}$ above it. The inclination $ι_{\mathrm{g}} = \arcsin s_{\mathrm{g}}$ satisfies $ι_\ast < ι_{\mathrm{g}}$.

*Proof.* $D^{\mathrm{p}}$ is strictly increasing in $s$ (§2), so $D^{\mathrm{e}} - D^{\mathrm{p}}$ is strictly decreasing and continuous on $[0, 1]$, from $\frac{π^2}{3}$ at 0 to $D^{\mathrm{e}}(1) - \frac{π^2}{3} < 0$ at 1. At $ι_\ast$ the diagonal decreases strictly from the equator to the pole (§7), so the difference is positive there. ∎

**Extremes of the diagonal.** For a non-equatorial and non-polar orbit, by §7 and the theorem:

| effective inclination | latitudes of the maximum | latitudes of the minimum |
|---|---|---|
| $0° < ι < ι_\ast$ | equator | both poles |
| $ι = ι_\ast$ | equator, degenerate to fourth order | both poles |
| $ι_\ast < ι < ι_{\mathrm{g}}$ | the two parallels $\pm φ_\ast$ | both poles |
| $ι = ι_{\mathrm{g}}$ | the two parallels $\pm φ_\ast$ | equator and both poles |
| $ι_{\mathrm{g}} < ι < 90°$ | the two parallels $\pm φ_\ast$ | equator |

An extremal latitude other than a pole is a whole parallel. Above $ι_\ast$ the equator is a local minimum before it becomes the global one at $ι_{\mathrm{g}}$, and the poles are strict local minima at every inclination (§3). The transition at $ι_\ast$ changes the number of stationary points; the one at $ι_{\mathrm{g}}$ is a crossing of the values at two minima that both exist on either side of it. Neither is the inclination 67.06° of §2, at which the polar value passes the constant 1 of the area measure.

*Corollary.* $D_{\min}(ι) = \min_y D_i(y)$ equals $D^{\mathrm{p}}$ for $ι ≤ ι_{\mathrm{g}}$ and $D^{\mathrm{e}}$ for $ι ≥ ι_{\mathrm{g}}$. It is continuous, strictly increasing up to $ι_{\mathrm{g}}$ and strictly decreasing after, with a corner at $ι_{\mathrm{g}}$ where it is largest. This is a statement about one diagonal entry as a function of latitude and inclination; it ranks no configuration.

| quantity | value |
|---|---|
| $s_{\mathrm{g}}$ | 0.887907072971 |
| $ι_{\mathrm{g}}$ | 62.6114175107° |
| $D^{\mathrm{e}}(s_{\mathrm{g}}) = D^{\mathrm{p}}(s_{\mathrm{g}})$ | 0.822404877438 |
| $D^{\mathrm{e}}(1)$ | 0.711454716519 |
| slopes in $s$ at $s_{\mathrm{g}}$: equatorial, polar | −1.0562, 4.5222 |

| ι [°] | 0 | 15 | 30 | 45 | 60 | 65 | 75 | 82.6 | 90 |
|---|---|---|---|---|---|---|---|---|---|
| $D^{\mathrm{e}}$ | 3.28986813 | 1.92383994 | 1.36026806 | 1.03686807 | 0.84582495 | 0.80318217 | 0.74368088 | 0.71921826 | 0.71145472 |
| $D^{\mathrm{p}}$ | 0 | 0.03481613 | 0.14625665 | 0.35910858 | 0.73242646 | 0.91356292 | 1.42113745 | 2.03894150 | 3.28986813 |

The values are floating-point evaluations at 30 digits, without interval enclosures; existence, uniqueness and the order $ι_\ast < ι_{\mathrm{g}}$ do not depend on them.

## 9. Evaluation

`numerics/conformal/checks/occupancy_diagonal.py` evaluates the slope $\mathcal{D}_i'$ from the formulas of §4, its form in the phase coordinate of §7, the quantities of §5, the scaled slope of §6 and the two functions of §8, with mpmath at 30 digits and tanh-sinh quadrature. Integrals are split at the sign change of $t - T$, and no floor is applied to the argument of a logarithm. Values of the diagonal itself come from the kernel quadrature `numerics/conformal/checks/occupancy_kernel.py`, described in `occupancy-covariance-kernel.md` §10.

## 10. Validation

`numerics/conformal/checks/occupancy_diagonal_check.py` writes `occupancy_diagonal_check.log`. The first three rows of the table are from `numerics/conformal/checks/occupancy_kernel_check.py`, which writes `occupancy_kernel_check.log`.

| check | result |
|---|---|
| polar value $2\,\mathrm{Li_2}(q^2)$ against the kernel quadrature at 14 inclinations from 0° to 135°, including 0.001°, 89.9°, 89.999° and 90° | within 2.7e-11, largest at 89.999°; within 8.0e-14 elsewhere |
| expansion $ι^2/2 + 11 ι^4/96$ at 1°, 3°, 10°; crossing $D_i(1) = 1$ by root finding | ratios 1.00000000, 1.0000004, 1.00005; 67.0614039264° |
| $D_i(y)$ at 12 latitudes above the turning latitude, for 0°, 30°, 45°, 82.6° | decreasing at every step; zonal term constant within 8.9e-16 |
| $\mathcal{D}_i'(t)$ of `numerics/conformal/checks/occupancy_diagonal.py` against a central difference of the kernel quadrature, 15 points at 5°, 45°, 82.6° | within 8.5e-6 at 5°, within 4.0e-8 at 45° and 82.6° |

**Turning latitude.** The script evaluates $\mathcal{D}_i'$ from the formulas of §4 by tanh-sinh quadrature at 30 digits, with the integral split at the sign change and $\tanh(β + δ) - s$ formed without cancellation, at offsets $δ = 10^{-1}, \ldots, 10^{-10}$.

| ι | $\mathcal{D}_i'(β)$ | $8π c_i$ | $R_{\mathrm{ext}}$ at $δ = 10^{-10}$ | $16 c_i$ | slope of $R_{\mathrm{int}}$ in $\ln(1/δ)$, $10^{-9}$ to $10^{-10}$ |
|---|---|---|---|---|---|
| 5° | −10.08688 | 19.088474 | 19.088438 | 12.152100 | 12.152066 |
| 45° | −2.89211 | 4.756828 | 4.756817 | 3.028291 | 3.028280 |
| 82.6° | −0.50137 | 0.731631 | 0.731631 | 0.465771 | 0.465771 |

Here $R_{\mathrm{ext}}(δ) = (\mathcal{D}_i'(β + δ) - \mathcal{D}_i'(β)) / \sqrt{δ}$ and $R_{\mathrm{int}}(δ) = (\mathcal{D}_i'(β - δ) - \mathcal{D}_i'(β)) / \sqrt{δ}$. The remainders behave as claimed: $(R_{\mathrm{ext}} - 8π c_i) / \sqrt{δ}$ settles to a constant (−3.65, −1.17, −0.033 for the three inclinations), and so does $R_{\mathrm{int}} - 16 c_i \ln(1/δ)$ (−0.423, 1.379, 0.945). The ratio $R_{\mathrm{int}} / \ln(1/δ)$ itself approaches $16 c_i$ only at the rate $1 / \ln(1/δ)$: at $δ = 10^{-10}$ it is 12.134, 3.088 and 0.507.

**Equator.** The same script checks §5 at 5°, 15°, $ι_\ast$, 30°, 45°, 60° and 82.6°.

| check | result |
|---|---|
| $W_i''(0)$: regularized integral against $8 h_0 \ln(4s) - 4$ | within 2e-30 |
| $κ$ against $\mathcal{D}_i'(t)/t$ at $t = 10^{-2}, 10^{-3}, 10^{-4}$ | difference falls by 100 per step; at $10^{-4}$ between 2.7e-9 (82.6°) and 2.0e-5 (5°) |
| $κ$ against second differences of the kernel quadrature, $h = 0.004, 0.002$ | difference falls by 4 per halving; at 0.002 between 5.3e-7 and 4.0e-3 |
| $W_i''''(0)$: $4\,(I(ε) + C(ε))$ against $8 h_2 [\ln(4s) - 2]$ at $ε = 10^{-2}, 10^{-3}, 10^{-4}$ | difference falls by 100 per step; at $10^{-4}$ between 5.3e-9 and 1.9e-3 |
| $γ$ against $6\,(\mathcal{D}_i'(t)/t - κ)/t^2$ at the same $t$ | difference falls by 100 per step; at $10^{-4}$ between 2.6e-10 and 8.5e-3, relative at most 7e-7 |
| $γ$ against fourth differences of the kernel quadrature, $h = 0.02, 0.01$ | difference falls by 4 per halving; relative at 0.01 between 3e-6 and 2.4e-2 |
| $κ'(ι_\ast)$ against a central difference of $κ$ | 13 digits |
| $Ψ$ on $s = 0.005, \ldots, 1$ | one sign change; every second difference negative |
| $γ$ at every integer degree from 1° to 89° | negative; largest −1.541 at 89° |
| $ι_\ast - 1°$ and $ι_\ast - 0.1°$: $\mathcal{D}_i'$ at $0.1β, \ldots, 0.9β$ | all negative |
| $ι_\ast + Δ$, $Δ$ = 1°, 0.3°, 0.1°, 0.03°, 0.01°, 0.001°: root of $\mathcal{D}_i'$ against the leading-order latitude | ratios 1.01226, 1.00369, 1.00123, 1.00037, 1.00012, 1.00001 |
| same: $\mathcal{D}_i''$ at the root against $-2κ$ | ratios 1.0491, 1.0147, 1.0049, 1.0015, 1.0005, 1.00005 |

The largest differences are at 5°, where $κ$ and $γ$ are large and the band is narrow ($β = 0.087$). The negativity of $γ$ beyond 45° and the absence of stationary points below $ι_\ast$ are observations on these samples.

**Near-polar orbits.** For §6 the slope is evaluated with $β$ as the parameter, from $A = e^{-v} + (1 - s) \sinh v$, $1 - A = -\operatorname{expm1}(-v) - (1 - s) \sinh v$ and $1 - s = 2/(e^{2β} + 1)$, so that $1 - \tanh β$ is never formed by subtraction; the southern half of the band is folded onto $0 < v < β$, the zonal part uses the conditional-mean form of §6, and the integrals are split at $δ/2$, $δ$ and $2δ$. At $β = 3$ this evaluation agrees with that of §4 within 4.5e-15.

| β | 5 | 20 | 100 | 1000 | 10000 |
|---|---|---|---|---|---|
| zonal part over $16\sqrt{a}$, at $a = a_\ast$ | 0.8743 | 0.9667 | 0.99313 | 0.999307 | 0.999931 |
| azimuthal part minus $-4\sqrt{2}\,π$, at $a = 0$ | 0.0596 | 1.8e-8 | 5e-15 | 5e-15 | 5e-15 |
| same, at $a = a_\ast$ | 10.80 | 5.08 | 1.59 | 0.240 | 0.0322 |
| scaled slope at $a = a_\ast$ | 8.57 | 4.48 | 1.46 | 0.228 | 0.0310 |

The log holds the same quantities at $a$ = 0.5, 2 and 4 and at $β$ = 3, 10 and 50. The roots in the table of §6 have residuals below 1e-24 in the scaled slope, and the derivative of the scaled slope with respect to the cone-point ordinate $t$ is negative at each root, as at a maximum. For fixed $β$ the layer coordinate $a = β^2 (β - t)$ runs opposite to $t$, $\partial_a = -β^{-2}\,\partial_t$, so in $a$ the scaled slope increases through the root, as the limit $16\sqrt{a} - 4\sqrt{2}\,π$ does.

**Phase coordinate.** For §7 the script compares, at 7 inclinations and 6 phases each, the closed form of $S_s$ with $\frac{1}{4} \mathcal{D}_i'$ of §4 (within 8.5e-27), the formula for $S_s''$ with second differences of $S_s$ (relative 1.8e-11) and with the Bernstein form (relative 3.1e-28). Two identities are checked symbolically with sympy: the second derivative of the closed form, with the stated derivatives of $F_s$ and $\mathrm{Cl_2}$, minus the formula for $S_s''$ simplifies to 0; and $ζ (1 - s^2 ξ^2)^2 S_s''$ is a polynomial of degree 4 in $s$ whose difference from the Bernstein form reduces to 0 modulo $ξ^2 + ζ^2 = 1$. The seven comparisons of constants in the proof are evaluated in exact rational arithmetic with $3 < π < \frac{22}{7}$ and $\sqrt{2} < \frac{99}{70}$; the margins are positive, the smallest $\frac{79}{5808}$ for $B_3$ on $ω ≥ \frac{π}{4}$. As regression tests, not as part of the proof: on 1999 phases every $B_k$ is negative, the largest values of $B_3/(ξζ^2)$ and $B_4/(ξζ^3)$ being −0.490 and −0.00050, and $S_s''$ is negative on a 49 × 99 grid of $(s, ω)$. The zero of $S_s$ is a zero of $\mathcal{D}_i'$ of §4 to 1e-21 at 15 inclinations from 22° to 89.9°.

**Equator and poles.** For §8 the script evaluates $D^{\mathrm{e}}$ from its definition by tanh-sinh quadrature at 30 digits. At nine inclinations from 0° to 90° it agrees with the equatorial diagonal entry of the kernel quadrature within 7.8e-16. The derivative formula agrees with central differences of $D^{\mathrm{e}}$ within 4.2e-13 at eight values of $s$ from 0.01 to 0.999. On $s = 0.005, \ldots, 0.995$ the derivative is below the bound $-2(1 - \ln 2)/π = -0.1953$ at all 199 points, its largest value being −0.933 at $s = 0.995$. The root $s_{\mathrm{g}}$ has residual 1e-31, and $D^{\mathrm{e}} - D^{\mathrm{p}}$ is $+4.5 \times 10^{-4}$ at $ι_{\mathrm{g}} - 0.01°$ and $-4.5 \times 10^{-4}$ at $ι_{\mathrm{g}} + 0.01°$.

**Sign scan.** As a regression test of §7, $\mathcal{D}_i'$ was evaluated at $t = kβ/60$, $k = 1, \ldots, 60$, for 21 inclinations. At 2°, 5°, 10°, 15°, 20°, 21° and 21.7° it is negative at all 60 points. At 21.9°, 22°, 23°, 25°, 30°, 40°, 50°, 60°, 70°, 80°, 85°, 88°, 89° and 89.9° it is positive at the first point, negative at the last, and changes sign once; the change moves from $t/β ≈ 0.09$ at 21.9° to 0.67 at 30°, 0.82 at 40°, 0.94 at 60° and into the last grid interval from 85° on.

## 11. Scope and open items

Proved: the polar value and its dependence on inclination, the monotonicity of the diagonal outside the band, its regularity at the turning latitude (continuously differentiable with a negative slope there, a derivative that is Hölder of every exponent below $\frac{1}{2}$ and of no larger one, no second derivative), and at the equator the curvature $κ$, its single change of sign at $ι_\ast$, the fourth derivative $γ$ with its sign up to 45°, the local pair of stationary points for $ι > ι_\ast$, for near-polar orbits the existence of a local maximum at $β^2 (β - t) \to π^2/8$ below the turning latitude, and the global count: between the equator and the turning latitude the diagonal has no stationary point for $ι ≤ ι_\ast$ and exactly one, a nondegenerate maximum, for $ι > ι_\ast$, so that its minimum over the sphere is the smaller of the equatorial and polar values; and the strict decrease of the equatorial value with inclination, with the single crossing $ι_{\mathrm{g}}$ of the equatorial and polar values and $ι_\ast < ι_{\mathrm{g}}$, which completes the classification of the extremes of the diagonal. Numerical: the values of the constants and tables, to the precision stated in §10.

Not addressed:

- Whether the latitude of the maximum of the diagonal increases monotonically with inclination, and the second-order term of §6.
- No interval enclosure of $ι_\ast$, of $ι_{\mathrm{g}}$ or of the constants of §5 was computed.
- The equatorial orbit and the polar orbit, except where a section treats them: the poles (§2), the exterior (§3) and the two functions of §8 extend to them; §4 to §7 do not.
- Configurations. The diagonal is a self-term, and pair terms can cancel what it prefers: for Mercator they cancel its leading order (`occupancy-covariance-kernel.md` §8). The extremes of the diagonal therefore do not rank configurations, which are the subject of `occupancy-covariance-kernel.md` §9 and of `configuration-theory.md`.
- The assumptions of the occupancy measure are inherited: an ideal circular orbit, and no bound on the difference between a finite track and $μ_i$.
