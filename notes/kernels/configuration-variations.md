# Variations of the variance of a configuration

A companion note to `report.md` §5 and `occupancy-covariance-kernel.md`. For the occupancy measure of one orbit of effective inclination $ι$, $s = \sin ι$, it gives the derivatives of the variance $\mathcal{V}_s$ of $\ln k$ of a p2 configuration in the positions of its four cone points: the smoothness, the first variations, the second variations, and what a symmetry of the configuration implies for both. The notes on the families of configurations, on a fleet and on the global minimum use these formulas at their configurations.

## Result

- **Smoothness.** Near a p2 configuration whose cone points lie off the edge of the band, $\mathcal{V}_s$ is a $C^\infty$ function of $s$ and of the positions of the cone points (§2).
- **First variations.** The derivatives of $\mathcal{V}_s$ in the ordinate and the longitude of a cone point are expectations over the phase of the track; for a cone point inside the band an identity separates the logarithmic singularity at the phase where the track meets its ordinate (§3).
- **Second variations.** The second derivatives are expectations of explicit functions plus one term for each cone point inside the band, from the motion of that phase (§4).
- **Symmetry.** At a configuration mapped to itself by a group of symmetries of the orbit, the gradient is invariant and the Hessian commutes with the group (§5).

All four are proved. They hold for $0 < s < 1$ at p2 configurations, which have four distinct cone points, with no cone point on the edge of the band. The coordinates of §2 are singular at a pole; the notes that place a cone point there use a stereographic coordinate.

## 1. Prerequisites

- `occupancy-covariance-kernel.md` §3–§5: the Fourier decomposition in longitude, the Mercator ordinate $T = \operatorname{artanh}(s \sin U)$ of the track with $U$ uniform on $[-\frac{π}{2}, \frac{π}{2}]$, and the variance of a configuration of four cone points of weight $\frac{1}{2}$ with ordinates $t_j$ and longitudes $λ_j$,

$$\mathcal{V}_s = \operatorname{Var} f + \tfrac{1}{8} \sum_j \mathbb{E}\,\mathrm{Li_2}(r_j^2) + \tfrac{1}{4} \sum_{j < l} \mathbb{E} \operatorname{Re} \mathrm{Li_2}(z_{jl}), \qquad f = \tfrac{1}{4} \sum_j \lvert T - t_j \rvert - \ln\cosh T,$$

with $r_j = e^{-\lvert T - t_j \rvert}$, $u_j = r_j e^{\mathrm{i} λ_j}$ and $z_{jl} = u_j \bar{u}_l$.
- `kernel-diagonal.md` §4, §5: the density $h_i$ of $T$, which at an ordinate $t$ inside the band is $h_i(t) = \frac{1 - \tanh^2 t}{π\,s \cos U_t}$ with $U_t = \arcsin \frac{\tanh t}{s}$; the curvature $κ$ of the diagonal $K(a, a)$ at the equator.

The band is $\lvert t \rvert < \operatorname{artanh} s$, the caps are $\lvert t \rvert > \operatorname{artanh} s$, and $μ_i$ is the occupancy measure.

## 2. Smoothness

The coordinates of a configuration are the ordinates and the longitudes $(t_1, \ldots, t_4; λ_1, \ldots, λ_4)$ of its cone points.

*Claim (smoothness).* Near a p2 configuration whose cone points lie off the edge of the band, $\mathcal{V}_s$ is a $C^\infty$ function of $s$ and of the positions of the cone points.

*Proof.* $\mathcal{V}_s$ is built from the first and second moments of $\ln k$ under $μ_i$, integrals over the sphere of $\ln$ of the distances to the cone points and of products of two of them. Near a cone point inside the band, cut the integrand off by a smooth function equal to 1 near the point and supported in a disk that avoids the other cone points and the edge of the band, and shift the stereographic variable by the position of the point: the singular factors become the fixed functions $\ln\lvert z \rvert$ and $(\ln\lvert z \rvert)^2$, multiplied by factors and a density that are smooth in $z$ and the parameters, and differentiation under the integral is justified to every order by dominated convergence. Away from the cone points the integrand is smooth, and in the phase and the longitude the domain of integration is fixed, the edge of the band included. A cone point in a cap is not in the support of $μ_i$. ∎

The one-dimensional integrals of §3 and §4 differentiate term by term only to second order: at higher orders the kinks of $\lvert T - t_j \rvert$ on the track contribute boundary terms.

## 3. The first variations

With $ε_j = \operatorname{sgn}(t_j - T)$, $f = \frac{1}{4} \sum_j \lvert T - t_j \rvert - \ln\cosh T$ and $z_{jl} = u_j \bar{u}_l$,

$$\partial_{t_j} \mathcal{V}_s = \tfrac{1}{2} \operatorname{Cov}(f, ε_j) + \tfrac{1}{4}\,\mathbb{E}\big[ε_j \ln(1 - r_j^2)\big] + \tfrac{1}{4} \sum_{l ≠ j} \mathbb{E}\big[ε_j \ln\lvert 1 - z_{jl} \rvert\big], \qquad \partial_{λ_j} \mathcal{V}_s = \tfrac{1}{4} \sum_{l ≠ j} \mathbb{E} \operatorname{Im} \ln(1 - z_{jl}),$$

from $\partial_{t_j} \lvert T - t_j \rvert = ε_j$, $\partial_{t_j} \ln r_j = -ε_j$ and $\frac{d}{d \ln r} \mathrm{Li_2}(r e^{\mathrm{i}θ}) = -\ln(1 - r e^{\mathrm{i}θ})$. For a cone point inside the band let $U_j = \arcsin \frac{\tanh t_j}{s}$ be the phase at which the track meets the ordinate $t_j$: $ε_j = +1$ for $U < U_j$ and $-1$ for $U > U_j$, so $\mathbb{E}\,ε_j = \frac{2 U_j}{π}$. For a cone point in the northern cap $ε_j = +1$ throughout, in the southern cap $-1$. The phases of the cone points inside the band cut $[-\frac{π}{2}, \frac{π}{2}]$ into pieces on which all signs are constant. On each piece, for a cone point $j$ inside the band, with $ε = ε_j$ and $X = s \sin U$,

$$\ln(1 - r_j^2) = \ln\lvert U - U_j \rvert + \ln(2s) + \ln\cos\frac{U + U_j}{2} + \ln\frac{\sin\frac{U - U_j}{2}}{\frac{U - U_j}{2}} - \ln(1 + ε \tanh t_j) - \ln(1 - ε X), \tag{1}$$

since $1 - r_j^2 = \frac{2 \lvert \tanh t_j - X \rvert}{(1 + ε \tanh t_j)(1 - ε X)}$ and $\tanh t_j - X = 2s \cos\frac{U + U_j}{2} \sin\frac{U_j - U}{2}$. The first term contributes $\frac{1}{4π} \big[U_j^{+} (\ln U_j^{+} - 1) - U_j^{-} (\ln U_j^{-} - 1)\big]$ to $\partial_{t_j} \mathcal{V}_s$, with $U_j^{\pm} = \frac{π}{2} \pm U_j$; with it removed, the integrand on each piece, the piece rescaled to $[0, 1]$, is analytic up to both ends.

## 4. The second variations

Let a p2 configuration have its cone points off the edge of the band, with distinct positions. A displacement is $\mathbf{p} = (u_1, \ldots, u_4; v_1, \ldots, v_4)$, of the ordinates and the longitudes, and $\tilde{\mathbf{p}} = (\tilde{u}; \tilde{v})$ is a second one. Let $f_{\mathbf{p}} = \frac{1}{4} \sum_j ε_j u_j$, and let $h_j = h_i(t_j)$ for a cone point inside the band and $h_j = 0$ for one in a cap.

*Claim (second variations).* The second derivative of $\mathcal{V}_s$ along $\mathbf{p}$ and $\tilde{\mathbf{p}}$ is the sum of the following terms.

- From $\operatorname{Var} f$:

$$2 \operatorname{Cov}(f_{\mathbf{p}}, f_{\tilde{\mathbf{p}}}) + \sum_j h_j\,\big(f(t_j) - \mathbb{E} f\big)\,u_j \tilde{u}_j.$$

- From the pair $j < l$, with $\mathsf{a} = ε_j u_j + ε_l u_l$, $\mathsf{l} = v_j - v_l$, the same with a tilde, and $\frac{z_{jl}}{1 - z_{jl}} = \mathsf{w} + \mathrm{i} \mathsf{y}$:

$$\tfrac{1}{4}\,\mathbb{E}\big[(\mathsf{a} \tilde{\mathsf{a}} - \mathsf{l} \tilde{\mathsf{l}})\,\mathsf{w} + (\mathsf{a} \tilde{\mathsf{l}} + \mathsf{l} \tilde{\mathsf{a}})\,\mathsf{y}\big] + \tfrac{1}{2} \sum_{m \in \{j, l\}} h_m \ln\lvert 1 - z_{jl} \rvert \Big|_{T = t_m} u_m \tilde{u}_m.$$

- From the diagonal term of a cone point in a cap: $\frac{1}{2}\,\mathbb{E}\big[\frac{r_j^2}{1 - r_j^2}\big]\,u_j \tilde{u}_j$.
- From the diagonal term of a cone point inside the band, with $x = \tanh t_j$, $U_j' = π h_j$ the derivative of the phase $U_j$ in $t_j$, $\ell_0 = \frac{π}{2} + U_j$, $\ell_1 = \frac{π}{2} - U_j$, and $B_ε$ the sum of the last five terms of the identity (1) of §3, so that $\ln(1 - r_j^2) = \ln\lvert U - U_j \rvert + B_ε$:

$$\Big(\frac{h_j}{4}\,\big\{\ln \ell_0 + \ln \ell_1 + B_+(U_j) + B_-(U_j)\big\} + \tfrac{1}{4}\,\mathbb{E}\big[ε_j\,\partial_{t_j} B_{ε_j}\big]\Big)\,u_j \tilde{u}_j,$$

$$\partial_{t_j} B_ε = -\frac{U_j'}{2} \Big(\tan\frac{U + U_j}{2} + \frac{\operatorname{sinc}'(\frac{U - U_j}{2})}{\operatorname{sinc}(\frac{U - U_j}{2})}\Big) - ε\,(1 - ε x), \qquad \operatorname{sinc} v = \frac{\sin v}{v},$$

where $B_\pm(U_j)$ are the values at the phase $U_j$ for the two signs and the derivative is taken at fixed $U$.

*Proof.* The first variations are those of §3. Each is an expectation of a function of $T$ that depends on the configuration through $r_j$, $z_{jl}$ and the signs $ε_j$. Away from $T = t_j$ the derivative of $ε_j$ in $t_j$ vanishes, and across $T = t_j$ the sign jumps by 2; for a cone point inside the band the expectation of a continuous function $g$ against that jump is $2 h_j\,g(t_j)$, and for a cone point in a cap the track does not meet the ordinate.

*The zonal term.* $\partial_{\mathbf{p}} \operatorname{Var} f = 2 \operatorname{Cov}(f, f_{\mathbf{p}})$. Differentiating $f$ gives $2 \operatorname{Cov}(f_{\tilde{\mathbf{p}}}, f_{\mathbf{p}})$, and differentiating $f_{\mathbf{p}}$ gives $2 \cdot \frac{1}{4} \cdot 2 h_j (f(t_j) - \mathbb{E} f)\,u_j \tilde{u}_j$ for each $j$.

*A pair.* $d \ln z_{jl} = -\mathsf{a} + \mathrm{i} \mathsf{l}$ and $\frac{d}{d \ln z} \mathrm{Li_2}(z) = -\ln(1 - z)$, so the first variation of $\frac{1}{4} \mathbb{E} \operatorname{Re} \mathrm{Li_2}(z_{jl})$ is $\frac{1}{4} \mathbb{E}[\mathsf{a} \operatorname{Re} \ln(1 - z_{jl}) + \mathsf{l} \operatorname{Im} \ln(1 - z_{jl})]$. Since $\frac{d}{d \ln z}(-\ln(1 - z)) = \frac{z}{1 - z}$, the smooth part of the second variation is $\frac{1}{4} \mathbb{E} \operatorname{Re}[(\mathsf{w} + \mathrm{i} \mathsf{y})(-\mathsf{a} + \mathrm{i} \mathsf{l})(-\tilde{\mathsf{a}} + \mathrm{i} \tilde{\mathsf{l}})]$, which is the first expression. The jump of $ε_m$ in $\mathsf{a}$ gives $\frac{1}{4} \cdot 2 h_m \operatorname{Re} \ln(1 - z_{jl})$ at $T = t_m$, which is finite because the two cone points are distinct.

*A diagonal term.* The first variation of $\frac{1}{8} \mathbb{E}\,\mathrm{Li_2}(r_j^2)$ is $\frac{1}{4} \mathbb{E}[ε_j \ln(1 - r_j^2)]\,u_j$. In a cap $ε_j$ is constant and $\partial_{t_j} \ln(1 - r_j^2) = 2 ε_j \frac{r_j^2}{1 - r_j^2}$. Inside the band the integrand has a logarithmic singularity at the moving phase $U_j$, and the identity (1) separates it: $\mathbb{E}[ε_j \ln\lvert U - U_j \rvert] = \frac{1}{π} \big(\ell_0 (\ln \ell_0 - 1) - \ell_1 (\ln \ell_1 - 1)\big)$, with the derivative $\frac{U_j'}{π} (\ln \ell_0 + \ln \ell_1)$ in $t_j$, and $B_ε$ is smooth through $U = U_j$, so $\mathbb{E}[ε_j B_{ε_j}]$ has the derivative $\frac{U_j'}{π} (B_+(U_j) + B_-(U_j)) + \mathbb{E}[ε_j\,\partial_{t_j} B_{ε_j}]$. The derivative of $B_ε$ at fixed $U$ follows from $\partial_{t_j} \ln(1 + ε x) = ε (1 - ε x)$ and from the two terms that contain $U_j$.

The terms are continuous in the configuration by dominated convergence on the pieces of the phase between the cuts, so they are the second derivatives of the $C^\infty$ function $\mathcal{V}_s$. $\blacksquare$

The claim holds at every p2 configuration with distinct cone points off the edge of the band. Two cone points with the same ordinate cause no singularity, because their longitudes differ.

**In coordinates.** For two cone points $j ≠ l$ let $r = r_j r_l$, $λ_{jl} = λ_j - λ_l$, $N = 1 - 2r \cos λ_{jl} + r^2$ and $P = \frac{1 - r^2}{N}$, and let $ε_j = \operatorname{sgn}(t_j - T)$, $m_j = \mathbb{E}\,ε_j$, $g_j = \lvert T - t_j \rvert - \ln\cosh T$. The term $\operatorname{Re} \mathrm{Li_2}(r e^{\mathrm{i}λ_{jl}})$ has first derivative $-\frac{1}{2} \ln N$ in $\ln r$, second derivative $\frac{1}{2} (P - 1)$ in $\ln r$, second derivative $-\frac{1}{2} (P - 1)$ in $λ_{jl}$, being harmonic in $(\ln r, λ_{jl})$, and mixed derivative $-\frac{r \sin λ_{jl}}{N}$. With $\partial_{t_j} \ln r_j = -ε_j$, $\partial_{t_j} g_j = ε_j$ and $\partial_{t_j} ε_j = 2\,δ(T - t_j)$, the variance $\operatorname{Var}[\frac{1}{4} \sum_j g_j] + \frac{1}{4} \sum_{j < l} \mathbb{E} \operatorname{Re} \mathrm{Li_2}(u_j \bar{u}_l) + \frac{1}{8} \sum_j \mathbb{E}\,\mathrm{Li_2}(r_j^2)$ has the second derivatives

$$\partial_{t_j} \partial_{t_l} \mathcal{V}_s = \tfrac{1}{8} \big(\mathbb{E}[ε_j ε_l P] - m_j m_l\big), \qquad \partial_{λ_j} \partial_{λ_l} \mathcal{V}_s = \tfrac{1}{8}\,\mathbb{E}[P - 1], \qquad \partial_{t_j} \partial_{λ_j} \mathcal{V}_s \ni \tfrac{1}{4}\,\mathbb{E}\Big[\frac{ε_j\,r \sin λ_{jl}}{N}\Big],$$

$$\partial_{t_j}^2 \mathcal{V}_s \ni \tfrac{1}{8} \Big(\mathbb{E}[P - 1] + 2 h_i(t_j) \big[g_l(t_j) - \mathbb{E} g_l + \ln N\big|_{T = t_j}\big]\Big), \qquad \partial_{λ_j}^2 \mathcal{V}_s \ni -\tfrac{1}{8}\,\mathbb{E}[P - 1],$$

where $\ni$ marks the contribution of the pair $(j, l)$ to an entry that sums over $l$, the mixed term enters $\partial_{t_j} \partial_{λ_l}$ with the opposite sign, and $h_i(t_j)$ is the density of $T$ at $t_j$, zero for a cap point. The remaining part of $\partial_{t_j}^2$ is $\frac{1}{16}$ of the curvature of the diagonal $K(a, a)$, the diagonal term of the claim: $\frac{κ}{16}$ for a cone point on the equator, with $κ$ of `kernel-diagonal.md` §5, and $\frac{1}{2} \mathbb{E} \frac{r_j^2}{1 - r_j^2}$ for a cone point in a cap.

## 5. Configurations fixed by a symmetry

The rotations about the axis, the reflection in the equator and the reflections in the planes of meridians preserve the occupancy measure of every orbit. In the coordinates of §2 each acts by $t \mapsto \pm t$ and $λ \mapsto \pm λ + \text{const}$ on every cone point. Let $Γ$ be a finite group of such maps and $A$ a p2 configuration, with its cone points off the edge of the band, that every $g \in Γ$ maps to itself up to the order of its points. Then $g$, followed by the permutation that restores the order, fixes $A$ and acts on the displacements $\mathbf{p} = (u; v)$ of §4 by a signed permutation $ρ(g)$ of the eight coordinates, an orthogonal matrix.

*Lemma (symmetry).* Let $Φ$ be $\mathcal{V}_s$, or a differentiable function of the variances of several orbits.

1. The differential of $Φ$ at $A$ is invariant: $dΦ(ρ(g)\,\mathbf{p}) = dΦ(\mathbf{p})$. If it vanishes on the displacements fixed by $Γ$, it vanishes.
2. Where $Φ$ is twice differentiable, its Hessian $H$ at $A$ in the eight coordinates commutes with every $ρ(g)$. For commuting reflections it has no entries between displacements with different signs under them.

*Proof.* The variance is invariant under the maps that preserve the occupancy measure and under the order of the cone points, so $Φ$ is invariant under the affine map of the coordinates given by $g$ and the permutation, which fixes $A$ and has the linear part $ρ(g)$. Differentiating once gives the invariance of $dΦ$; its value on $\mathbf{p}$ then equals its value on the average of $ρ(g)\,\mathbf{p}$ over $Γ$, a fixed displacement. Differentiating twice, the map being affine, gives $ρ(g)^{\mathsf{T}} H ρ(g) = H$, and $ρ(g)$ is orthogonal. $\blacksquare$

## 6. Validation

`numerics/conformal/checks/configuration_variations_check.py` evaluates the first variations at 30 digits and writes `configuration_variations_check.log`. The two sides of (1) agree to 1.6e-28 at 2000 random points. At two configurations at $s = \frac{4}{5}$, one with two cone points inside the band and one with four, the first variations in the form (1), with 20 Gauss–Legendre nodes on each piece of the phase, agree to 3.4e-17, the precision of the nodes, with the form before the identity evaluated by tanh–sinh quadrature; the same rule without (1) differs from it by 3.3e-5 to 1.1e-4. With 40 nodes they agree with central differences of the variance to 4.4e-10.

The second variations are evaluated in the notes that use them and compared there with central differences of the variance, in `equatorial-pair-family.md` and `fleet-optimum.md`.

## 7. Scope and open items

- **Proved:** the smoothness, the first variations with the identity (1), the second variations and the lemma on symmetry.
- **Not addressed:** a cone point on the edge of the band, where the density of $T$ is unbounded; coincident cone points, for which `closure.md` treats the variance on the closure; derivatives of order three and higher in closed form.
