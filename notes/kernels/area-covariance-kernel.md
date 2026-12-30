# Area-weighted covariance kernel of the spherical Green's function

Companion note to `report.md`, 2026-12-03. It supplies the derivation behind `report.md` §4: the dispersion of the log scale factor of a cone-point configuration under the area measure is a sum over pairs of cone points, the pair kernel has a closed form, and the minimizing configurations follow from it.

## Result

On the unit sphere with normalized area measure $μ$, let $G(p, a) = \frac{1}{4π} \ln(2 - 2\,p·a)$ and $h(a·b) = \operatorname{Cov}\nolimits_μ[G(\cdot, a), G(\cdot, b)]$. Then

$$h(t) = \frac{1}{16π^2}\,F(t), \qquad F(t) = \mathrm{Li_2}\!\left(\frac{1 + t}{2}\right) + 1 - \frac{π^2}{6},$$

with $\mathrm{Li_2}(x) = \sum_{n ≥ 1} x^n / n^2 = -\int_0^x \ln(1 - u)\,u^{-1}\,du$ the dilogarithm. Equivalent representations:

$$F(t) = \sum_{ℓ=1}^{\infty} \frac{2ℓ + 1}{ℓ^2 (ℓ + 1)^2}\,P_ℓ(t) = 1 + \int_t^1 \frac{\ln\frac{1 - s}{2}}{1 + s}\,ds.$$

For cone points $A_1, \ldots, A_n$ of orders $e_j$, with $α_j = 1 - 1/e_j$ and $\sum_j α_j = 2$, the log scale field $\ln k_A = -\sum_j \frac{α_j}{2} \ln(2 - 2\,p·A_j) + C$ has

$$σ_{μ_{\mathrm{area}}}(k_A)^2 = 1 - \frac{π^2}{6} + \frac{π^2}{24} \sum_j α_j^2 + \frac{1}{2} \sum_{j<l} α_j α_l\,\mathrm{Li_2}\!\left(\frac{1 + A_j·A_l}{2}\right).$$

| configuration | $σ_{μ_{\mathrm{area}}}(k)^2$, exact | $σ_{μ_{\mathrm{area}}}(k)$ |
|---|---|---|
| p2, regular tetrahedron (Lee) | $1 - \frac{π^2}{8} + \frac{3}{4}\,\mathrm{Li_2}(\frac{1}{3})$ | 0.202384 |
| p2, Peirce | $1 - \frac{π^2}{12} - \frac{1}{4} \ln^2 2$ | 0.239624 |
| p3, three points 120° apart on a great circle | $1 - \frac{π^2}{9} + \frac{2}{3}\,\mathrm{Li_2}(\frac{1}{4})$ | 0.286029 |
| p4, order 4 at the poles, order 2 on the equator | $1 - \frac{5}{64} π^2 - \frac{3}{16} \ln^2 2$ | 0.372629 |
| p6, orders 6 and 3 at the poles, order 2 on the equator | $1 - \frac{67}{864} π^2 - \frac{3}{16} \ln^2 2$ | 0.380215 |

`report.md` §7.2 gives 0.202 and 0.239 for the first two from a 2° grid; the exact Peirce value rounds to 0.240.

Minimum of $σ_{μ_{\mathrm{area}}}(k)$ over all placements of a signature (§9):

| signature | minimum | minimizer | status |
|---|---|---|---|
| p2 | 0.202384 | regular tetrahedron | proved; also the minimum over all four signatures |
| p3 | 0.286029 | equilateral triangle on a great circle | proved |
| p4 | 0.299063 | on a great circle: order-4 points 136.3° apart, each 111.8° from the order-2 point | value numerical; uniqueness and great circle proved |
| p6 | 0.304726 | on a great circle: 136.5° (orders 6, 3), 120.6° (6, 2), 102.9° (3, 2) | value numerical; uniqueness and great circle proved |

## 1. Setting and conventions

- Unit sphere $S^2$, Laplace–Beltrami operator $Δ_g = \operatorname{div} \operatorname{grad}$, area element $dA$, normalized measure $dμ = dA / (4π)$.
- $δ_a$ is the unit point mass at $a$ with respect to $dA$.
- $G(p, a) = \frac{1}{4π} \ln(2 - 2\,p·a)$ satisfies $Δ_g G(\cdot, a) = δ_a - \frac{1}{4π}$. Additive constants in $G$ do not affect covariances.
- $P_ℓ$ are the Legendre polynomials with $P_ℓ(1) = 1$. For a function $f(t)$ of $t = p·a$, $Δ_g f = \mathcal{L} f$ with $\mathcal{L} = \frac{d}{dt}\big((1 - t^2)\frac{d}{dt}\big)$, and $\mathcal{L} P_ℓ = -ℓ(ℓ + 1)\,P_ℓ$.
- Under $μ$ the coordinate $t = p·a$ is uniform on $[-1, 1]$.
- A cone point of order $e_j$ carries the weight $w_j = 2π\,(1 - 1/e_j) = 2π\,α_j$, and $\sum_j w_j = 4π$. By superposition of the Poisson equation, $u_A = \ln k_A = -\sum_j w_j\,G(\cdot, A_j) + C$. `report.md` states this for p2, where $w_j = π$.

Rotation invariance of $μ$ makes $\operatorname{Cov}\nolimits_μ[G(\cdot, a), G(\cdot, b)]$ a function of $a·b$ alone, so

$$σ_{μ_{\mathrm{area}}}(k_A)^2 = \operatorname{Var}\nolimits_μ[u_A] = \sum_{j,l} w_j w_l\,h(A_j·A_l).$$

The logarithmic singularities are in $L^2(μ)$, so every term is finite.

## 2. Legendre expansion of the Green's function

For $ℓ ≥ 1$, write $P_ℓ = -\frac{1}{ℓ(ℓ+1)} \mathcal{L} P_ℓ$ and integrate by parts twice:

$$\int_{-1}^{1} \ln(1 - t)\,\mathcal{L} P_ℓ\,dt = \ln(1 - t)(1 - t^2) P_ℓ'\,\Big\rvert_{-1}^{1} + \int_{-1}^{1} (1 + t)\,P_ℓ'\,dt = 0 + (1 + t) P_ℓ\,\Big\rvert_{-1}^{1} - \int_{-1}^{1} P_ℓ\,dt = 2.$$

Hence $\int_{-1}^{1} \ln(1 - t)\,P_ℓ(t)\,dt = -\frac{2}{ℓ(ℓ + 1)}$, and with $\frac{1}{2} \int_{-1}^{1} \ln(2 - 2t)\,dt = \ln 4 - 1$,

$$\ln(2 - 2t) = \ln 4 - 1 - \sum_{ℓ=1}^{\infty} \frac{2ℓ + 1}{ℓ(ℓ + 1)}\,P_ℓ(t) \quad \text{in } L^2([-1, 1]).$$

So $\mathbb{E}_μ[\ln(2 - 2\,p·a)] = \ln 4 - 1$, and the centered Green's function is

$$G(p, a) - \mathbb{E}_μ[G(\cdot, a)] = -\frac{1}{4π} \sum_{ℓ=1}^{\infty} \frac{2ℓ + 1}{ℓ(ℓ + 1)}\,P_ℓ(p·a).$$

Applying $\mathcal{L}$ term by term gives $\frac{1}{4π} \sum_{ℓ ≥ 1} (2ℓ + 1) P_ℓ(p·a) = δ_a - \frac{1}{4π}$, the Poisson equation of §1, which fixes the sign and the factor $4π$.

## 3. The kernel as a Legendre series

The addition theorem, with spherical harmonics orthonormal for $dA$, gives $\int_{S^2} P_ℓ(p·a)\,P_m(p·b)\,dA(p) = δ_{ℓm}\,\frac{4π}{2ℓ + 1}\,P_ℓ(a·b)$, that is

$$\mathbb{E}_μ[P_ℓ(p·a)\,P_m(p·b)] = \frac{δ_{ℓm}}{2ℓ + 1}\,P_ℓ(a·b).$$

The case $a = b$ is the familiar $\frac{1}{2} \int_{-1}^{1} P_ℓ^2\,dt = \frac{1}{2ℓ + 1}$. Since the expansion of §2 converges in $L^2(μ)$, the covariance may be taken term by term:

$$h(t) = \frac{1}{16π^2} \sum_{ℓ=1}^{\infty} \left(\frac{2ℓ + 1}{ℓ(ℓ + 1)}\right)^2 \frac{P_ℓ(t)}{2ℓ + 1} = \frac{1}{16π^2} \sum_{ℓ=1}^{\infty} \frac{2ℓ + 1}{ℓ^2 (ℓ + 1)^2}\,P_ℓ(t).$$

The factor $16π^2$ is the square of the $4π$ in $G$; the normalization of $μ$ is absorbed in the $1/(2ℓ + 1)$. The coefficients are $O(ℓ^{-3})$ and $\lvert P_ℓ \rvert ≤ 1$, so the series converges absolutely and uniformly on $[-1, 1]$, and $h$ is continuous.

Because $\frac{2ℓ + 1}{ℓ^2 (ℓ + 1)^2} = \frac{1}{ℓ^2} - \frac{1}{(ℓ + 1)^2}$, the series telescopes at $t = 1$: $F(1) = 1$ and $h(1) = \frac{1}{16π^2}$. Directly, with $1 - t$ uniform on $[0, 2]$, $\operatorname{Var}[\ln(1 - t)] = (\ln^2 2 - 2 \ln 2 + 2) - (\ln 2 - 1)^2 = 1$.

## 4. Closed form from the zonal Poisson equation

Applying $\mathcal{L}$ to the series for $F$ and using §2,

$$\mathcal{L} F = -\sum_{ℓ=1}^{\infty} \frac{2ℓ + 1}{ℓ(ℓ + 1)}\,P_ℓ = \ln(2 - 2t) - \ln 4 + 1 = \ln\frac{1 - t}{2} + 1.$$

The same equation follows without series: $Δ_a G(p, a) = δ_p(a) - \frac{1}{4π}$ applied under the covariance gives $Δ_a H(a, b) = \frac{1}{4π}\big(G(a, b) - \mathbb{E}_μ[G(\cdot, b)]\big)$, so $h$ is the Green potential of the centered Green's function.

Put $s = (1 - t)/2 ∈ [0, 1]$. One integration gives $(1 - t^2)\,F' = -2\,s \ln s + c$. By §3, $F$ is continuous on $[-1, 1]$. A non-zero $c$ would give $F' \approx c / (1 - t^2)$ near the endpoints and a logarithmic divergence of $F$ there, so $c = 0$. The flux $(1 - t^2)\,F'$ then vanishes at both endpoints, as the zero mean of the right-hand side of the Poisson equation requires. With $1 - t^2 = 4 s (1 - s)$,

$$F'(t) = -\frac{\ln s}{2\,(1 - s)} = -\frac{\ln\frac{1 - t}{2}}{1 + t}, \qquad \frac{dF}{ds} = \frac{\ln s}{1 - s} = \frac{d}{ds}\,\mathrm{Li_2}(1 - s).$$

So $F = \mathrm{Li_2}\big(\frac{1 + t}{2}\big) + c_0$. The series has no $ℓ = 0$ term, so $\frac{1}{2} \int_{-1}^{1} F\,dt = 0$; with $\int_0^1 \mathrm{Li_2}(x)\,dx = \sum_{n ≥ 1} \frac{1}{n^2 (n + 1)} = \frac{π^2}{6} - 1$ this gives $c_0 = 1 - \frac{π^2}{6}$ and

$$F(t) = \mathrm{Li_2}\!\left(\frac{1 + t}{2}\right) + 1 - \frac{π^2}{6}.$$

The value $F(1) = \mathrm{Li_2}(1) + 1 - π^2/6 = 1$ agrees with §3, which checks the constant independently of the mean condition.

*Remark.* $F$ is known as the reproducing kernel of the thin-plate spline of order 2 on the sphere: the series of §3 and this closed form are Eq. (3.11) and Section 6.2 of Beatson and zu Castell (2018). Wahba (1984) reports a closed form in dilogarithms found by Wendelberger.

## 5. Equivalent representations

- Integral: integrating $F'$ from $t$ to 1 with $F(1) = 1$ gives $F(t) = 1 + \int_t^1 \frac{\ln\frac{1 - s}{2}}{1 + s}\,ds$.
- Reflection: $\mathrm{Li_2}(x) + \mathrm{Li_2}(1 - x) = \frac{π^2}{6} - \ln x \ln(1 - x)$ gives $F(t) = 1 - \mathrm{Li_2}\big(\frac{1 - t}{2}\big) - \ln\frac{1 + t}{2}\,\ln\frac{1 - t}{2}$, which is convenient near $t = 1$.
- Geometry: with $γ$ the angular separation, $\frac{1 + t}{2} = \cos^2\frac{γ}{2}$ and $\frac{1 - t}{2} = \sin^2\frac{γ}{2}$ is the squared half chord.

The series and the closed form agree because both are continuous on $[-1, 1]$, solve $\mathcal{L} F = \ln\frac{1 - t}{2} + 1$ and have zero mean. The homogeneous equation $\mathcal{L} F = 0$ has the solutions $c_1 + c_2 \ln\frac{1 + t}{1 - t}$; continuity at the endpoints removes $c_2$ and the zero mean removes $c_1$, so that problem has one solution.

## 6. Properties

- **Endpoints.** $F(1) = 1$, $F(-1) = 1 - \frac{π^2}{6} ≈ -0.644934$, both finite. $F(0) = 1 - \frac{π^2}{12} - \frac{\ln^2 2}{2} ≈ -0.062694$ and $F(-\tfrac{1}{3}) = \mathrm{Li_2}(\tfrac{1}{3}) + 1 - \frac{π^2}{6} ≈ -0.278721$.
- **Mean.** $\frac{1}{2} \int_{-1}^{1} h\,dt = 0$.
- **Symmetry.** $H(a, b) = H(b, a)$ by construction.
- **Positive semidefinite.** All Legendre coefficients of $h$ are positive, so $h(p_i·p_j)$ is a positive semidefinite matrix for every finite set of points (Schoenberg). $h$ is not pointwise positive: it changes sign once, at $t_0 ≈ 0.088641$, an angular separation of 84.915°.
- **Derivatives.** With $x = \frac{1 + t}{2}$, $F'(t) = -\frac{\ln(1 - x)}{2x} > 0$, with $F'(-1) = \frac{1}{2}$ and $F'(t) \sim -\frac{1}{2} \ln\frac{1 - t}{2}$ as $t \to 1$; $F''(t) = \frac{1}{4}\big(\frac{1}{x(1 - x)} + \frac{\ln(1 - x)}{x^2}\big) > 0$. More generally every derivative of $F$ of positive order is positive on $[-1, 1)$, because $\mathrm{Li_2}(x) = \sum x^n / n^2$ has positive coefficients and $x$ is an increasing affine function of $t$.
- **Near coincidence.** With $s = \sin^2\frac{γ}{2}$, $F = 1 + s \ln s - s + O(s^2 \ln s)$: finite, with a logarithmic cusp in the slope.

## 7. Dispersion of cone-point configurations

With $w_j = 2π\,α_j$ and $\sum_j α_j = 2$,

$$σ_{μ_{\mathrm{area}}}(k_A)^2 = \frac{1}{4} \sum_{j,l} α_j α_l\,F(A_j·A_l) = 1 - \frac{π^2}{6} + \frac{π^2}{24} \sum_j α_j^2 + \frac{1}{2} \sum_{j<l} α_j α_l\,\mathrm{Li_2}\!\left(\frac{1 + A_j·A_l}{2}\right),$$

using $\big(\sum_j α_j\big)^2 = 4$ for the constant and $\mathrm{Li_2}(1) = π^2/6$ on the diagonal. The diagonal does not depend on the positions; only the pair sum does. For p2, $α_j = \frac{1}{2}$:

$$σ_{μ_{\mathrm{area}}}(k_A)^2 = 1 - \frac{π^2}{8} + \frac{1}{8} \sum_{j<l} \mathrm{Li_2}\!\left(\cos^2\frac{γ_{jl}}{2}\right).$$

- Regular tetrahedron: six pairs with $A_j·A_l = -\tfrac{1}{3}$, so $σ^2 = 1 - \frac{π^2}{8} + \frac{3}{4}\,\mathrm{Li_2}(\tfrac{1}{3})$ and $σ ≈ 0.202384$.
- Peirce: four pairs with $A_j·A_l = 0$ and two antipodal pairs, so $σ^2 = 1 - \frac{π^2}{8} + \frac{1}{2}\,\mathrm{Li_2}(\tfrac{1}{2}) = 1 - \frac{π^2}{12} - \frac{\ln^2 2}{4}$ and $σ ≈ 0.239624$.

The other rows of the table in the Result section follow from the general formula with $α = (\tfrac{2}{3}, \tfrac{2}{3}, \tfrac{2}{3})$, $(\tfrac{3}{4}, \tfrac{3}{4}, \tfrac{1}{2})$ and $(\tfrac{5}{6}, \tfrac{2}{3}, \tfrac{1}{2})$.

## 8. Numerical validation

`numerics/conformal/checks/kernel_check.py` writes `kernel_check.log`; the minimizations, bounds and optimality residuals of §9 are in `area_optimum_check.py`. No floor is applied to the argument of a logarithm; the smallest argument met in the sphere quadratures is 2.8e-8.

| check | result |
|---|---|
| $\int \ln(1 - t) P_ℓ\,dt$ against $-2/(ℓ(ℓ+1))$, ℓ = 1…6 | agree to 12 decimals |
| $\mathbb{E}_μ[\ln(2 - 2\,p·a)]$ against ln 4 − 1; variance against 1 | agree to 12 decimals |
| F at t = −1, −1/3, 0, 1: closed form, series (200000 terms, tail ≤ 2.5e-11), integral | agree to 10 decimals |
| same four values by sphere quadrature of the covariance (2000 × 4000 equal-area nodes) | within 4e-7 for t < 1, 5.4e-6 at t = 1 |
| mean of F over [−1, 1] | 1e-17 |
| Legendre coefficients of the closed form, ℓ = 0…6, against (2ℓ+1)/(ℓ²(ℓ+1)²) | agree to 10 decimals |
| smallest eigenvalue of F(xᵢ·xⱼ) over 200 random 12-point sets | +6.2e-4 |
| F′ by finite differences at t = −1, −0.5, 0, 0.5 | agree to 6 decimals |
| $σ_{μ_{\mathrm{area}}}$ of the five configurations: exact expression, kernel sum, sphere quadrature of std(ln k) | first two agree to 8 decimals; quadrature within 2e-6 |
| pair sum of 200000 random four-point configurations against the tetrahedron's | none lower (−1.6593 against −1.6723) |

The quadrature values come from the grid itself and are not fitted to the closed form. The tetrahedron and Peirce values reproduce the 0.202 and 0.239 of `report.md` §7.2 to the precision of that 2° grid.

## 9. Minimizers under the area measure

**Equal weights.** Let all $α_j$ be equal, as in p2 ($n = 4$) and p3 ($n = 3$). Then $σ_{μ_{\mathrm{area}}}(k_A)^2$ is a constant plus a positive multiple of $\sum_{j<l} F(A_j·A_l)$.

*Claim.* The pair sum is smallest exactly when every pair product equals $-\frac{1}{n - 1}$.

*Proof.* $\sum_{j<l} A_j·A_l = \frac{1}{2}\big(\lvert \sum_j A_j \rvert^2 - n\big) ≥ -\frac{n}{2}$, so the mean $\bar{t}$ of the $\binom{n}{2}$ pair products satisfies $\bar{t} ≥ -\frac{1}{n - 1}$. By §6, $F$ is increasing and strictly convex on $[-1, 1)$, and it is continuous at $t = 1$, hence strictly convex on $[-1, 1]$. Jensen's inequality and monotonicity give

$$\sum_{j<l} F(A_j·A_l) ≥ \binom{n}{2}\,F(\bar{t}) ≥ \binom{n}{2}\,F\!\left(-\frac{1}{n - 1}\right).$$

Equality in the first step requires all pair products to be equal, and in the second $\bar{t} = -\frac{1}{n - 1}$. ∎

*Remark.* The claim is known, with this proof. As a function of the squared chordal distance $2 - 2t$, $\mathrm{Li_2}\big(\frac{1 + t}{2}\big) = \sum_{m ≥ 1} \big(\frac{1 + t}{2}\big)^m / m^2$ is strictly completely monotonic on $(0, 4]$, and Theorem 1.2 of Cohn and Kumar (2007) gives the regular simplex as the only minimizer of such a potential, for up to $d + 1$ points on the unit sphere of $\mathbb{R}^d$. After that theorem they prove the case of the simplex for decreasing convex potentials by the tangent line at the common distance, which is the argument above in the variable $2 - 2t$.

On $S^2$ such configurations exist for $n ≤ 4$. For $n = 4$ they are the regular tetrahedra, so the regular tetrahedron in any orientation is the minimizer of $σ_{μ_{\mathrm{area}}}$ over all p2 configurations, and the only one up to rotation, with minimum $\sqrt{1 - π^2/8 + \tfrac{3}{4}\,\mathrm{Li_2}(\tfrac{1}{3})} ≈ 0.202384$. For $n = 3$ they are the equilateral triangles on a great circle, the minimizers over p3 configurations, with minimum $\sqrt{1 - π^2/9 + \tfrac{2}{3}\,\mathrm{Li_2}(\tfrac{1}{4})} ≈ 0.286029$.

**Across signatures.** Let $Q = \sum_j α_j^2$, and let $σ_* = \sqrt{1 - π^2/8 + \tfrac{3}{4}\,\mathrm{Li_2}(\tfrac{1}{3})}$ be the p2 minimum.

*Claim.* Every configuration with weights $α_j$ satisfies $σ_{μ_{\mathrm{area}}}(k_A)^2 ≥ \frac{3}{2} - \frac{π^2}{6} + \big(\frac{π^2}{24} - \frac{1}{4}\big)\,Q$, and for p3, p4 and p6 this bound exceeds $σ_*^2$. The regular tetrahedron is therefore the minimizer over all configurations of all four signatures.

*Proof.* The weighted centroid gives $\sum_{j<l} α_j α_l\,A_j·A_l = \frac{1}{2}\big(\lvert \sum_j α_j A_j \rvert^2 - Q\big) ≥ -\frac{Q}{2}$, and $\sum_{j<l} α_j α_l = \frac{1}{2}\big((\sum_j α_j)^2 - Q\big) = \frac{4 - Q}{2}$. Since $\mathrm{Li_2}(x) = x + \sum_{m ≥ 2} x^m / m^2 ≥ x$ on $[0, 1]$,

$$\frac{1}{2} \sum_{j<l} α_j α_l\,\mathrm{Li_2}\!\left(\frac{1 + A_j·A_l}{2}\right) ≥ \frac{1}{4} \sum_{j<l} α_j α_l\,(1 + A_j·A_l) ≥ \frac{1}{4}\left(\frac{4 - Q}{2} - \frac{Q}{2}\right) = \frac{1}{2} - \frac{Q}{4}.$$

Adding the constant terms of §7 gives the bound. Its coefficient of $Q$ is positive, and $Q = \frac{4}{3}, \frac{11}{8}, \frac{25}{18}$ for p3, p4, p6, so the smallest of the three bounds is the p3 one, $\frac{7}{6} - \frac{π^2}{9}$. On the other side $\mathrm{Li_2}(\tfrac{1}{3}) ≤ \tfrac{1}{3} + \tfrac{1}{4} \sum_{m ≥ 2} 3^{-m} = \tfrac{3}{8}$, so $σ_*^2 ≤ \frac{41}{32} - \frac{π^2}{8}$. Finally $\frac{41}{32} - \frac{π^2}{8} < \frac{7}{6} - \frac{π^2}{9}$ is $\frac{11}{96} < \frac{π^2}{72}$, that is $π^2 > 8.25$. ∎

| signature | weights α | Q | lower bound on $σ_{μ_{\mathrm{area}}}(k)$ | minimum of $σ_{μ_{\mathrm{area}}}(k)$ |
|---|---|---|---|---|
| p2 (2222) | 1/2, 1/2, 1/2, 1/2 | 1 | not needed | 0.202384 (proved) |
| p3 (333) | 2/3, 2/3, 2/3 | 4/3 | 0.264658 | 0.286029 (proved) |
| p4 (442) | 3/4, 3/4, 1/2 | 11/8 | 0.277060 | 0.299063 (numerical) |
| p6 (632) | 5/6, 2/3, 1/2 | 25/18 | 0.281072 | 0.304726 (numerical) |

This bound is not sharp, as the p3 row shows. The conclusion does not use the numerical minima.

**A sharper bound.** *Claim.* Every configuration with weights $α_j$ satisfies

$$σ_{μ_{\mathrm{area}}}(k_A)^2 ≥ 1 - \frac{π^2}{6} + \frac{π^2}{24}\,Q + \frac{4 - Q}{4}\,\mathrm{Li_2}\!\left(\frac{2 - Q}{4 - Q}\right).$$

*Proof.* Give the pair $(j, l)$ the weight $α_j α_l$; the weights sum to $\frac{4 - Q}{2}$, and by the centroid inequality above the weighted mean of $A_j·A_l$ is at least $-\frac{Q}{4 - Q}$. The function $t \mapsto \mathrm{Li_2}\big(\frac{1 + t}{2}\big)$ is increasing and convex on $[-1, 1]$, as a power series in $\frac{1 + t}{2}$ with positive coefficients. Jensen's inequality with these weights, followed by monotonicity, gives $\sum_{j<l} α_j α_l\,\mathrm{Li_2}\big(\frac{1 + A_j·A_l}{2}\big) ≥ \frac{4 - Q}{2}\,\mathrm{Li_2}\big(\frac{2 - Q}{4 - Q}\big)$, and §7 gives the claim. ∎

Equality requires $\sum_j α_j A_j = 0$ and all pair products equal. For p2 and p3 the bound is the minimum of the equal-weight claim. For p4 and p6 three points with $\sum_j α_j A_j = 0$ lie in a plane with pairwise angles fixed by the unequal weights, the pair products differ, and the bound is strict.

| signature | Q | argument of Li₂ | sharper lower bound on $σ_{μ_{\mathrm{area}}}(k)$ | minimum of $σ_{μ_{\mathrm{area}}}(k)$ |
|---|---|---|---|---|
| p2 (2222) | 1 | 1/3 | 0.202384 | 0.202384 (proved) |
| p3 (333) | 4/3 | 1/4 | 0.286029 | 0.286029 (proved) |
| p4 (442) | 11/8 | 5/21 | 0.295301 | 0.299063 (numerical) |
| p6 (632) | 25/18 | 11/47 | 0.298353 | 0.304726 (numerical) |

*Corollary.* Every p4 and every p6 configuration has a larger dispersion than the p3 minimum, so the minima satisfy p2 < p3 < p4, p6. The gap in $σ^2$ between the p4 bound and the p3 minimum is 0.00539, and for p6 0.00720. `numerics/conformal/checks/area_optimum_check.py` confirms that both are positive in exact rational arithmetic, enclosing each dilogarithm between its 12-term partial sum and that sum plus a geometric tail bound, and using $π^2 > 9.8696$. The bounds for p4 and p6 lie below both numerical minima and do not order p4 and p6 between themselves.

**Unequal weights: a convex problem over Gram matrices.** For p4 and p6, $n = 3$ and the weights differ. The pair sum depends on the points only through $B_{jl} = A_j·A_l$. The Gram matrices of three unit vectors in $\mathbb{R}^3$ are exactly the elliptope

$$\mathcal{E}_3 = \{B \text{ symmetric } 3 × 3 : B \succeq 0,\ B_{jj} = 1\};$$

no rank condition is needed, since every such matrix factors as a Gram matrix in $\mathbb{R}^3$. The placement problem is

$$\min_{B ∈ \mathcal{E}_3}\ \sum_{j<l} α_j α_l\,F(B_{jl}).$$

1. **Uniqueness.** $\mathcal{E}_3$ is convex and compact. The weights are positive and $F$ is strictly convex on $[-1, 1]$, so the objective is strictly convex in $(B_{12}, B_{13}, B_{23})$ and has exactly one minimizer. Placements realizing it are unique up to orthogonal transformations.
2. **Great circle.** If the minimizer were positive definite, then $\lvert B_{jl} \rvert < 1$, and lowering all three off-diagonal entries by a small amount would stay in $\mathcal{E}_3$ and lower the objective, because $F$ is increasing. So $\det B = 0$: the three vectors are linearly dependent and lie on one great circle.
3. **Distinct points.** A configuration with $A_j = A_l$ has $\sum_{j<l} α_j α_l\,\mathrm{Li_2}\big(\frac{1 + B_{jl}}{2}\big) ≥ α_j α_l\,\frac{π^2}{6}$, since $\mathrm{Li_2} ≥ 0$. The smallest such value is $\frac{3}{8} \cdot \frac{π^2}{6} ≈ 0.6169$ for p4 and $\frac{1}{3} \cdot \frac{π^2}{6} ≈ 0.5483$ for p6. The configurations in the table below attain 0.3379 and 0.3333, so the minimizer has three distinct points, and rank exactly two.
4. **Symmetry of p4.** Exchanging the two order-4 points preserves the weights. The minimizer is unique, so it is invariant, and the order-2 point is equidistant from the two order-4 points.

**Optimality conditions.** With the gradient matrix $D_{jl} = \frac{1}{2} α_j α_l\,F'(B_{jl})$ for $j ≠ l$ and zero diagonal, a feasible $B$ is the minimizer if there is a diagonal $Λ$ with $S = D + Λ \succeq 0$ and $S B = 0$. For a rank-two $B$ this forces $S = v v^{\mathsf{T}}$ with $v_j = \sqrt{D_{jl} D_{jm} / D_{lm}} > 0$, which is positive semidefinite by construction, and $S B = 0$ reduces to the two scalar equations $\sum_j v_j A_j = 0$.

**Numerical minima.** `numerics/conformal/checks/area_optimum_check.py` minimizes over unit vectors with Nelder–Mead from 60 random starts, which all reach the same value within 1e-7 and reproduce the two proved minima to 8 decimals. It then refines on a great circle and solves the convex problem independently in the three Gram entries with the constraint $\det B ≥ 0$ from 8 starts.

| signature | minimum of $σ_{μ_{\mathrm{area}}}(k)$ | separations at the optimum | Gram solve against placement | residual of $\sum_j v_j A_j = 0$ |
|---|---|---|---|---|
| p4 (4, 4, 2) | 0.299063 | 136.35° between the order-4 points, 111.83° from each to the order-2 point | entries within 2.5e-8 | 5.6e-9 |
| p6 (6, 3, 2) | 0.304726 | 136.50° (orders 6 and 3), 120.62° (6 and 2), 102.88° (3 and 2) | entries within 4.0e-9 | 1.0e-8 |

The residuals are floating-point evidence. The optimality equations were not solved exactly or enclosed by rigorous bounds, so the two minimum values and their angles are numerical, while items 1 to 4 above are proved.

## 10. Scope

The kernel, the minimizers and the cross-signature comparison are for the area measure. Occupancy measures are invariant under rotation about the Earth's axis and under reflection in the equator and in the planes of meridians (`report.md` §5.3), and not under every rotation of the sphere; their kernel is the subject of `occupancy-covariance-kernel.md`, and the configuration that `report.md` §7.2 finds for the mean over the fleet is a strict local minimum by `fleet-optimum.md`. Proved here: the closed form of the kernel, the p2 and p3 minimizers, the optimality of the regular tetrahedron over all four signatures, and the uniqueness and great-circle geometry of the p4 and p6 minimizers. Computer-assisted: the order p2 < p3 < p4, p6 of the minima, by one comparison in exact rational arithmetic (§9). Numerical: the p4 and p6 minimum values and angles, and with them the order of p4 and p6.

## 11. References

- R. K. Beatson and W. zu Castell (2018). Thinplate splines on the sphere. *SIGMA* 14, 083. https://doi.org/10.3842/SIGMA.2018.083
- H. Cohn and A. Kumar (2007). Universally optimal distribution of points on spheres. *Journal of the American Mathematical Society* 20, 99–148. https://doi.org/10.1090/S0894-0347-06-00546-7
- G. Wahba (1984). Surface fitting with scattered noisy data on Euclidean d-space and on the sphere. *Rocky Mountain Journal of Mathematics* 14, 281–299.
