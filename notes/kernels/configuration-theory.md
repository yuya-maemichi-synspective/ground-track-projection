# Configurations of cone points under an occupancy measure: symmetry, stability and bifurcation

Companion note to `report.md`, 2026-12-04. It builds on `occupancy-covariance-kernel.md`, which reduces the covariance kernel $K_μ(a, b)$ of the spherical Green's function under an axisymmetric measure to one dimension and studies one pair term, and on `kernel-diagonal.md`, which studies the diagonal $K_{μ_i}(a, a)$. This note is about collective arrangements of cone points: the optimal longitudes at given latitudes, and the local theory of Peirce's square on the equator, from the reduced variance along a symmetric family to the Hessian and to the bifurcations at the two inclinations where the square changes stability, and the Hessian at every member of that family. The variance of the family for all ring latitudes is the subject of `two-ring-family.md`. All results are local or constrained; no global optimum over configurations is established.

## Result

For a configuration $A$ with weights $α_j$, $σ_μ(k_A)^2 = \frac{1}{4} \sum_{j,l} α_j α_l\,K_μ(A_j, A_l)$.

- For three or four cone points of equal weight on one parallel the optimal longitudes are the regular triangle and the square, under every axisymmetric measure without atoms at the poles. Peirce's four points are therefore optimal among p2 configurations with all cone points on the equator. Two rings of two opposite points each are best placed at right angles (§2).
- For p2 under the occupancy measure of effective inclination $ι$, $s = \sin ι$, the second variation of the variance at Peirce's square along the alternating direction is $Λ(s) = -2 + \frac{2 \ln(16 s) - 4 M(s)}{π s} + \frac{2s}{π}$, with exactly two zeros, at $ι_- ≈ 5.34°$ and $ι_+ ≈ 43.98°$ (§3). The Hessian in all eight coordinates is explicit, and modulo rotation in longitude the square is a strict local minimum exactly for $ι_- < ι ≤ ι_+$ (§4, §6).
- The fourth variation $Γ(s)$ along the same direction is explicit, negative at $ι_-$ and positive at $ι_+$ (§5, §6). At $ι_+$ the square loses stability in a supercritical pitchfork: just above it, two-ring configurations with rings at latitudes $\pm 7.67°\,\sqrt{(ι - ι_+)/1°}$ to leading order are, modulo rotation in longitude, strict local minima with a smaller variance. At $ι_-$ the bifurcation is subcritical, with saddles of larger variance (§6).
- At every member of the two-ring family through the square, with the rings inside the band of the track, the Hessian in all eight coordinates is explicit, with a criterion for local minimality in terms of one determinant (§7). The variance along the family for all ring latitudes, its Mercator limit and the number and kind of its stationary points are in `two-ring-family.md`.
- For the mean of the dispersions over a fleet the square is, modulo rotation in longitude, a strict local minimum if $Λ_{\mathrm{fleet}} = \frac{1}{2n} \sum_j Λ(s_j)/σ_j > 0$ and not a local minimum if it is negative (§4).

## 1. Prerequisites

The note uses the following, by section of the note cited.

- `occupancy-covariance-kernel.md` §1, §2, §4, §5: the kernel $K_μ(a, b) = \operatorname{Cov}\nolimits_μ[L_a, L_b]$, $L_a(p) = \ln(2 - 2\,p·a)$; the occupancy measure $μ_i$; the Mercator ordinates $T$ of the orbit and $t$ of a cone point, the density $h_i$ of $T$ on $\lvert T \rvert < β$, and $f_t(T) = \lvert T - t \rvert - \ln\cosh T$. Written as $K(t_a, t_b, λ_{ab})$ with $λ_{ab} = λ_a - λ_b$ the longitude difference, the kernel is $\operatorname{Cov}[f_{t_a}, f_{t_b}] + \mathbb{E}\,Φ_R(λ_{ab})$, with $R = e^{-\lvert T - t_a \rvert - \lvert T - t_b \rvert}$ and $Φ_R(θ) = 2 \operatorname{Re} \mathrm{Li_2}(R e^{\mathrm{i}θ})$.
- `occupancy-covariance-kernel.md` §9, pair terms: $\mathcal{F}_R(c) = Φ_R(\arccos c)$ and $\mathcal{F} = \mathbb{E}\,\mathcal{F}_R$ are strictly increasing and strictly convex in $c = \cos θ$, with $\mathcal{F}''' > 0$; $\mathcal{P}_R(θ) = \frac{1 - R^2}{1 - 2R \cos θ + R^2} = 1 - Φ_R''(θ)$; and the mixed derivative $\partial_{t_a} \partial_{t_b} K = \mathbb{E}[ε_a ε_b\,\mathcal{P}_R(λ_{ab})] - m_a m_b$ with $ε_a = \operatorname{sgn}(t_a - T)$, $m_a = \mathbb{E}\,ε_a$.
- `kernel-diagonal.md` §5, the diagonal at the equator: $h_0 = h_i(0) = \frac{1}{π s}$, $h_2 = h_i''(0) = h_0 (s^{-2} - 2)$, $M(s) = \mathbb{E} \ln(1 + sZ)$ with $Z = \lvert \sin U \rvert$; the curvature $κ = -2 + 4 h_0 [2 \ln(4s) - M]$; the fourth derivative $8 h_2 [\ln(4s) - 2]$ of the azimuthal term of the diagonal; and the cutoff argument for the smoothness of convolutions with $h_i$ near the equator.

Sections 3 to 7 concern the signature p2 with all four weights $\frac{1}{2}$ and a non-equatorial and non-polar orbit. §2 holds for any axisymmetric measure without atoms at the poles.

## 2. Longitudes at given latitudes

**Equal latitudes and equal weights.** Let $n$ cone points of equal weight lie on one parallel off the poles. All pairs share the same $\mathcal{F}$, and the configuration variance is a constant plus a positive multiple of $\sum_{j<l} \mathcal{F}(c_{jl})$, $c_{jl} = \mathbf{u}_j·\mathbf{u}_l$.

*Theorem.* For $n = 3$ the sum is minimized exactly by the regular triangle of longitudes, with value $3\,\mathcal{F}(-\frac{1}{2})$. For $n = 4$ it is minimized exactly by the square, with value $4\,\mathcal{F}(0) + 2\,\mathcal{F}(-1)$. Uniqueness is up to a common rotation in longitude and relabelling.

*Proof.* $n = 3$. $\sum_{j<l} c_{jl} = \frac{1}{2}\big(\lvert \sum_j \mathbf{u}_j \rvert^2 - 3\big) ≥ -\frac{3}{2}$. By Jensen's inequality and monotonicity, $\sum_{j<l} \mathcal{F}(c_{jl}) ≥ 3\,\mathcal{F}(-\frac{1}{2})$, with equality only if all three $c_{jl}$ are equal and $\sum_j \mathbf{u}_j = 0$.

$n = 4$. Let $Π(c) = \mathcal{F}(0) + \mathcal{F}'(0)\,c + a_2 c^2$ with $a_2 = \mathcal{F}(-1) - \mathcal{F}(0) + \mathcal{F}'(0)$. $Π$ interpolates $\mathcal{F}$ at $-1$ and at 0, and $\mathcal{F}'$ at 0, so $\mathcal{F}(c) - Π(c) = \frac{1}{6} \mathcal{F}'''(ξ)\,(c + 1)\,c^2 ≥ 0$ on $[-1, 1)$, with equality only at $c = -1$ and $c = 0$; at $c = 1$ the strict inequality follows by continuity from the lower bound $\mathcal{F}''' ≥ \mathcal{F}'''(-1) > 0$. By Taylor's formula $a_2 = \frac{1}{2} \mathcal{F}''(η) > 0$, and $\mathcal{F}'(0) > 0$. For four unit vectors in the plane, $\sum_{j<l} c_{jl} ≥ -2$; and the matrix $\mathbf{M} = \sum_j \mathbf{u}_j \mathbf{u}_j^{\mathsf{T}}$ has trace 4 and two eigenvalues, so $\operatorname{tr} \mathbf{M}^2 ≥ 8$, while $\operatorname{tr} \mathbf{M}^2 = 4 + 2 \sum_{j<l} c_{jl}^2$, so $\sum_{j<l} c_{jl}^2 ≥ 2$. Hence

$$\sum_{j<l} \mathcal{F}(c_{jl}) ≥ 6\,\mathcal{F}(0) - 2\,\mathcal{F}'(0) + 2 a_2 = 4\,\mathcal{F}(0) + 2\,\mathcal{F}(-1).$$

Equality requires every $c_{jl} ∈ \{-1, 0\}$, with two equal to $-1$ and four equal to 0: the square. ∎

*Remark.* For the pair function of an axisymmetric measure the theorem is a case of a known one, and it extends to every $n$. By `occupancy-covariance-kernel.md` §9 every derivative of positive order of $\mathcal{F}$ in $c$ is positive, so $\mathcal{F}$, as a function of the squared chord $2 - 2c$ of the unit circle, is strictly completely monotonic on $(0, 4]$ up to an additive constant. The regular polygons are sharp configurations of the circle (Cohn and Kumar 2007, Table 1), and their Theorem 1.2 gives the regular polygon of $n$ longitudes as the only minimizer up to rotation and reflection. The proof above uses the signs of the first three derivatives alone.

*Consequences.*

- p2 with the four cone points on one parallel: the square of longitudes is the best arrangement, for every axisymmetric measure without atoms at the poles. On the equator this is Peirce's configuration, which is therefore optimal among p2 configurations with all four cone points on the equator, under the occupancy measure of every inclination and under any mixture of them.
- p3 with the three cone points on one parallel: the regular triangle. The same holds for three equal-weight cone points on one parallel together with further cone points at the poles, whose pair terms do not depend on longitude; Lee's vertex-up configuration is of this form.
- The theorem fixes the longitudes at a prescribed common latitude. It does not choose the latitude, and it says nothing when the latitudes differ.

**Fixed distinct latitudes.** For fixed ordinates $t_j$ and weights, the part of the variance that depends on longitude is $\frac{1}{2} \sum_{j<l} α_j α_l\,\mathbb{E}\,\mathcal{F}_{R_{jl}}(g_{jl})$, a strictly convex function of the entries $g_{jl} = \mathbf{u}_j·\mathbf{u}_l$ of the Gram matrix $\mathbf{G}$ of the longitudes. The longitudes are the matrices $\mathbf{G} \succeq 0$ with unit diagonal and rank at most 2. Without the rank condition the feasible set is convex and compact, and the minimizer is unique. It is singular: at a positive definite $\mathbf{G}$ a small decrease of all off-diagonal entries stays feasible and lowers every term. For three cone points the minimizer therefore has rank at most 2, the relaxation is exact, and the optimal longitudes are unique up to rotation and reflection; they may coincide for some of the points, which has to be checked against the requirement of distinct cone points. For four cone points the relaxation can have rank 3 and then gives only a lower bound: at equal latitudes and weights its minimizer has all $g_{jl} = -\frac{1}{3}$, the regular simplex, with value $6\,\mathcal{F}(-\frac{1}{3}) < 4\,\mathcal{F}(0) + 2\,\mathcal{F}(-1)$.

**Two rings.** Let four cone points of equal weight lie two on each of two parallels, each pair on opposite meridians, with a twist $ψ$ between the meridians of the two rings. The four pair terms across the rings contribute a positive multiple of $2\,\mathcal{F}(\cos ψ) + 2\,\mathcal{F}(-\cos ψ)$, with $\mathcal{F}$ the cross-ring function. By strict convexity this is smallest exactly at $\cos ψ = 0$: the rings are best placed at right angles, whatever the two latitudes.

## 3. The two-ring family through Peirce's square

Take p2, all weights $\frac{1}{2}$, and $μ_i$ for a non-equatorial and non-polar orbit; write $\mathcal{V}_s(A) = σ_{μ_i}(k_A)^2 = \frac{1}{16} \sum_{j,l} K(A_j, A_l)$. Consider the configurations, given as (ordinate, longitude),

$$(t, 0°), \quad (-t, 90°), \quad (t, 180°), \quad (-t, 270°).$$

At $t = 0$ this is Peirce's square, and at $\tanh t = \frac{1}{\sqrt{3}}$ the regular tetrahedron with a two-fold axis along the Earth's axis, Lee edge-up. Write $A_{\mathrm{r}}(t)$ for this configuration. Along the family, with $\mathcal{D}_i(t) = K(t, t, 0)$ the diagonal,

$$F_s(t) := \mathcal{V}_s(A_{\mathrm{r}}(t)) = \tfrac{1}{4} \big[\mathcal{D}_i(t) + K(t, t, π) + 2 K(t, -t, \tfrac{π}{2})\big],$$

an even function of $t$.

**Derivatives at the equator.** With $Z = \lvert \sin U \rvert$, $h_0 = \frac{1}{π s}$ and $M(s) = \mathbb{E} \ln(1 + sZ)$ as in `kernel-diagonal.md` §5, and $R = e^{-2\lvert T \rvert}$ for two cone points on the equator, put

$$P_{90} = \mathbb{E}\,\mathcal{P}_R(\tfrac{π}{2}) = \mathbb{E} \tanh 2\lvert T \rvert = \mathbb{E}\,\frac{2sZ}{1 + s^2 Z^2}, \qquad P_{180} = \mathbb{E}\,\mathcal{P}_R(π) = \mathbb{E} \tanh \lvert T \rvert = \frac{2s}{π},$$

so $0 < P_{180} < P_{90} < 1$. For two cone points on the equator at longitude difference $λ_{ab} ≠ 0$,

$$\partial_{t_a}^2 K = -2 h_0 M + 4 h_0 \ln\lvert 1 - e^{\mathrm{i}λ_{ab}} \rvert + \mathbb{E}\,\mathcal{P}_R(λ_{ab}) - 1, \qquad \partial_{t_a} \partial_{t_b} K = \mathbb{E}\,\mathcal{P}_R(λ_{ab}).$$

The second is the mixed derivative of `occupancy-covariance-kernel.md` §9 with $ε_a = ε_b$ and $m_a = m_b = 0$. For the first, the zonal part is $\partial_{t_a} \operatorname{Cov}[ε_a, f_{t_b}] = 2 h_i(t_a)\,\big(f_{t_b}(t_a) - \mathbb{E} f_{t_b}\big) = -2 h_0 M$ at the equator. The azimuthal first derivative is $2\,\mathbb{E}\big[ε_a \operatorname{Re} \ln(1 - R e^{\mathrm{i}λ_{ab}})\big]$; differentiating again, the moving sign change contributes $4 h_0 \ln\lvert 1 - e^{\mathrm{i}λ_{ab}} \rvert$, the value at $T = t_a$ where $R = 1$, and the rest contributes $\mathbb{E}[\mathcal{P}_R - 1]$. The density is smooth near the equator (`kernel-diagonal.md` §5).

**Second variation along the family.** The second derivative of $K(t, t, π)$ in $t$ is $2(\partial_{t_a}^2 + \partial_{t_a} \partial_{t_b}) K$ and that of $K(t, -t, \frac{π}{2})$ is $2(\partial_{t_a}^2 - \partial_{t_a} \partial_{t_b}) K$. With $κ = -2 + 4 h_0 [2 \ln(4s) - M]$, the curvature of the diagonal at the equator (`kernel-diagonal.md` §5), the terms in $P_{90}$ cancel and

$$Λ(s) = F_s''(0) = -2 + \frac{2 \ln(16 s) - 4 M(s)}{π s} + \frac{2s}{π}.$$

*Theorem.* $Λ$ has exactly two zeros $s_- < s_+$ in $(0, 1)$, both simple; $Λ > 0$ between them and $Λ < 0$ outside. $s_- < \frac{1}{4} < s_+$.

*Proof.* $\mathcal{J}(s) = π s\,Λ(s) = 2 \ln(16 s) - 4 M(s) - 2π s + 2 s^2$ has $\mathcal{J}'''(s) = \frac{4}{s^3} - 8\,\mathbb{E}\frac{Z^3}{(1 + sZ)^3} ≥ \frac{4}{s^3} - \frac{8}{(1 + s)^3} > 0$, so $\mathcal{J}'$ is strictly convex. $\mathcal{J}'(0^+) = +\infty$ and $\mathcal{J}'(1) = 6 - 2π - 4 M'(1) < 0$; a strictly convex function with these end values has exactly one zero, so $\mathcal{J}$ increases strictly and then decreases strictly. $\mathcal{J}(0^+) = -\infty$. From $M(s) ≤ \frac{2s}{π}$, $\mathcal{J}(\frac{1}{4}) ≥ 2 \ln 4 - \frac{2}{π} - \frac{π}{2} + \frac{1}{8} > 0$. From $\ln(1 + Z) ≥ Z \ln 2$, $M(1) ≥ \frac{2 \ln 2}{π}$ and $\mathcal{J}(1) ≤ 8 \ln 2\,(1 - \frac{1}{π}) - 2π + 2 < 0$. ∎

## 4. The Hessian at the square

Use the eight coordinates $t_j$, $λ_j$ of the four cone points, at $t_j = 0$, $λ_j = j \cdot 90°$. The square is a stationary point of $F_s$: reflection in the equator removes the derivatives in the $t_j$, and the derivatives in the $λ_j$ cancel between the two neighbours and vanish for the opposite point. The same reflection removes the block of mixed latitude–longitude second derivatives. By the symmetry of the square both remaining blocks are symmetric circulant matrices, with first rows

$$\text{latitude: } \tfrac{1}{16}\big(4Λ + 4 P_{90} - 2 P_{180},\ 2 P_{90},\ 2 P_{180},\ 2 P_{90}\big),$$

$$\text{longitude: } \tfrac{1}{8}\big(3 - 2 P_{90} - P_{180},\ -(1 - P_{90}),\ -(1 - P_{180}),\ -(1 - P_{90})\big).$$

The longitude block follows from $\partial_θ^2\,\mathbb{E}\,Φ_R = 1 - \mathbb{E}\,\mathcal{P}_R$; it is a weighted graph Laplacian with positive weights. The eigenvectors of both blocks are $(1,1,1,1)$, $(1,0,-1,0)$, $(0,1,0,-1)$ and $(1,-1,1,-1)$.

| block | mode | eigenvector | eigenvalue | multiplicity |
|---|---|---|---|---|
| latitude | common shift | (1, 1, 1, 1) | $\frac{1}{4} (Λ + 2 P_{90})$ | 1 |
| latitude | tilt | (1, 0, −1, 0), (0, 1, 0, −1) | $\frac{1}{4} (Λ + P_{90} - P_{180})$ | 2 |
| latitude | alternating | (1, −1, 1, −1) | $\frac{1}{4} Λ$ | 1 |
| longitude | common rotation | (1, 1, 1, 1) | 0 | 1 |
| longitude | opposite pairs | (1, 0, −1, 0), (0, 1, 0, −1) | $\frac{1}{4} (2 - P_{90} - P_{180})$ | 2 |
| longitude | alternating | (1, −1, 1, −1) | $\frac{1}{2} (1 - P_{90})$ | 1 |

The eigenvalues are for unit eigenvectors; the alternating latitude direction is the tangent of the family of §3, and its vector has squared length 4. Since $P_{90} > P_{180} > 0$, the alternating latitude eigenvalue is the smallest of the latitude block, and the longitude eigenvalues other than the rotation are positive.

*Theorem.* Modulo a common rotation in longitude, Peirce's square is a nondegenerate strict local minimum of $F_s$ exactly for $s_- < s < s_+$. For $s < s_-$ and for $s > s_+$ it is a saddle. At $s_\pm$ the Hessian has, besides the rotation, exactly one null direction, the alternating one.

The alternating direction lowers and raises the cone points alternately around the equator, toward the two-ring family. §5 and §6 determine what happens at $s_\pm$ beyond second order.

**Mean over a fleet.** For satellites $j = 1, \ldots, n$ with $0 < s_j < 1$ and $σ_j = \sqrt{F_{s_j}}$ at the square, the Hessian of $σ_j$ at a stationary point is that of $F_{s_j}$ divided by $2σ_j$. The mean $\frac{1}{n} \sum_j σ_j$ therefore has the same eigenvectors, the same order within the latitude block and positive longitude eigenvalues, and its second derivative along the family is

$$Λ_{\mathrm{fleet}} = \frac{1}{2n} \sum_j \frac{Λ(s_j)}{σ_j}.$$

The square is a strict local minimum of the mean modulo rotation if $Λ_{\mathrm{fleet}} > 0$ and is not a local minimum if $Λ_{\mathrm{fleet}} < 0$. This is not the variance under a pooled measure, and the maximum over the fleet, which is not smooth, is not covered.

**Values.** Floating-point evaluations of the formulas.

| quantity | value |
|---|---|
| $s_-$, $s_+$ | 0.0930586369479, 0.6943850481663 |
| effective inclinations | 5.3395928707°, 43.9782337330° |
| zero of the common-shift eigenvalue | 5.0783982534° |
| zeros of the tilt eigenvalue | 5.2677349305°, 70.6163547450° |

Only the count for $Λ$ is proved; the zeros of the other two eigenvalues are those found on a scan of 1000 intervals in $s$. On that scan the number of negative eigenvalues is 4 below 5.08°, 3 up to 5.27°, 1 up to 5.34°, 0 up to 43.98°, 1 up to 70.62° and 3 above.

| ι [°] | 3 | 10 | 20 | 30 | 43 | 45 | 60 | 82.6 |
|---|---|---|---|---|---|---|---|---|
| Λ | −4.920 | 1.097 | 0.663 | 0.280 | 0.0133 | −0.0131 | −0.138 | −0.198 |

The values for the fleet of `report.md` §7 are in `report.md` §7.2: $Λ_{\mathrm{fleet}} = -0.0320$, so that Peirce's configuration is a stationary point of the occupancy objective $F_{\mathrm{mean}}$ and not a local minimum of it.

## 5. Fourth variation along the family

*Claim.* For a non-equatorial and non-polar orbit, $F_s(t)$ is smooth and even near $t = 0$, jointly smooth in $(s, t)$, and

$$F_s(t) = F_s(0) + \tfrac{1}{2} Λ(s)\,t^2 + \tfrac{1}{24} Γ(s)\,t^4 + O(t^6), \qquad Γ(s) = -24 h_0^2 + 22 h_0 + h_2 \big[2 \ln(16 s) - 4 - 4 M(s)\big] - \frac{4s}{π} + \frac{8 s^3}{3π},$$

with $h_2 = h_i''(0) = h_0\,(s^{-2} - 2)$.

*Proof.* The family has four kinds of terms. Write $m = \max(\lvert T \rvert, \lvert t \rvert)$ and $g_θ(r) = \operatorname{Re} \mathrm{Li_2}(e^{-2r + \mathrm{i}θ})$ for $r ≥ 0$.

Zonal terms. The zonal parts of the three kernels add up to $\frac{1}{4} \operatorname{Var}[f_t + f_{-t}]$, and $\lvert T - t \rvert + \lvert T + t \rvert = 2m$, so the whole zonal contribution is $\operatorname{Var}[m - \ln\cosh T]$. For $t ≥ 0$ put $x = \lvert T \rvert$, with density $2 h_i(x)$, $f_0 = x - \ln\cosh x$ and $δ = (t - x)^{+}$, so that $m = x + δ$ and the change from $t = 0$ is $2 \operatorname{Cov}[f_0, δ] + \operatorname{Var}[δ]$. With $h_i(x) = h_0 + \frac{1}{2} h_2 x^2 + \ldots$ and $f_0 = x - \frac{1}{2} x^2 + O(x^4)$: $\mathbb{E}\,δ = h_0 t^2 + \frac{1}{12} h_2 t^4$, $\mathbb{E}\,δ^2 = \frac{2}{3} h_0 t^3 + O(t^5)$ and $\mathbb{E}[f_0 δ] = \frac{1}{3} h_0 t^3 - \frac{1}{12} h_0 t^4 + O(t^5)$, so the change is

$$-2 M h_0\,t^2 + \tfrac{4}{3} h_0\,t^3 - \big[h_0^2 + \tfrac{1}{6} (h_0 + M h_2)\big]\,t^4 + O(t^5).$$

Azimuthal term of the diagonal. Its fourth derivative at 0 is $8 h_2 [\ln(4s) - 2]$ (`kernel-diagonal.md` §5); with the weight $\frac{1}{4}$ it contributes $2 h_2 [\ln(4s) - 2]$ to $Γ$.

Opposite points of a ring. The azimuthal term of $K(t, t, π)$ is $2\,\mathbb{E}\,g_π(\lvert T - t \rvert)$, a convolution of $h_i$ with the even function $g_π(\lvert r \rvert)$. On $r > 0$, $g_π' = 2 \ln(1 + e^{-2r})$, $g_π'' = 2(\tanh r - 1)$, $g_π''' = 2 \operatorname{sech}^2 r$ and $g_π'''' = -4 \tanh r \operatorname{sech}^2 r$; the first and third derivatives of the even extension jump at 0 by $2 g_π'(0) = 4 \ln 2$ and $2 g_π'''(0) = 4$. With the cutoff argument of `kernel-diagonal.md` §5, the fourth derivative of the convolution at 0 is $\int g_π''''(\lvert T \rvert)\,h_i\,dT + 4 h_0 + 4 \ln 2\,h_2 = -4\,\mathbb{E}\big[\lvert X \rvert (1 - X^2)\big] + 4 h_0 + 4 h_2 \ln 2$. With the factor 2 and the weight $\frac{1}{4}$ the contribution to $Γ$ is $2 h_0 + 2 h_2 \ln 2 - 2\,\mathbb{E}[\lvert X \rvert (1 - X^2)]$, and $\mathbb{E}[\lvert X \rvert (1 - X^2)] = \frac{2s}{π} - \frac{4 s^3}{3π}$.

Pairs across the rings. Here $R = e^{-2m}$, and the azimuthal term of $K(t, -t, \frac{π}{2})$ is $2\,\mathbb{E}\,g_{π/2}(m)$. For $t ≥ 0$ its change from $t = 0$ is $4 \int_0^{t} h_i(x)\,[g_{π/2}(t) - g_{π/2}(x)]\,dx$. Since $g_{π/2}'(r) = \ln(1 + e^{-4r})$ and $g_{π/2}''(r) = 2(\tanh 2r - 1)$, the derivatives of $g_{π/2}$ at 0 of orders 1 to 4 are $\ln 2$, $-2$, 4 and 0, and the change is

$$2 h_0 \ln 2\,t^2 - \tfrac{8}{3} h_0\,t^3 + \big(2 h_0 + \tfrac{1}{6} h_2 \ln 2\big)\,t^4 + O(t^5).$$

With the weight $\frac{1}{2}$ it contributes $24 h_0 + 2 h_2 \ln 2$ to $Γ$.

Sum. The cubic terms $\frac{4}{3} h_0 t^3$ and $\frac{1}{2} \cdot (-\frac{8}{3} h_0 t^3)$ cancel. The coefficients of $t^4$, multiplied by 24, add up to $(-24 h_0^2 - 4 h_0 - 4 M h_2) + 2 h_2 [\ln(4s) - 2] + \big(2 h_0 + 2 h_2 \ln 2 - \frac{4s}{π} + \frac{8s^3}{3π}\big) + (24 h_0 + 2 h_2 \ln 2)$, which is $Γ$.

Smoothness. The zonal term alone and the cross term alone are functions of $\lvert t \rvert$ with a cubic cusp. For an odd analytic $φ$, $\mathbb{E}\,φ(m) = \mathbb{E}\,φ(\lvert T \rvert) + 2 \int_0^{\lvert t \rvert} h_i(x)\,[φ(\lvert t \rvert) - φ(x)]\,dx$ is an even analytic function of $t$ near 0, because $h_i$ is even and analytic there; the same holds for $\mathbb{E}[φ(m)\,ψ(T)]$ with $ψ$ even and analytic. For $φ(m) = m^2$ it does not hold. Now $g_{π/2}(r) = g_{π/2}(0) - r^2 + (\text{odd analytic})$, so the cross term is $-\mathbb{E}\,m^2$ plus an even analytic function of $t$, and the zonal term is $\mathbb{E}\,m^2 - 2\,\mathbb{E}[m \ln\cosh T] - (\mathbb{E}\,m)^2 + \ldots$, in which only $\mathbb{E}\,m^2$ fails to be even analytic. The two occurrences of $\mathbb{E}\,m^2$ cancel exactly. The two convolution terms are smooth near 0 and even. All four arguments are locally uniform in $s$. ∎

No statement is made at the turning latitude or in the equatorial and polar limits.

| ι [°] | 10 | 20 | 30 | 43.98 | 60 | 82.6 |
|---|---|---|---|---|---|---|
| Γ | −175.97 | −9.083 | 2.580 | 4.421 | 4.399 | 4.265 |

## 6. The two critical inclinations

At a zero $s_c$ of $Λ$, $2 \ln(16 s_c) - 4 M(s_c) = 2π s_c - 2 s_c^2$, and the expectation drops out of $Γ$:

$$Γ(s_c) = -24 h_0^2 + 22 h_0 + h_2\,(2π s_c - 2 s_c^2 - 4) - \frac{4 s_c}{π} + \frac{8 s_c^3}{3π}.$$

*Claim.* $0.09 < s_- < 0.10$ and $0.69 < s_+ < 0.70$; $Γ(s_-) < 0$ and $Γ(s_+) > 0$.

*Proof.* The brackets follow from the signs of $\mathcal{J}$ at the four end points, $\mathcal{J}(0.09) < 0 < \mathcal{J}(0.10)$ and $\mathcal{J}(0.69) > 0 > \mathcal{J}(0.70)$, together with the theorem of §3 that $\mathcal{J}$ has exactly two zeros. The four signs are established by interval arithmetic (§9): $M(s) = \sum_{k ≥ 1} (-1)^{k+1} s^k\,\mathbb{E}[Z^k]/k$ is an alternating series with decreasing terms, enclosed between consecutive partial sums, and $\mathbb{E}[Z^k]$ is a rational number for even $k$ and a rational multiple of $\frac{2}{π}$ for odd $k$. On the lower bracket $h_0 > 3$, so $-24 h_0^2 + 22 h_0 < 0$; $h_2 > 0$ and $2π s - 2s^2 - 4 < 0$; and $-\frac{4s}{π} + \frac{8s^3}{3π} < 0$. On the upper bracket $0.45 < h_0 < 0.47$, $0 < h_2 < 0.1$, $2π s - 2 s^2 - 4 > -4$ and $-\frac{4s}{π} + \frac{8s^3}{3π} > -2$, so $Γ(s_+) > -24 \cdot 0.47^2 + 22 \cdot 0.45 - 0.4 - 2 = 2.1984$. ∎

The enclosure of the four signs is computer-assisted; the rest is by hand.

*Theorem.* Near $(s_c, 0)$, for $s_c = s_-$ and for $s_c = s_+$, the stationary points of $F_s(t)$ are $t = 0$ and, for $s > s_c$ only, a pair

$$\pm t_c(s) = \pm \sqrt{\frac{-6\,Λ'(s_c)\,(s - s_c)}{Γ(s_c)}} + O\big(\lvert s - s_c \rvert^{3/2}\big),$$

with $F_s''(\pm t_c) = -2Λ(s) + O\big((s - s_c)^2\big)$ and $F_s(\pm t_c) - F_s(0) = -\frac{3\,Λ(s)^2}{2\,Γ(s_c)} + O\big(\lvert s - s_c \rvert^3\big)$. At $s_-$ the pair are maxima of the family with a larger variance than the square. At $s_+$ they are minima of the family with a smaller variance than the square.

*Proof.* As in `kernel-diagonal.md` §5: $F_s'(t)/t = Λ(s) + \frac{1}{6} Γ(s)\,t^2 + O(t^4)$ is smooth and even in $t$, its derivative in $s$ at $(s_c, 0)$ is $Λ'(s_c) ≠ 0$ because the zeros of $Λ$ are simple, and the implicit function theorem gives the zero set as $s = s_c - \frac{Γ(s_c)}{6 Λ'(s_c)}\,t^2 + O(t^4)$. At $s_-$, $Λ' > 0$ and $Γ < 0$; at $s_+$, $Λ' < 0$ and $Γ > 0$; in both cases the coefficient of $t^2$ is positive. On the branch $Λ = -\frac{1}{6} Γ t^2 + O(t^4)$, which gives the curvature and the difference of the variances. ∎

Both pairs appear on the side of higher inclination. The two signs of $t$ give the same configuration up to a quarter turn in longitude and relabelling.

**All eight coordinates.** Fix the common rotation, for instance by requiring the longitude displacements to sum to zero. The map that sends point $j$ to point $j + 1$, turns by $-90°$ and reflects in the equator leaves $F_s$ invariant, and in this slice its fixed points are exactly the configurations of the family. The gradient of an invariant function at a fixed point lies in the fixed subspace, so every stationary point of $F_s(t)$ is a stationary point of $F_s$ in all eight coordinates. At $s_\pm$ the Hessian of the square is positive on the complement of the family direction and of the rotation, by the table of §4 with $Λ = 0$, and remains so nearby; the gradient across the family vanishes along the whole family. Hence:

*Theorem.* Modulo rotation in longitude:

- at $s_+$ the square is a degenerate strict local minimum, and for $s$ slightly above $s_+$ the two-ring configurations $\pm t_c(s)$ are nondegenerate strict local minima of $F_s$, with a smaller variance than the square, which is a saddle;
- at $s_-$ the square is not a local minimum, and for $s$ slightly above $s_-$ the configurations $\pm t_c(s)$ are saddles with exactly one negative direction, with a larger variance than the square, which is a strict local minimum;
- the square is a strict local minimum of $F_s$ exactly for $s_- < s ≤ s_+$.

The transition at $s_+$ is a supercritical pitchfork and the one at $s_-$ a subcritical one. The statements are local in $s$ and in the configuration; where the branches go, and which configuration is globally optimal, is open.

| quantity | at $s_-$ | at $s_+$ |
|---|---|---|
| $s_c$ | 0.0930586369479 | 0.6943850481663 |
| effective inclination | 5.3395928707° | 43.9782337330° |
| $Γ(s_c)$ | −1538.0138887 | 4.4213574120 |
| $dΛ/dι$, per radian | 44.97866256 | −0.75621578 |
| $t_c / \sqrt{ι - ι_c}$, $ι$ in radians | 0.418888816 | 1.013026206 |
| latitude of the rings, to leading order, $ι$ in degrees | $3.1708°\,\sqrt{ι - ι_-}$ | $7.6680°\,\sqrt{ι - ι_+}$ |

The interval in which the lower branch has exactly one negative direction is short. Along it the two tilt eigenvalues, which are $\frac{1}{4} (P_{90} - P_{180}) = 0.0146$ at the square at $s_-$, decrease: the branch has one negative eigenvalue at $ι_- + 0.03°$ and three, the tilt pair among them, at $ι_- + 0.05°$ (§9). These are numerical observations about secondary changes on an unstable branch.

## 7. The Hessian along the family

For the member of the family of §3 with ordinate $0 < t < β$, write $m = \max(\lvert T \rvert, t)$ and $p = \mathbb{P}(\lvert T \rvert < t) = \frac{2}{π} \arcsin\frac{\tanh t}{s}$, and let $ε_\pm = \operatorname{sgn}(\pm t - T)$, $R_{\mathrm{s}} = e^{-2\lvert T - t \rvert}$ for two points of a ring and $R_{\mathrm{c}} = e^{-2m}$ for two points across the rings, and

$$P_{\mathrm{s}} = \mathbb{E}\,\mathcal{P}_{R_{\mathrm{s}}}(π) = \mathbb{E} \tanh\lvert T - t \rvert, \qquad P_{\mathrm{c}} = \mathbb{E}\,\mathcal{P}_{R_{\mathrm{c}}}(\tfrac{π}{2}) = \mathbb{E} \tanh 2m,$$

$$S = P_{\mathrm{s}} - p^2, \qquad C = \mathbb{E}\big[ε_+ ε_-\,\mathcal{P}_{R_{\mathrm{c}}}(\tfrac{π}{2})\big] + p^2, \qquad a = 1 - P_{\mathrm{c}}, \qquad b = 1 - P_{\mathrm{s}}, \qquad Q = 2\,\mathbb{E}\Big[ε_+\,\frac{R_{\mathrm{c}}}{1 + R_{\mathrm{c}}^2}\Big] = p \operatorname{sech} 2t,$$

and $\ell = \frac{1}{4} F_s''(t)$, a quarter of the second derivative in $t$ of the variance $F_s(t)$ along the family (§3). The claim below takes $\ell$ as given; at $t = 0$ it is $\frac{1}{4} Λ$. $S$ and $C$ are the mixed derivatives $\partial_{t_a} \partial_{t_b} K$ of `occupancy-covariance-kernel.md` §9 for the two kinds of pairs, since $\mathbb{E}\,ε_\pm = \pm p$; $a$ and $b$ are positive.

*Claim.* In the coordinates $u_j = (-1)^j\,δt_j$ and $δλ_j$, the Hessian of $F_s$ at the member $t$ of the family has circulant blocks: the latitude block with entries $-\frac{1}{8} C$ between neighbours, $\frac{1}{8} S$ between opposite points and row sum $\ell$; the longitude block a graph Laplacian with weights $\frac{1}{8} a$ between neighbours and $\frac{1}{8} b$ between opposite points; and the mixed block with entries $\pm\frac{1}{8} Q$ between neighbours, of opposite signs for the two neighbours, and 0 otherwise. Its eigenvalues are

| mode | eigenvalue | multiplicity |
|---|---|---|
| common rotation in longitude | 0 | 1 |
| ring separation, along the family | $\ell$ | 1 |
| common shift in latitude | $\ell + \frac{1}{2} C$ | 1 |
| relative twist of the rings | $\frac{1}{2} a$ | 1 |
| tilt coupled with longitude | the eigenvalues of $H_{\mathrm{tilt}}$ | 2 each |

$$H_{\mathrm{tilt}} = \begin{pmatrix} \ell + \frac{1}{4} (C - S) & \frac{1}{4} Q \\ \frac{1}{4} Q & \frac{1}{4} (a + b) \end{pmatrix}.$$

*Proof.* The map of §6, point $j$ to point $j + 1$ with a quarter turn and the reflection in the equator, leaves the member fixed and acts on $(u, δλ)$ as a cyclic shift, so all three blocks are circulant. Off the diagonal the entries of the latitude block are $\frac{2}{16}$ times the mixed derivatives of the kernel, $\pm C$ and $S$, with the sign of $u$; the row sum is $\ell$ because the family is the direction $(1, 1, 1, 1)$ of $u$, of squared length 4. The longitude block is $\frac{1}{8} (1 - \mathbb{E}\,\mathcal{P}_R)$ times the Laplacian of each pair (§4). For the mixed block, $\partial_{t_a} \partial_θ Φ_R = 2 ε_a R \sin θ / (1 - 2R \cos θ + R^2)$, which vanishes at $θ = π$, equals $\pm 2 ε_a R/(1 + R^2)$ at $θ = \pm\frac{π}{2}$, and cancels on the diagonal between the two neighbours; the contributions with $\lvert T \rvert > t$ cancel by the symmetry of $T$. The Fourier vectors $(1,1,1,1)$, $(1,-1,1,-1)$, $(1,0,-1,0)$, $(0,1,0,-1)$ diagonalize the latitude and longitude blocks; the mixed block vanishes on the first two and couples the last two in pairs. ∎

At $t = 0$: $Q = 0$, $C = P_{90}$, $S = P_{180}$ and $\ell = \frac{1}{4} Λ$, the table of §4. At a stationary point of the family, positive definiteness modulo rotation is

$$\ell > 0, \qquad \ell + \tfrac{1}{2} C > 0, \qquad \big[\ell + \tfrac{1}{4} (C - S)\big]\,\tfrac{1}{4} (a + b) - \tfrac{1}{16} Q^2 > 0,$$

the twist eigenvalue being positive always. This decides nondegenerate strict local minimality; a vanishing eigenvalue needs higher order. The formulas are for $0 < t < β$; at the turning latitude $F_s''$ need not exist.

**Bounded forms.** Since $ε_+ ε_- = -1$ exactly for $\lvert T \rvert < t$, $C = P_{\mathrm{c}} - 2 p \tanh 2t + p^2$. Let $y = \tanh t = s \sin ω$, so that $p = \frac{2ω}{π}$, and for $0 ≤ x ≤ 1$ let $R_1 = s \sin(ω x)$ and $R_2 = s \sin\big(ω + (\frac{π}{2} - ω) x\big)$. Pairing the two signs of $X$ in $\tanh\lvert T - t \rvert = \frac{\lvert X - y \rvert}{1 - X y}$,

$$P_{\mathrm{s}} = p \int_0^1 \frac{y\,(1 - R_1^2)}{1 - R_1^2 y^2}\,dx + (1 - p) \int_0^1 \frac{R_2\,(1 - y^2)}{1 - R_2^2 y^2}\,dx, \qquad P_{\mathrm{c}} = p \tanh 2t + (1 - p) \int_0^1 \frac{2 R_2}{1 + R_2^2}\,dx,$$

with $\tanh 2t = \frac{2y}{1 + y^2}$ and $\operatorname{sech} 2t = \frac{1 - y^2}{1 + y^2}$. The integrands are bounded for all $0 < s ≤ 1$ and $y < 1$.

**A criterion.** Let

$$\mathfrak{D} = (4\ell + C - S)(a + b) - Q^2 = 16 \det H_{\mathrm{tilt}}.$$

$P_{\mathrm{c}} ≥ \tanh 2t$ gives $C ≥ (1 - 2p) \tanh 2t + p^2$, which is positive for $p < \frac{1}{2}$. Hence at a stationary point of the family with $\ell > 0$ and $p < \frac{1}{2}$ the common-shift eigenvalue is positive, and the member is a nondegenerate strict local minimum modulo rotation exactly when $\mathfrak{D} > 0$; the lower-right entry of $H_{\mathrm{tilt}}$ is positive, and its smaller eigenvalue is then at least $\det H_{\mathrm{tilt}} / \operatorname{tr} H_{\mathrm{tilt}} = \frac{\mathfrak{D}}{4\,(4\ell + C - S + a + b)}$.

**The polar orbit.** For $s = 1$ the density of $T$ is $\frac{1}{π} \operatorname{sech} T$, smooth on the whole line with exponential tails, and every $t > 0$ is inside the band. The derivation of the claim uses the density through its smoothness at $\pm t$ and through expectations of bounded functions of $T$, so the claim and the bounded forms hold for the polar orbit with $β = \infty$. The eigenvalues agree with central differences of the kernel quadrature there (§9).

## 8. Evaluation

`numerics/conformal/checks/occupancy_square.py` holds the closed forms of §3 to §6 and evaluates the configuration variance of a p2 configuration through the kernel quadrature `numerics/conformal/checks/occupancy_kernel.py` (described in `occupancy-covariance-kernel.md` §10). `numerics/conformal/checks/occupancy_pair.py` evaluates $\mathcal{F}$ for §2. `numerics/conformal/checks/occupancy_tworing.py` evaluates the quantities of §7 by adaptive quadrature in the phase $U$, on open pieces split at 0 and at the phases of $\pm t$; the same module evaluates the variance of the family for `two-ring-family.md`. `numerics/conformal/checks/occupancy_square_brackets.py` evaluates $\mathcal{J}$ and the critical form of $Γ$ in interval arithmetic (mpmath, 40 digits), with rational end points for $s$ and 60 and 61 terms of the alternating series for $M$.

## 9. Validation

**Longitudes.** From `numerics/conformal/checks/occupancy_pair_check.py`, which writes `occupancy_pair_check.log`.

| check | result |
|---|---|
| equal latitudes, 6 cases: three longitudes on a 1° grid and 30 local searches | smallest value equals $3\,\mathcal{F}(-\frac{1}{2})$ to eight decimals |
| same: four longitudes on a 3° grid and 60 local searches | smallest value equals $4\,\mathcal{F}(0) + 2\,\mathcal{F}(-1)$ to eight decimals |
| same: $\mathcal{F} - Π$ on 1440 values of $c$ | nonnegative to rounding, smallest −4e-17 |
| same: $6\,\mathcal{F}(-\frac{1}{3})$ against the square | lower by 0.038 to 0.138 |

**The square.** `numerics/conformal/checks/occupancy_square_check.py` writes `occupancy_square_check.log`.

| check | result |
|---|---|
| two rings at latitudes (20°, −20°), (10°, 55°), (0°, 40°): variance on twists 0°, 5°, …, 180° | smallest at 90° in each case |
| $Λ$ against second differences of the variance along the family, 7 inclinations from 5.74° to 82.6°, steps 8e-3 and 4e-3 extrapolated | within 4.0e-6 at 5.74°, within 2.1e-7 elsewhere |
| $\mathcal{J}'''$ on 200 values of $s$; the bounds on $\mathcal{J}(\frac{1}{4})$, $\mathcal{J}(1)$ | smallest 3.47, lower bound 3.00; 0.745 ≥ 0.690; −0.630 ≤ −0.503 |
| full 8 × 8 Hessian of the variance at the square by extrapolated central differences of the kernel quadrature, at 10°, 30°, 60°, 82.6°, against the two circulant blocks | within 4.7e-8 at 10°, within 1.1e-10 elsewhere; mixed block 0; gradient below 3e-15; rotation vector annihilated within 3.3e-11 |
| its eight eigenvalues against the table of §4 | six decimals |
| $Λ_{\mathrm{fleet}}$ against second differences of the mean of σ over the fleet | −0.031983 against −0.031983 |
| $Γ$ against fourth differences $(2\,F_s(2h) - 8\,F_s(h) + 6\,F_s(0))/h^4$ of the variance along the family, extrapolated from two steps, at $ι_-$, 10°, 20°, 30°, $ι_+$, 60°, 82.6° | relative difference at most 3.4e-4, at 20°; 5.7e-5 at $ι_-$ and 1.1e-5 at $ι_+$ |
| $Γ(s_\pm)$ against the critical form | 10 decimals |
| $F_s(h) - F_s(-h)$ at $h = 0.01$, 20° and 60° | 0 |
| family next to $ι_+$, at $ι_+ + Δ$, $Δ$ = 0.25°, 0.5°, 1°, 2°, 4°: position of the minimum against the leading order | ratios 0.99966, 0.99929, 0.99853, 0.99684, 0.99276 |
| same: difference of the variances against $-3Λ^2/(2Γ)$; curvature against $-2Λ$ | ratios 1.0039 to 1.0617; 0.9926 to 0.8947 |
| family next to $ι_-$, at $ι_- + Δ$, $Δ$ = 0.01°, 0.02°, 0.05°, 0.1°: position of the maximum against the leading order | ratios 1.00047, 1.00094, 1.00234, 1.00467 |
| same: difference of the variances; curvature | ratios 1.0050 to 1.0506; 1.0022 to 1.0206 |
| upper branch at $ι_+ + 0.5°$ and $ι_+ + 2°$: gradient in the eight coordinates, Hessian by central differences | gradient below 6e-8; no negative eigenvalue; the square at the same inclinations has one |
| lower branch at $ι_- + 0.01°$ and $+ 0.03°$: the same | gradient at most 8.0e-7; one negative eigenvalue; the square has none |
| lower branch at $ι_- + 0.05°$ and $+ 0.1°$: the same | gradient below 5e-6; three negative eigenvalues, the tilt pair at −0.0031 and −0.0206 |

**The Hessian along the family.** From `numerics/conformal/checks/occupancy_tworing_check.py`, which writes `occupancy_tworing_check.log`.

| check | result |
|---|---|
| Hessian of §7 against central differences of the kernel quadrature in the eight coordinates, step 2e-3, at six members: minima at 60° and 82.6°, maxima at 10° and 60°, and two members that are not stationary | eigenvalues within 1.4e-6 at four members and within 1.0e-3 at the two maxima; block entries $-\frac{1}{8} C$, $\frac{1}{8} S$, $\ell$, $-\frac{1}{8} a$, $-\frac{1}{8} b$, $\pm\frac{1}{8} Q$, in the notation of §7, to five or six decimals; $\ell$ is formed from a central difference of $F_s'$ |

At the two maxima the central differences are the less accurate side: the rings are 0.8° from the turning latitude at 60°, and at 10° the band is narrow.

From `numerics/conformal/checks/occupancy_tworing_stability_check.py`, which writes `occupancy_tworing_stability_check.log`:

| check | result |
|---|---|
| $P_{\mathrm{s}}$, $P_{\mathrm{c}}$ from the bounded forms against the expectations, and $C$ against $P_{\mathrm{c}} - 2 p \tanh 2t + p^2$, at $s$ = 0.3, 0.7, 0.9, 0.999, 1 and four phases | within 2.2e-16 |
| $C - [(1 - 2p) \tanh 2t + p^2]$ at the same points with $ω ≤ \frac{3}{4}$ | at least 0.029 |
| polar orbit, member with rings at 35.9033°: eigenvalues of §7 against central differences of the kernel quadrature, step 2e-3 | within 1.2e-7 |

**Brackets.** `numerics/conformal/checks/occupancy_square_brackets.py` writes `occupancy_square_brackets.log`.

| quantity | enclosure |
|---|---|
| $\mathcal{J}(0.09)$, $\mathcal{J}(0.10)$ | −0.041472994990, +0.086509911305, each within 1e-12 |
| $\mathcal{J}(0.69)$, $\mathcal{J}(0.70)$ | +0.01005875567, −0.01286134731, each within 2e-12 |
| critical form of $Γ$ over $0.09 ≤ s ≤ 0.10$ | [−1714.25, −1222.30] |
| critical form of $Γ$ over $0.69 ≤ s ≤ 0.70$ | [4.2542, 4.5887] |

The enclosures rest on the interval arithmetic of mpmath. They are not checked by a proof assistant.

## 10. Scope and open items

Proved: the optimal longitudes of three and of four equal-weight cone points on one parallel, the uniqueness and singularity of the relaxed optimum at fixed latitudes, the right angle between two rings; for p2 under $μ_i$, the second variation $Λ(s)$ at Peirce's square with its exactly two simple zeros, the Hessian there with its eigenvalues and their order, the fourth variation $Γ(s)$ with the smoothness and evenness of the reduced variance, the two local bifurcations with their directions, the stationarity of the branches in all eight coordinates, and the interval $s_- < s ≤ s_+$ of strict local minimality of the square, also in the form for the mean over a fleet; and the Hessian at every member of the two-ring family inside the band, with the criterion for local minimality by one determinant. The brackets for $s_\pm$, and with them the signs of $Γ(s_\pm)$, rest on interval arithmetic. Numerical: the zeros of the common-shift and tilt eigenvalues and the count of negative eigenvalues by inclination; all tabulated constants.

Not addressed:

- The variance of the two-ring family away from the square: `two-ring-family.md`.
- The globally optimal configuration with free latitudes, for p2 or any other signature, and for a fleet. For p2 and a single inclination, the notes `classification.md`, `mercator-limit.md` and `first-attainment.md` show where an optimal configuration exists; which configuration it is, is settled up to 51.17° (`identification.md`) and on an open interval about $s = \frac{23}{25}$ (`minimizers-at-23-25.md`), and open elsewhere. The oblique optimum of `report.md` §7.2 is a strict local minimum modulo rotation about the axis, computer-assisted (`fleet-optimum.md`); whether it is global is open, and it is not in the two-ring family. The question is stated in `open-questions.md` §2.
- The numbers of zeros of the common-shift and tilt eigenvalues of the square.
- The maximum over a fleet, which is not smooth.
- The assumptions of the occupancy measure are inherited: an ideal circular orbit, and no bound on the difference between a finite track and $μ_i$.

## 11. References

- H. Cohn and A. Kumar (2007). Universally optimal distribution of points on spheres. *Journal of the American Mathematical Society* 20, 99–148. https://doi.org/10.1090/S0894-0347-06-00546-7
