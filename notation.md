# Notation

The symbols that the main text and the supplements share, with the place that defines each, and the rules by which a symbol is written. A symbol that one supplement defines for its own proofs is in that supplement alone. The last section lists the letters that have a different meaning in different files or more than one in `report.md`.

## 1. Rules

**One symbol, one meaning in a file.** Inside one file a symbol has one meaning. A letter that is the variable of one formula, of an integral or of one paragraph may be used again in another place of the file with another value; a quantity with a name is not. `report.md`, which joins the subjects of the supplements, has letters with more than one named meaning, in the sections that §7 gives.

**No abbreviation that makes a second name.** A quantity with a name in the main text keeps that name in every file. Where an abbreviation would give a quantity a second name, or a letter a second meaning, the expression is written out: $\sec^2 φ$, $\arccos s$, $\operatorname{sgn}(y - X)$, $e^{-2\lvert T - t \rvert}$.

**Angles and differences of angles.** $θ$ is an angle, or the argument of a function of an angle such as $Φ_R(θ)$. A difference of two longitudes carries its pair as subscript: $λ_{ab} = λ_a - λ_b$, $λ_{jl}$, $λ_{bc}$. With three points in the band of latitudes of the track and $λ_1 = 0$ after a rotation, $θ = λ_2$ and $ψ = λ_3$ are longitudes (`mode-bounds.md` §5).

**The variance and its values.** Every value of the variance is $\mathcal{V}_s$ of something. The inclination is the subscript, as $s = \sin ι$ or as a value: $\mathcal{V}_s$, $\mathcal{V}_1$, $\mathcal{V}_{s_0}$, $\mathcal{V}_{83/100}$. A minimum or an infimum names its domain below the operator, and $\min$ is written where a minimizer exists in that domain:

| written | meaning |
|---|---|
| $\mathcal{V}_s(A)$ | the variance of $\ln k$ of the configuration $A$ |
| $\mathcal{V}_s(A_{\mathrm{M}})$ | the variance of Mercator |
| $\min_{\overline{\mathcal{C}}_4} \mathcal{V}_s$ | the minimum over the generalized configurations |
| $\inf_{\mathcal{C}_4} \mathcal{V}_s$ | the infimum over the p2 configurations; equal to the minimum above, and attained or not according to the inclination |
| $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$, $\inf_{\mathcal{C}_{\mathrm{r}}} \mathcal{V}_s$, $\inf_{\mathcal{C}_\triangle} \mathcal{V}_s$ | the minimum or infimum over a family |
| $\frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}})$ | a derivative in the inclination |

The variance along a family, as a function of the parameter of the family, has a name that is defined through $\mathcal{V}_s$: $F_s(t) = \mathcal{V}_s(A_{\mathrm{r}}(t))$ in the notes on the two-ring family, $F_s(t) = \mathcal{V}_s(\triangle(t))$ in `pole-triangle-family.md`.

**Numbering.** Cone points are numbered $j$, with $l$ for a second one: $A_j$, $t_j$, $λ_j$, $\sum_{j<l}$. The two points in the band of the class with one point in each cap are $b$ and $c$, the caps $\mathrm{N}$ and $\mathrm{S}$, and $σ$ runs over the two caps. Nodes of a grid are numbered $i$, $k$. As a subscript of a measure or of a function of the track, $i$ is the inclination: $μ_i$, $h_i$, $\mathcal{D}_i$.

**Signs.** $ε_j = \operatorname{sgn}(t_j - T)$, the derivative of $\lvert T - t_j \rvert$ in $t_j$; it is $+1$ where the cone point is north of the track.

**Intervals.** Where a bound on an interval of $s$ is made from the two ends, the ends are $\underline{s}$ and $\bar{s}$ (`two-ring-family.md` §6).

**Typefaces.** Sans serif marks the quantities of the decomposition in modes ($\mathsf{Z}_σ$, $\mathsf{B}_n$, $\mathsf{K}_n$, $\mathsf{E}_n$, $\mathsf{q}_n$, $\mathsf{R}$), entries of a Hessian that have a name ($\mathsf{a}$, $\mathsf{b}$, $\mathsf{c}$) and the transpose $\mathsf{T}$; it leaves the italic letter free. Upright bold is a tuple of coordinates or of displacements of a configuration ($\mathbf{y}$, $\mathbf{q}$, $\mathbf{p}$). A quantity named in running text is written as a formula: $σ_{μ_{\mathrm{area}}}(k)$, $\mathrm{CV_{area}}(k)$, $σ_{\mathrm{ls}}$.

## 2. The projection and its measures

| symbol | meaning | defined in |
|---|---|---|
| $P$, $J$ | the projection and its Jacobian | `report.md` §2.1 |
| $k$ | the scale factor of a conformal projection, whose Jacobian $J$ is a rotation times $k$ | `report.md` §2.3 |
| $s_j$ | the apparent speed of a step of a sampled track | `report.md` §2.1 |
| $σ_{\mathrm{ls}}$ | the standard deviation of $\ln s_j$ over the steps | `report.md` §2.1 |
| $\mathrm{CV_ε}$ | the coefficient of variation of the speed over the steps farther than $ε = 1°$ from every singular point, on Kavrayskiy VII from the poles | `report.md` §2.1 |
| $σ_μ(k)$ | $\sqrt{\operatorname{Var}_μ[\ln k]}$, the dispersion under a measure $μ$ | `report.md` §2.3 |
| $μ_{\mathrm{area}}$ | the area measure, $dA / (4π)$ | `report.md` §2.3 |
| $μ_i$ | the occupancy measure of a circular orbit of inclination $i$ | `report.md` §2.3 |
| $σ_{μ_{\mathrm{area}}}(k)$, $\mathrm{CV_{area}}(k)$ | the dispersion and the coefficient of variation of $k$ under the area measure | `report.md` §2.3 |
| $F_{\mathrm{mean}}(A)$, $F_{\max}(A)$ | the mean and the largest of $σ_{μ_j}(k_A)$ over a fleet | `report.md` §3.3 |
| $h$, $κ$, $R$, $ω$ | in the section on maps that scroll in one axis: the meridian scale $h = f'$, the constant $\sec^2 i - 2\,Ω_{\mathrm{E}} \sec i$ of an orbit that is neither equatorial nor polar, the bound on the axis ratio, the maximal angular deformation | `report.md` §8.1, §8.3 |

## 3. The orbit

| symbol | meaning | defined in |
|---|---|---|
| $i$, $ι$ | the inclination, and the effective inclination $ι = \min(i, 180° - i)$ | `report.md` §5.1 |
| $s$ | $\sin ι$ | `report.md` §5.1; each supplement, at its head |
| $β$ | $\operatorname{artanh} s$, the Mercator ordinate of the turning latitude | `occupancy-covariance-kernel.md` §5 |
| $q$ | $\tan\frac{ι}{2}$ | `report.md` §5.1 |
| $U$ | the phase of the track, uniform on $[-\frac{π}{2}, \frac{π}{2}]$ | `configuration-variations.md` §1 |
| $T$ | the Mercator ordinate of the track, $T = \operatorname{artanh}(s \sin U)$ | `occupancy-covariance-kernel.md` §5, `configuration-variations.md` §1 |
| $h_i$ | the density of $T$ on $\lvert T \rvert < β$; $h_0 = h_i(0) = \frac{1}{π s}$ | `occupancy-covariance-kernel.md` §5, `kernel-diagonal.md` §5 |
| $\mathbb{E}$, $\operatorname{Var}$, $\operatorname{Cov}$ | under the law of the track; with a measure as subscript, under that measure | `report.md` §2.3, §5.2 |

## 4. Cone points and configurations

| symbol | meaning | defined in |
|---|---|---|
| $e_j$, $α_j$ | the order of a cone point and its weight $α_j = 1 - 1/e_j$ | `report.md` §3.1, §4 |
| $A = (A_1, \dots, A_4)$ | a configuration of four cone points of weight $\frac{1}{2}$ | `closure.md` §2 |
| $\mathcal{C}_4$, $\overline{\mathcal{C}}_4$ | the p2 configurations, with four distinct points, and the generalized configurations, with points distinct or not | `closure.md` §2 |
| $t_j$, $λ_j$ | the Mercator ordinate and the longitude of a cone point | `configuration-variations.md` §1 |
| $r_j$, $u_j$ | $r_j = e^{-\lvert T - t_j \rvert}$ and $u_j = r_j e^{\mathrm{i}λ_j}$ | `configuration-variations.md` §1 |
| $ξ$, $ξ_j$ | the latitude of a cone point in the closed band, $\tanh t = s\,ξ$ with $\lvert ξ \rvert ≤ 1$ | `classification.md` §2 |
| $κ$ | the number of cone points in the closed band | `mode-bounds.md` §2 |
| $K_μ(a, b)$ | the covariance kernel of two cone points under $μ$ | `occupancy-covariance-kernel.md`, Result |
| $\mathcal{D}_i$ | the diagonal of the kernel, as a function of the ordinate of the cone point | `kernel-diagonal.md` §4 |
| $A_{\mathrm{M}}$ | Mercator, the configuration with two cone points at each pole | `closure.md`, Result |
| $A_{\mathrm{r}}(t)$, $\mathcal{C}_{\mathrm{r}}$ | the member of the two-ring family of parameter $t$, and the family | `configuration-theory.md` §3; `two-ring-family.md`, Result |
| $A(ϱ, c)$, $\mathcal{C}_{\mathrm{e}}$, $A_{\mathrm{P}}$ | the member of the equatorial-pair family, the family, and its member with the cap points at the poles | `equatorial-pair-family.md`, Result |
| $\triangle(t)$, $\mathcal{C}_\triangle$ | the member of the pole–triangle family and the family | `pole-triangle-family.md` §2 and Result |

## 5. The variance and its bounds

| symbol | meaning | defined in |
|---|---|---|
| $\mathcal{V}_s(A)$ | the variance of $\ln k_A$ under $μ_i$; $\mathcal{V}_s(A) = σ_{μ_i}(k_A)^2$ | `closure.md` §2 |
| $\mathcal{V}^{(N)}_s$ | the variance with the sum over the modes cut at $n = N$, a lower bound of $\mathcal{V}_s$ | `mode-bounds.md` §6 |
| $\mathcal{L}^{\mathrm{P}}_{s,3,N}$ | lower bound from projecting out one cap point with three band points and $N$ modes | `mode-bounds.md` §5 |
| $\mathcal{L}_s$, $\mathcal{L}_{s,κ}$, $\mathcal{L}^{\ast}_s$, $\mathcal{L}^{\mathrm{P}}_s$ | lower bounds of $\mathcal{V}_s(A)$ through the positions of the cone points in the band | `classification.md` §2; `mode-bounds.md` §2, §3 |
| $\mathcal{U}(s)$ | an upper bound of $\min_{\overline{\mathcal{C}}_4} \mathcal{V}_s$ | `classification.md` §4 |
| $F_s(t)$, $\hat{F}(s, ω)$ | the variance along the two-ring family, in the ordinate and in the phase | `two-ring-family.md`, Result and §7 |
| $W_s(p, q, v)$ | the strictly convex function with $W_s(ϱ^2, c^2, ϱc) = \mathcal{V}_s(A(ϱ, c))$ | `equatorial-pair-family.md` §3 |
| $s_{\mathrm{e}}$, $s_{\mathrm{a}}$, $s_{\mathrm{P}}$, $s_{\mathrm{er}}$, $s_\pm$ | values of $s$ at which two of the values above are equal, or at which a stationary point changes its kind | `equatorial-pair-family.md`, Result; `two-ring-family.md` §7; `configuration-theory.md` §4 |

## 6. Functions

| symbol | meaning |
|---|---|
| $\mathrm{Li_2}$ | the dilogarithm, $\mathrm{Li_2}(x) = \sum_{n ≥ 1} x^n / n^2$ |
| $\mathrm{Cl_2}$ | the Clausen function, $\mathrm{Cl_2}(θ) = \sum_{n ≥ 1} \sin(nθ) / n^2$ |
| $Φ_R(θ)$ | $2 \operatorname{Re} \mathrm{Li_2}(R e^{\mathrm{i}θ})$ (`occupancy-covariance-kernel.md` §9) |
| $\mathcal{P}_R(θ)$ | $\frac{1 - R^2}{1 - 2R \cos θ + R^2} = 1 - Φ_R''(θ)$ (`occupancy-covariance-kernel.md` §9) |

## 7. Letters with more than one meaning

The rows give the meanings of each letter with their places. In `report.md` twelve letters have more than one meaning that holds beyond one formula or one paragraph: $A$, $C$, $K$, $a$, $e$, $n$, $p$, $r$, $s$, $x$, $y$ and $α$, in the sections that their rows name. A letter that is used there within one formula or one paragraph as well (§1) is not listed for that use. The rows of $A$, $C$, $a$, $e$, $n$, $p$, $r$, $x$ and $y$ are for `report.md` alone.

| letter | meanings |
|---|---|
| $s$ | $\sin ι$, in `report.md` from §5 on; the apparent speed of `report.md` §2, with $s_j$ that of step $j$ |
| $K$ | the kernel $K_μ(a, b)$, in `report.md` in §5; the Gaussian curvature of `report.md` §3.1 and §3.2; the constant $K_0$ of the scale of the oblique Lee map in `report.md` §7.2 |
| $A$ | a configuration of cone points and, as $A_j$, its cone points, from `report.md` §3 on; in $dA$ the element of area, in `report.md` §2.3, §3.1 and §3.2 |
| $C$ | an arbitrary constant, added to $\ln k$ in `report.md` §3.3 and §4 and a factor of $k$ in `report.md` §2.3; the function $C_a$ of a cone point $a$ in `report.md` §5.1 |
| $a$ | a cone point, beside a second one $b$, in `report.md` §4, §5.1 and §5.3; $\cos i$ in `report.md` §8.1 and §8.3 |
| $e$ | the order of a cone point, with $e_j$ that of the point $A_j$, in `report.md` §3.1, §3.2, §4 and §6.2; the base of the exponential function |
| $n$ | the number of cone points, in `report.md` §3.2 and §4; the number of satellites of a fleet, in `report.md` §3.3 and §5.2; the number of sides of a polygon, in `report.md` §6.2 |
| $p$ | a point of the sphere, in `report.md` §3.3, §4, §5.1 and §7.2, with $p_j$ the points of a sampled track in `report.md` §2.1 and §2.3; the exponent of $\cos^p φ$, in `report.md` §1.2 and §8.2; the order of the $p$-norm of `report.md` §8.3 and §10 |
| $r$ | the distance from a singular point, in `report.md` §2.3, §3.1, §3.2 and §3.3; the function $r_a$ of a cone point $a$ in `report.md` §5.1 |
| $x$ | the abscissa of a map, in `report.md` §1.2, §3.2, §8.1 and §8.3; the sine of the latitude, $x = p·z$, in `report.md` §5.1 and §5.2 |
| $y$ | the ordinate of a map, in `report.md` §1.2 and §8; the sine of the latitude of a cone point, $y_a = a·z$, in `report.md` §5.1 |
| $β$ | $\operatorname{artanh} s$; in `fleet-optimum.md` and `report.md` §5.3 and §7.2 the equatorial angle of $M(α, β)$, where $\operatorname{artanh} s$ is written out |
| $κ$ | the number of cone points in the closed band; the curvature $κ(ι) = \mathcal{D}_i''(0)$ of the diagonal (`kernel-diagonal.md` §5); the constant of `report.md` §8.1 |
| $R$ | the product $r_a r_b$ of two cone points and its special cases; the bound on the axis ratio of `report.md` §8.3 |
| $ω$ | the phase of a parallel, $t = \operatorname{artanh}(s \sin ω)$; the maximal angular deformation of `report.md` §8.3 |
| $α$ | the weights $α_j$, in `report.md` §4 and §5.1; the latitude of $M(α, β)$ in `fleet-optimum.md` and `report.md` §5.3 and §7.2; a displacement in `equatorial-pair-family.md` §9; the angle $2π/3$ in `minimizers-at-23-25.md` |
| $ε$ | the signs $ε_j$; a small positive number in `kernel-diagonal.md` and `closure.md`; the threshold $ε = 1°$ of $\mathrm{CV_ε}$ |
| $h$ | the density $h_i$; the constant $h ≥ \operatorname{artanh} s$ of `mode-bounds.md` §4; the meridian scale of `report.md` §8.1 |
| $F$ | $F_s(t)$ of a family; the distribution function $F(t) = \mathbb{P}(T < t)$ in `mode-bounds.md` §7; the function $F(t)$ of $t = a·b$ in `area-covariance-kernel.md`; $F_s(b)$ in `kernel-diagonal.md` §7; the two equations $F_1$, $F_2$ of `equatorial-pair-family.md` §8 |
| $W_s$ | the convex function of `equatorial-pair-family.md` §3; the minimum over the cap points $W_s(b)$ of `identification.md` §2; a part of the slope in `two-ring-family.md` §5 |
| $\mathcal{E}_3$ | the elliptope of `area-covariance-kernel.md` |
