# The minimizers up to 51.17°: Mercator below the critical inclination, the equatorial-pair minimizer beyond

Companion note to `report.md` §5. It continues `mercator-limit.md`, by which each class of a minimizer other than Mercator stays above Mercator by a positive margin, and the notes on the families. It treats the neighbourhood of the minimizer of the equatorial-pair family, which those margins do not cover: a small box on which the variance is strongly convex, and a larger set on which the variance, minimized over the cap points, is convex in the band points. With them it states the range of inclination on which Mercator is the only minimizer, which ends at the critical inclination of the equatorial-pair family, and identifies the minimizer just beyond it.

## Result

Let $s = \sin ι$, $A_{\mathrm{M}}$ Mercator, the configuration with two cone points at each pole, $\mathcal{V}_s(A_{\mathrm{M}})$ its variance, $\mathcal{C}_{\mathrm{e}}$ the equatorial-pair family, $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ the minimum of the variance over it, and $s_{\mathrm{e}}$ the inclination at which the two are equal.

- **Mercator up to the critical inclination.** For $0 < s < s_{\mathrm{e}}$, that is below 51.15°, Mercator is the only minimizer of $\mathcal{V}_s$ over generalized configurations, and the infimum over p2 configurations is $\mathcal{V}_s(A_{\mathrm{M}})$ and is not attained. For $s_{\mathrm{e}} < s ≤ \frac{779}{1000}$, up to 51.17°, the minimizer of the equatorial-pair family is the only minimizer, up to the symmetries (§3). `mercator-limit.md` §2 has the first statement for $s ≤ \frac{13}{20}$, 40.54°.
- **Around the minimizer of the equatorial-pair family.** For $\frac{311}{400} ≤ s ≤ \frac{779}{1000}$ and band points in a box $H$ around those of the family, the variance is strictly convex in the two cap coefficients, and its minimum over the cap points, a function of the three band coordinates, is strictly convex on $H$ with its minimum $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ at the band points of the family. For $\frac{973}{1250} ≤ s ≤ \frac{779}{1000}$ every configuration of the class with band points outside $H$ is above Mercator by more than $2^{-18}$ (§2). Also in §2: a box of half-width $\frac{3}{1024}$ in seven coordinates on which the Hessian exceeds $\frac{1}{1024}$, for $\frac{13}{20} ≤ s ≤ \frac{779}{1000}$.

The theorems of §3 are proved, given those of `mercator-limit.md` §4 to §6 and of §2. The enclosures of §2 are computer-assisted (§5); the lemma on the convexity in the cap coefficients is proved, with constants enclosed by a program.

## 1. Prerequisites

- `classification.md` §4: every minimizer is Mercator or a p2 configuration, and one other than Mercator has at most one cone point in each cap.
- `mode-bounds.md` §4: the cap coefficients $\mathsf{Z}_σ$ of the two cap points, the coefficients $\hat{\mathsf{Z}}_n$ of the projection, and the Gram matrix of the two cap functions of a mode.
- `mercator-limit.md` §2 to §6: Mercator is the only minimizer for $s ≤ \frac{13}{20}$; the three classes of a minimizer other than Mercator; the margins of the classes above Mercator, and the reductions and the cover of the class with two cone points in the band.
- `equatorial-pair-family.md` §2–§5, §7: the family, with the cap ordinate $t_c$ and the equatorial angle $θ$; for $s < s_{\mathrm{P}}$ its minimizer is the only stationary point of the family with the cap points off the poles and outside the band and the equatorial points neither antipodal nor coincident; $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s > \mathcal{V}_s(A_{\mathrm{M}})$ for $s < s_{\mathrm{e}}$ and $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s < \mathcal{V}_s(A_{\mathrm{M}})$ for $s > s_{\mathrm{e}}$; a member of the family that is stationary within it is stationary among all p2 configurations.
- `occupancy-covariance-kernel.md` §8: the variance of Mercator, $\mathcal{V}_s(A_{\mathrm{M}}) = \frac{1}{2} \mathrm{Li_2}(q^4)$ with $q = \frac{s}{1 + \sqrt{1 - s^2}}$, increasing in $s$.
- `configuration-variations.md` §1, §4: the variance in the ordinates and longitudes of the cone points; the second variations of $\mathcal{V}_s$ at a p2 configuration with distinct cone points off the edge of the band.

## 2. A neighbourhood of the minimizer of the equatorial-pair family

The configurations with two cone points in the band and one in each cap include the minimizer of the equatorial-pair family, whose variance falls to $\mathcal{V}_s(A_{\mathrm{M}})$ at $s_{\mathrm{e}}$. No lower bound that is uniform over the class can separate it from Mercator near $s_{\mathrm{e}}$. This section gives a neighbourhood of the minimizer, for every $s$ of the range, on which the variance is controlled by its Hessian. It is a statement on a neighbourhood and excludes no class.

**Coordinates.** Label the two cone points of the closed band 1 and 2 and the cone points of the northern and southern cap 3 and 4. The rotation about the axis is fixed by $λ_1 + λ_2 = 0$, and a configuration is

$$\mathbf{y} = (t_1, t_2, t_3, t_4, θ, λ_3, λ_4), \qquad (λ_1, λ_2) = (θ, -θ),$$

with the ordinates $t_j$ and the angles in radians. The member of the equatorial-pair family with cap ordinate $t_c$ and equatorial angle $θ$ is $\mathbf{y}(t_c, θ) = (0, 0, t_c, -t_c, θ, π, π)$, and $\mathbf{y}_{\mathrm{e}}(s)$ is the minimizer of the family. Boxes are balls of the maximum norm of these seven coordinates; the Hessian $D^2 \mathcal{V}_s$ is taken in them, and $\lVert \cdot \rVert_2$ is their Euclidean norm.

**Slabs and anchors.** For $k = 0, \ldots, 515$ let $I_k = [\frac{650000 + 250k}{10^6}, \frac{650250 + 250k}{10^6}]$. Row $k$ of `formalization/attainment-gap/anchors.csv` gives an anchor $(t_k, θ_k)$, its last two integers divided by $2^{32}$. Let

$$D_k = \{\mathbf{y} : \lVert \mathbf{y} - \mathbf{y}(t_k, θ_k) \rVert_\infty ≤ δ_1\}, \qquad δ_1 = \tfrac{3}{1024}, \quad δ_0 = \tfrac{3}{2048}.$$

*Theorem (neighbourhood of the minimizer).* For every $k$ and every $s \in I_k$:

1. $\lVert \mathbf{y}_{\mathrm{e}}(s) - \mathbf{y}(t_k, θ_k) \rVert_\infty < δ_0$, and every configuration of $D_k$ has four distinct cone points, two strictly inside the band and one in each cap.
2. $D^2 \mathcal{V}_s - \frac{1}{1024}\,I$ is positive definite at every point of $D_k$.
3. For every $\mathbf{y} \in D_k$,

$$\mathcal{V}_s(\mathbf{y}) ≥ \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s + \tfrac{1}{2048}\,\lVert \mathbf{y} - \mathbf{y}_{\mathrm{e}}(s) \rVert_2^2,$$

and $\mathcal{V}_s(\mathbf{y}) ≥ \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s + \frac{9}{2^{33}}$ on the boundary of $D_k$.

*Corollary.* For $\frac{13}{20} ≤ s < s_{\mathrm{e}}$ and $s \in I_k$, $\mathcal{V}_s > \mathcal{V}_s(A_{\mathrm{M}})$ on $D_k$. At $s = s_{\mathrm{e}}$, $\mathcal{V}_s ≥ \mathcal{V}_s(A_{\mathrm{M}})$ on $D_k$ with equality only at $\mathbf{y}_{\mathrm{e}}(s)$. The closed ball of radius $δ_0$ about $\mathbf{y}_{\mathrm{e}}(s)$ in the maximum norm lies in $D_k$, so the statements hold on it without reference to the anchors.

The corollary follows from 3 and the sign of $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$ (`equatorial-pair-family.md` §5). The margin that vanishes at $s_{\mathrm{e}}$ is the one of that comparison, and the theorem needs no enclosure of $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$.

*Proof of the theorem.*

*The minimizer in the box.* Let $\mathbf{g}_s(t_c, θ)$ be the gradient of $\mathcal{V}_s(\mathbf{y}(t_c, θ))$ in its two variables, and $J_s$ its Jacobian, which is the restriction of $D^2 \mathcal{V}_s$ to the two directions $(0, 0, 1, -1, 0, 0, 0)$ and $(0, 0, 0, 0, 1, 0, 0)$. For each $k$ the program of §4 encloses $\mathbf{g}_s(t_k, θ_k)$ for all $s \in I_k$, and $D^2 \mathcal{V}_s$ on $D_k$ for all $s \in I_k$ by `configuration-variations.md` §4. With a matrix $B$, an approximate inverse of $J_s$ at the anchor, the map $\mathbf{z} \mapsto \mathbf{z} - B\,\mathbf{g}_s(\mathbf{z})$ on the box of radius $δ_0$ about $(t_k, θ_k)$ has a derivative $I - B J_s$ of norm at most $L_k < 1$, and it moves the anchor by less than $δ_0 (1 - L_k)$; over all slabs $L_k < 0.27144$ and $\lVert B\,\mathbf{g}_s(t_k, θ_k) \rVert_\infty + L_k δ_0 < 0.001356 < δ_0$. So the map is a contraction of the box into its interior, with one fixed point, and since $B J_s$ is invertible the fixed point is a zero of $\mathbf{g}_s$: a stationary point of the family. The program verifies $t_c > \operatorname{artanh} s$ and $0 < θ < \frac{π}{2}$ on the box, so the cap points are off the poles and outside the band and the equatorial points neither antipodal nor coincident, and the stationary point is the minimizer of the family (`equatorial-pair-family.md` §4). The program also verifies that the two band ordinates stay inside the band on $D_k$; the longitudes of points 1 and 2 differ by $2θ$, and points 3 and 4 lie in opposite caps, so the four cone points are distinct. This is 1.

*The Hessian.* On $D_k$ the two band ordinates vary independently, in either order. The enclosure of $D^2 \mathcal{V}_s$ allows both signs of $ε_j$ on a panel of the phase that can meet the ordinate $t_j$. The symmetric elimination of $D^2 \mathcal{V}_s - \frac{1}{1024} I$ in ball arithmetic has seven positive pivots for every $k$, the smallest lower bound being above 0.0035395; so every symmetric matrix within the enclosure is positive definite. This is 2.

*The growth.* $\mathbf{y}_{\mathrm{e}}(s)$ is stationary in all seven coordinates (`equatorial-pair-family.md` §7). For $\mathbf{y} \in D_k$ and $\mathbf{v} = \mathbf{y} - \mathbf{y}_{\mathrm{e}}(s)$ the segment $\mathbf{y}_{\mathrm{e}}(s) + u \mathbf{v}$, $0 ≤ u ≤ 1$, lies in the convex set $D_k$, and

$$\mathcal{V}_s(\mathbf{y}) - \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s = \int_0^1 (1 - u)\,\mathbf{v}^{\mathsf{T}} D^2 \mathcal{V}_s(\mathbf{y}_{\mathrm{e}}(s) + u \mathbf{v})\,\mathbf{v}\,du ≥ \tfrac{1}{2} \cdot \tfrac{1}{1024}\,\lVert \mathbf{v} \rVert_2^2.$$

On the boundary of $D_k$, $\lVert \mathbf{v} \rVert_2 ≥ \lVert \mathbf{v} \rVert_\infty > δ_1 - δ_0 = \frac{3}{2048}$, which gives $\frac{9}{2^{33}}$. This is 3. $\blacksquare$

**The cap coefficients.** The boxes $D_k$ are small: a configuration at the distance $δ_0$ from the minimizer exceeds $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ by about $10^{-8}$, and the smallest eigenvalue of the Hessian there is 0.0075 in floating point (§5). That softness is a shear between the band points and the cap points. In the cap coefficients of `mode-bounds.md` §4 it disappears: with $h = \operatorname{artanh} s$, $\mathsf{R} = 1$ and the notation of that section, for fixed band points

$$\mathcal{V}_s = \operatorname{Var} f_2 + \sum_{n ≥ 1} \frac{\lVert (1 - Π_n)\,\mathsf{B}_n \rVert^2}{8 n^2} + \sum_{n ≥ 1} Φ_n, \qquad Φ_n = \frac{1}{8 n^2}\,d_n^{*}\,\mathsf{G}_n\,d_n, \quad d_n = \mathsf{Z}^{[n]} - \hat{\mathsf{Z}}_n,$$

with the Gram matrix $\mathsf{G}_n$ of `mode-bounds.md` §4, entries $\mathsf{g}_n$ and $\mathsf{o}_n$. The cap points of the class correspond to the pairs $(\mathsf{Z}_{\mathrm{N}}, \mathsf{Z}_{\mathrm{S}})$ of the open unit disk, a pole to 0. Let

$$H = \big\{(t_b, t_c, λ_{bc}) : \lvert t_b \rvert ≤ \tfrac{2}{25},\ \lvert t_c \rvert ≤ \tfrac{2}{25},\ \tfrac{21π}{32} ≤ λ_{bc} ≤ \tfrac{24π}{32}\big\}$$

in the band ordinates and the longitude difference of the two band points, $λ_{bc} = λ_b - λ_c = 2θ$ with the points 1 and 2 of the coordinates for $b$ and $c$; the band points of $\mathbf{y}_{\mathrm{e}}(s)$ are on the equator at a longitude difference between 2.224 and 2.233 for $\frac{311}{400} ≤ s ≤ \frac{779}{1000}$, by the theorem above and its anchors.

*Lemma (convexity in the cap coefficients).* For $\frac{311}{400} ≤ s ≤ \frac{779}{1000}$ and band points in $H$, the second derivative of $\mathcal{V}_s$ along any $u = (u_{\mathrm{N}}, u_{\mathrm{S}}) \in \mathbb{C}^2$ at any pair of cap coefficients of the open unit disk is at least $0.006\,\lvert u \rvert^2$. So $\mathcal{V}_s$ is strictly convex in the cap coefficients, has at most one critical point in them, and a critical point is the minimum over all positions of the two cap points.

*Proof.* Along $\mathsf{Z} + τ u$ the vector $d_n$ has the derivatives $d_n' = (n \mathsf{Z}_σ^{n-1} u_σ)_σ$ and $d_n'' = (n (n - 1) \mathsf{Z}_σ^{n-2} u_σ^2)_σ$, and $\frac{d^2}{dτ^2}\,d_n^{*} \mathsf{G}_n d_n = 2\,d_n'^{*} \mathsf{G}_n d_n' + 2 \operatorname{Re}(d_n^{*} \mathsf{G}_n d_n'')$. The first term is at least $2 (\mathsf{g}_n - \mathsf{o}_n) \lvert d_n' \rvert^2$, and $\lvert (\mathsf{G}_n d_n)_σ \rvert ≤ \mathsf{g}_n \lvert d_{n,σ} \rvert + \mathsf{o}_n \lvert d_{n,σ'} \rvert$ for the other cap $σ'$. With $x = \lvert \mathsf{Z}_σ \rvert ≤ 1$ and $A_n ≥ \lvert \hat{\mathsf{Z}}_{n,σ} \rvert$ for both caps, $\lvert d_{n,σ} \rvert ≤ x^n + A_n$ and $\lvert d_{n,σ'} \rvert ≤ 1 + A_n$, so

$$\frac{d^2 Φ_n}{dτ^2} ≥ \sum_σ c_n(\lvert \mathsf{Z}_σ \rvert)\,\lvert u_σ \rvert^2, \qquad c_n(x) = \tfrac{1}{4} \Big[\big(\tfrac{\mathsf{g}_n}{n} - \mathsf{o}_n\big)\,x^{2n-2} - \big(1 - \tfrac{1}{n}\big) \big(\mathsf{g}_n A_n + \mathsf{o}_n (1 + A_n)\big)\,x^{n-2}\Big].$$

For $n = 1$ this is $c_1 = \frac{1}{4} (\mathsf{g}_1 - \mathsf{o}_1) = 2 \mathsf{q}_1$. For $n ≥ 2$ and $\mathsf{g}_n ≥ n\,\mathsf{o}_n$, $c_n ≥ -\mathsf{N}_n$ with $\mathsf{N}_2 = \frac{1}{8} (\mathsf{g}_2 A_2 + \mathsf{o}_2 (1 + A_2))$; $\mathsf{N}_3 = \frac{3}{16}\,ν\,(\frac{ν}{4γ})^{1/3}$ for $γ = \frac{\mathsf{g}_3}{3} - \mathsf{o}_3$ and $ν = \frac{2}{3} (\mathsf{g}_3 A_3 + \mathsf{o}_3 (1 + A_3)) ≤ 4γ$, the smallest value of $\frac{1}{4} (γ x^4 - ν x)$; and $\mathsf{N}_n = \frac{1}{4} (1 - \frac{1}{n}) (\mathsf{g}_n A_n + \mathsf{o}_n (1 + A_n))$ for $n ≥ 4$.

*The coefficients.* $\hat{\mathsf{Z}}_{n,σ} = l_{n,σ}(t_b) + l_{n,σ}(t_c)\,e^{\mathrm{i} n λ_{bc}}$ with the real coefficient $l_{n,σ}(t)$ of one band point at the ordinate $t$, and $l_{n,\mathrm{S}}(t) = l_{n,\mathrm{N}}(-t)$. With $a_n(t) = \langle e^{n(T - h)}, e^{-n \lvert T - t \rvert} \rangle$, $-l_{n,\mathrm{N}}(t) = \frac{\mathsf{g}_n a_n(t) - \mathsf{o}_n a_n(-t)}{\mathsf{g}_n^2 - \mathsf{o}_n^2}$, which is positive on $H$. For two values $l, l'$ between $\underline{l}$ and $\bar{l}$, $\lvert l + l' e^{\mathrm{i} n λ_{bc}} \rvert^2 = (l - l')^2 + 2 l l' (1 + \cos nλ_{bc}) ≤ (\bar{l} - \underline{l})^2 + 2 \bar{l}^2 (1 + \max \cos nλ_{bc})$, which gives $A_n$ for $n ≤ 8$ from enclosures of $l_{n,\mathrm{N}}$ on 64 cells of $t$ (§4).

*The tail.* For every $n$, $0 < a_n(t) ≤ e^{-n(h - \lvert t \rvert)} ≤ ρ^n$ with $ρ = e^{-(h - 2/25)}$, since the integrand is at most $e^{-n(h - t)}$; so $\lvert l_{n,σ} \rvert ≤ \frac{ρ^n}{\mathsf{g}_n - \mathsf{o}_n}$ and $A_n ≤ \frac{2 ρ^n}{\mathsf{g}_n - \mathsf{o}_n}$. The phases with $T ≥ \frac{h}{2}$ have mass above 0.288, so $\mathsf{g}_n ≥ 0.288\,e^{-nh}$ and $\mathsf{o}_n ≤ 0.001\,\mathsf{g}_n$ for $n ≥ 9$. Then $\mathsf{g}_n A_n ≤ 2.002\,ρ^n$, $\mathsf{o}_n (1 + A_n) ≤ e^{-2nh} + 0.002\,ρ^n$, and $\sum_{n ≥ 9} \mathsf{N}_n ≤ 0.5005\,\frac{ρ^9}{1 - ρ} + e^{-18 h}$.

With the enclosures of §4, $2 \mathsf{q}_1 ≥ 0.036404$, $\sum_{n=2}^{8} \mathsf{N}_n ≤ 0.030188$ and the tail is at most 0.000145; the remainder, which the program takes from the enclosures before they are rounded for printing, is at least 0.006072. A strictly convex function on a convex set has at most one critical point, and it is its minimum. $\blacksquare$

**The minimum over the cap points.** For band points $b = (t_1, t_2, θ)$, with the band longitudes $θ$ and $-θ$ as in the coordinates of this section, let $W_s(b)$ be the infimum of $\mathcal{V}_s$ over the positions of the two cap points. In these coordinates $H$ is the box $\lvert t_1 \rvert, \lvert t_2 \rvert ≤ \frac{2}{25}$, $\frac{21π}{64} ≤ θ ≤ \frac{24π}{64}$.

*Theorem (the minimum over the cap points).* For $\frac{311}{400} ≤ s ≤ \frac{779}{1000}$:

1. for every $b \in H$ the infimum $W_s(b)$ is attained at exactly one pair of cap points, which depends smoothly on $b$;
2. $W_s$ is twice continuously differentiable on $H$ with a positive definite Hessian;
3. $W_s(b) ≥ \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ on $H$, with equality only at the band points of $\mathbf{y}_{\mathrm{e}}(s)$. So a configuration of the class with band points in $H$ has $\mathcal{V}_s ≥ \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$, with equality only for $\mathbf{y}_{\mathrm{e}}(s)$.

*Proof.* By the exchange of the band points and the reflection in the equator, $t_1 ≥ \lvert t_2 \rvert$. The program of §4 covers this part of $H$ by 9249 boxes, with $s$ the whole range. For each box it encloses the gradient of $\mathcal{V}_s$ in the cap coefficients at a point and its Hessian in them on a small box $X$ around the point, and verifies that the Krawczyk operator maps $X$ into its interior; so for every $b$ of the box there is a critical point of $\mathcal{V}_s$ in the cap coefficients in $X$, with a nonsingular Hessian. By the lemma it is the only critical point and the minimum over the cap points, which is 1, with the smoothness from the implicit function theorem. Then $W_s(b)$ is the value at that critical point, and its Hessian is the Schur complement

$$D^2 W_s = \mathsf{H}_{bb} - \mathsf{H}_{bz}\,\mathsf{H}_{zz}^{-1}\,\mathsf{H}_{zb}$$

of the blocks of $D^2 \mathcal{V}_s$ in the band coordinates $b$ and the cap coefficients $z$, at the critical point. The program encloses the three blocks on the box times $X$: $\mathsf{H}_{zz}$ and $\mathsf{H}_{zb}$ from their closed forms, $\mathsf{H}_{bb}$, which is the block of $D^2 \mathcal{V}_s$ in the band coordinates at fixed cap points, by the enclosure of `configuration-variations.md` §4 used above. The three pivots of the symmetric elimination of the Schur complement are positive on every box, which is 2. $H$ is convex, and $\mathbf{y}_{\mathrm{e}}(s)$ is stationary in all seven coordinates, so its band points are a critical point of $W_s$ in $H$, where $W_s = \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$; a strictly convex function has no other, and it is its minimum. $\blacksquare$

In floating point (§5) the Schur complement has the eigenvalues 0.039, 0.144 and 0.193 at $\mathbf{y}_{\mathrm{e}}$, against 0.0077 for the Hessian in seven coordinates, and stays above 0.023 along the minimizing cap points for band coordinates up to 0.2 from those of the family.

**Outside $H$.** In the band phases, $\lvert U_b \rvert, \lvert U_c \rvert ≤ \frac{π}{32}$ gives $\lvert t_b \rvert, \lvert t_c \rvert ≤ \operatorname{artanh}(\frac{779}{1000} \sin\frac{π}{32}) < 0.0765$, inside $H$.

*Theorem (outside the neighbourhood).* For $\frac{973}{1250} ≤ s ≤ \frac{779}{1000}$, every p2 configuration with two cone points in the closed band and one in each cap, whose band points do not satisfy all of $\lvert U_b \rvert ≤ \frac{π}{32}$, $\lvert U_c \rvert ≤ \frac{π}{32}$ and $\frac{21π}{32} ≤ λ_{bc} ≤ \frac{24π}{32}$ after the reductions of `mercator-limit.md` §4, has $\mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}}) > 2^{-18}$.

*Proof.* The cover of `mercator-limit.md` §4 for the range before, at seven anchors of $s$, 0.7784 to 0.7790 in steps of $\frac{1}{10000}$, with one change. The square of the band phases within 128 cells of the equator is a union of rectangles of the bisection. A vertex has two values: the lower bound for all $λ_{bc}$, and the lower bound for the cells of $λ_{bc}$ outside $[\frac{21π}{32}, \frac{24π}{32}]$, whose ends are ends of cells at every refinement. A rectangle inside the square is accepted on the second values of its four vertices, any other on the first. The interpolation in the two phases and in $s$ holds for a fixed $λ_{bc}$ and fixed cap coefficients, so an accepted rectangle inside the square gives $\mathsf{F}_{40} > 2^{-18}$ for all $λ_{bc}$ outside the interval, and an accepted rectangle elsewhere for all $λ_{bc}$. All seven covers close; the smallest accepted value after the losses is $\frac{65671}{2^{34}}$, at the anchor 0.7787. $\blacksquare$

## 3. Synthesis: Mercator below the critical inclination, the equatorial-pair minimizer beyond

*Theorem (the two classes of minimizers).* Let $\frac{973}{1250} ≤ s ≤ \frac{779}{1000}$. Every p2 configuration with at most one cone point in each cap has $\mathcal{V}_s > \mathcal{V}_s(A_{\mathrm{M}})$, or it has two cone points in the band and $\mathcal{V}_s ≥ \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ with equality only for $\mathbf{y}_{\mathrm{e}}(s)$ and its images under the symmetries. Hence the minimum of $\mathcal{V}_s$ over generalized configurations is $\min(\mathcal{V}_s(A_{\mathrm{M}}), \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s)$: where $\mathcal{V}_s(A_{\mathrm{M}}) < \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ Mercator is the only minimizer, and where $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s < \mathcal{V}_s(A_{\mathrm{M}})$ the minimizer of the equatorial-pair family is the only one, up to the symmetries.

*Proof.* Three and four band points exceed $\mathcal{V}_s(A_{\mathrm{M}})$ by `mercator-limit.md` §5 and §6. For two band points, after the reductions of `mercator-limit.md` §4 the band points either lie outside the set of the last theorem of §2, and $\mathcal{V}_s > \mathcal{V}_s(A_{\mathrm{M}})$, or inside it, hence in $H$, and the theorem on the minimum over the cap points applies. A minimizer over generalized configurations is Mercator or a p2 configuration with at most one cone point in each cap (`mercator-limit.md` §3). $\blacksquare$

*Theorem (Mercator below $s_{\mathrm{e}}$, the equatorial pair beyond).* For $0 < s < s_{\mathrm{e}}$, that is $ι < 51.15°$, Mercator is the only minimizer of $\mathcal{V}_s$ over generalized configurations, up to the order of the points; the infimum of the variance over p2 configurations is $\mathcal{V}_s(A_{\mathrm{M}})$ and is not attained. At $s = s_{\mathrm{e}}$ the minimizers are Mercator and $\mathbf{y}_{\mathrm{e}}(s_{\mathrm{e}})$. For $s_{\mathrm{e}} < s ≤ \frac{779}{1000}$, up to 51.17°, the minimizer of the equatorial-pair family is the only minimizer, up to the symmetries, and the infimum over p2 configurations is attained by it alone.

*Proof.* For $s ≤ \frac{13}{20}$ this is the theorem of `mercator-limit.md` §2. For $\frac{13}{20} < s ≤ \frac{973}{1250}$ a minimizer other than Mercator is a p2 configuration of one of the three classes of `mercator-limit.md` §3, and the theorems of `mercator-limit.md` §4, §5 and §6 give each of them a variance above $\mathcal{V}_s(A_{\mathrm{M}})$. For $\frac{973}{1250} ≤ s ≤ \frac{779}{1000}$ the last theorem applies, with the sign of $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$, positive below $s_{\mathrm{e}}$ and negative above (`equatorial-pair-family.md` §5). Where Mercator is the only minimizer: the space $\overline{\mathcal{C}}_4$ of generalized configurations is compact, the variance is continuous on it, and the space $\mathcal{C}_4$ of p2 configurations is dense in it (`closure.md` §2); so the infimum over p2 configurations is the minimum $\mathcal{V}_s(A_{\mathrm{M}})$, and no p2 configuration attains it, Mercator having two cone points at each pole. $\blacksquare$

The margins of `mercator-limit.md` §4 to §6 are uniform on their classes. They do not bound the variance of all p2 configurations away from $\mathcal{V}_s(A_{\mathrm{M}})$: a p2 configuration with two cone points near each pole has two cone points in each cap, belongs to none of the three classes, and has a variance close to $\mathcal{V}_s(A_{\mathrm{M}})$.

**The state of the question.** The attainment of the infimum over p2 configurations is settled for one orbit: it is not attained below $s_{\mathrm{e}}$, and it is attained from $s_{\mathrm{e}}$ on (`equatorial-pair-family.md` §5 for $s ≥ s_{\mathrm{e}}$, stated from $\frac{779}{1000}$). The minimizer is identified up to $\frac{779}{1000}$. Above this range `minimizers-at-23-25.md` identifies the pole–triangle minimum on an open interval containing $23/25$. Its extent remains open.

| class | $\frac{13}{20} < s ≤ \frac{77}{100}$ | $\frac{77}{100} < s ≤ \frac{973}{1250}$ | $\frac{973}{1250} < s ≤ \frac{779}{1000}$ |
|---|---|---|---|
| $κ = 2$, one cone point in each cap | above Mercator by $2^{-17}$, and by $\frac{16387}{2^{29}}$ up to $\frac{18}{25}$ (`mercator-limit.md` §4) | above Mercator by $2^{-18}$, and by $2^{-15}$ up to $\frac{311}{400}$ (`mercator-limit.md` §4) | above Mercator by $2^{-18}$ outside $H$; at least $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s$ on $H$, with equality at $\mathbf{y}_{\mathrm{e}}$ only (§2) |
| $κ = 3$, one cone point in a cap | above Mercator by $\frac{73325}{2^{28}}$, and by $2^{-10}$ from $\frac{18}{25}$ on (`mercator-limit.md` §5) | above Mercator by $2^{-12}$ (`mercator-limit.md` §5) | above Mercator by $2^{-12}$ (`mercator-limit.md` §5) |
| $κ = 4$ | above Mercator by $\frac{1048579}{2^{28}}$ (`mercator-limit.md` §6) | above Mercator by $\frac{1}{256}$ (`mercator-limit.md` §6) | above Mercator by $\frac{1}{256}$ (`mercator-limit.md` §6) |

**For a fleet.** Of the twelve orbits of `fleet-optimum.md`, nine lie below 51.15°, at 37.87° to 50.28°; for these the Mercator limit is a proved lower bound of the variance over all p2 configurations. The orbit at 50.2842° has $0.76922337 < s < 0.76922338$, enclosed in ball arithmetic by the driver of `mercator-limit-validation.md` §3 for `mercator-limit.md` §4; it lies in the last slab $[\frac{769}{1000}, \frac{77}{100}]$ of `mercator-limit.md` §6. The three other orbits are sun-synchronous, at 97.43° to 97.68°, effective inclination 82.3° to 82.6°, above $s_{\mathrm{e}}$, where the infimum is attained and Mercator is not a lower bound.

## 4. Evaluation

The programs are in `formalization/attainment-gap/`.

**For §2.** `formalization/attainment-gap/check.py` works in ball arithmetic at 88 bits (Arb, through python-flint) and reads the slabs and anchors of `anchors.csv` as integers; it requires the 516 slabs to follow one another from 650000 to 779000.

- **The gradient within the family** at an anchor, for the whole slab of $s$: the derivatives of the formula of `equatorial-pair-family.md` §2 in $t_c$ and $θ$ are expectations of logarithms over the half phase; each of 16 panels is integrated by a Gauss–Legendre rule with 16 nodes, with an error bound from a bound of the integrand on a complex disk of twice the half-length of the panel.
- **The Hessian** in the eight coordinates by `configuration-variations.md` §4, restricted to the seven, with all seven coordinates ranging over the box and $s$ over the slab: the phase is divided into 512 panels and the integrands are enclosed on each, so the mean of the enclosures contains the expectation without a quadrature error; a panel that may contain the phase of a band point carries the sign $ε_j$ as the interval $[-1, 1]$.
- **The tests:** the positions of the four points against the band; the contraction; the seven pivots.

`crosscheck.py` there compares the entries of the enclosure with second differences of a floating-point evaluation at three configurations off the family.

**The lemma of §2 on the cap coefficients.** `convexity_cap_coefficients.py` computes the constants of the proof in ball arithmetic at 80 bits, with $s$ the ball of the whole range $[\frac{311}{400}, \frac{779}{1000}]$. $\mathsf{g}_n$ and $\mathbb{E}[e^{2nT}; T < t]$ at the edges of 64 cells of $t$ in $[-\frac{2}{25}, \frac{2}{25}]$ are rigorous integrals of analytic functions of the phase; the second increases with $t$, so its values at the two edges enclose it on a cell, and $a_n(t) = e^{-n(h + t)}\,\mathbb{E}[e^{2nT}; T < t] + e^{-n(h - t)}\,\mathbb{P}(T > t)$. The program prints upper ends of $\mathsf{g}_n$, $\mathsf{o}_n$, $A_n$ and $\mathsf{N}_n$ for $n ≤ 8$ and of the tail, and the lower end 0.006072 of the result.

**The theorem of §2 on the minimum over the cap points.** `check_two_cap_local.py`, in ball arithmetic at 88 bits, with $s$ the ball of the whole range.

- **The cap coefficients** are taken in the basis $e^{nT}$, $e^{-nT}$ of the cap functions, which does not contain $h$: $ζ_σ = e^{-h} \mathsf{Z}_σ = e^{-\lvert t_σ \rvert + \mathrm{i} λ_σ}$ for a cap point at the ordinate $t_σ$ and longitude $λ_σ$. The Gram matrix of the mode $n$ has the diagonal $\tilde{\mathsf{g}}_n = \mathbb{E}\,e^{2nT}$ and the off-diagonal entry 1, and with $c_{n,σ} = \langle e_σ, \mathsf{B}_n \rangle$ the part of the variance that depends on the cap points is $\sum_n \frac{1}{8 n^2} \big(ζ^{[n]*} \tilde{\mathsf{G}}_n ζ^{[n]} + 2 \operatorname{Re}(ζ^{[n]*} c_n)\big)$; its gradient in $ζ_σ$ is $\sum_n \frac{1}{4 n^2}\,\overline{n ζ_σ^{n-1}}\,\big(\tilde{\mathsf{g}}_n ζ_σ^n + ζ_{σ'}^n + c_{n,σ}\big)$.
- **The band points** enter through $c_{n,\mathrm{N}} = \tilde{a}_n(t_1)\,e^{\mathrm{i} n θ} + \tilde{a}_n(t_2)\,e^{-\mathrm{i} n θ}$, $\tilde{a}_n(t) = \langle e^{nT}, e^{-n \lvert T - t \rvert} \rangle$, and $c_{n,\mathrm{S}}$ with $\tilde{a}_n(-t)$. At the edges of cells of width $\frac{1}{500}$ of $t$ the tables hold $\tilde{a}_n$ at the middle of the range of $s$, and for $s$ the whole range its derivatives $\partial_t \tilde{a}_n = n\,\big(e^{nt}\,\mathbb{P}(T > t) - e^{-nt}\,\mathbb{E}[e^{2nT}; T < t]\big)$ and $\partial_s \tilde{a}_n = e^{-nt}\,\mathbb{E}[\partial_s e^{2nT}; T < t]$, in both of which the terms from the moving cut cancel, and the bound $n^2 e^{n \lvert t \rvert} + 2 n e^{n \lvert t \rvert}\,\partial_t \mathbb{P}(T < t)$ of $\lvert \partial_t^2 \tilde{a}_n \rvert$. On a box, $\tilde{a}_n$ is the value at an edge and at the middle of $s$, plus the two first derivatives times the offsets, plus the second-order term in $t$; $\tilde{\mathsf{g}}_n$ likewise in $s$.
- **The minimizing cap coefficients.** At a point $ζ^0$ proposed in floating point the gradient of the first 16 modes is enclosed for all band points of the box and all $s$, and its Hessian on a box $X$ around $ζ^0$; with $C$ an approximate inverse of the midpoint of the Hessian, $ζ^0 - C\,\nabla + (I - C\,\mathsf{H}_{zz}(X))(X - ζ^0)$ lies in the interior of $X$, which gives a zero of the gradient in $X$ for each band point of the box and each $s$. The modes beyond the sixteenth enter the gradient and the Hessian through bounds, with the estimates of the tail in the proof of the lemma.
- **The Schur complement.** $\mathsf{H}_{zz}$ and $\mathsf{H}_{zb}$, the derivatives of the gradient in $(t_1, t_2, θ)$, are enclosed on the box times the image of $X$ from the closed forms; $\mathsf{H}_{bb}$ is the block of the band coordinates of the Hessian routine of `check.py`, evaluated on the box and the cap points $t_3 = -\ln \lvert ζ_{\mathrm{N}} \rvert$, $t_4 = \ln \lvert ζ_{\mathrm{S}} \rvert$, $λ_σ = \arg ζ_σ$ of the image, with 2048 panels of the phase. The three pivots of $\mathsf{H}_{bb} - \mathsf{H}_{bz} \mathsf{H}_{zz}^{-1} \mathsf{H}_{zb}$ must be positive.
- **The cover:** 16 pieces of $θ$ and boxes of eight cells in $t_1$ and $t_2$, bisected in the widest coordinate on a failure, down to one cell and an eighth of a piece of $θ$; boxes outside $t_1 ≥ \lvert t_2 \rvert$ are dropped.

The run accepts 9249 boxes after 18498 evaluations, none unresolved, in 1580 s. The smallest lower end of a pivot is 0.0000098, on a box that is accepted just before a bisection would be needed.

**The theorem of §2 outside $H$.** `check_two_cap_hole.py` runs the program for $[\frac{311}{400}, \frac{973}{1250}]$ at seven anchors with six further replacements in the copy of `two_cap_077_cover.cpp`: the value of a vertex is kept twice, for all cells of $λ_{bc}$ and for the cells outside $[\frac{21π}{32}, \frac{24π}{32}]$, and a rectangle whose four corners have both phases within 128 cells of the equator, the phase of the first band point being nonnegative by the reduction, takes the second. The run accepts 52840 rectangles over the seven anchors, on 57505 vertex values, none unresolved; the smallest accepted value at an anchor is between $\frac{65671}{2^{34}}$ and $\frac{75020}{2^{34}}$.

## 5. Validation

For §2:

Runs of 2026-12-08 with Python 3.13.18, python-flint 0.9.0, NumPy 2.5.3, SciPy 1.18.1.

- **Replay.** `check.py` ends with `PASS` in 10 s, with output identical to `certificate.log` apart from the version and time lines. `crosscheck.py` ends with `PASS`; its three smallest eigenvalues, 0.010140, 0.009385 and 0.007692, agree with `crosscheck.log` to 8 digits, and the distance of a finite difference from its enclosure is 2.2e-11, as in the log.
- **By hand.** The terms of the Hessian in the program against `configuration-variations.md` §4: the zonal covariances from $\mathbb{E} ε_j = \frac{2 U_j}{π}$ and $\mathbb{E} ε_j ε_l = 1 - \frac{2 \lvert U_j - U_l \rvert}{π}$, the terms of the moving phase, the pair terms and their placement in the matrix, the diagonal terms with the series of the derivative of $\operatorname{sinc}$, and the lift from seven to eight coordinates; the error bound of the rule for the gradient; the contraction argument; the growth. No error was found.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_neighbourhood_check.py` uses the general evaluation of the variance and the minimizer of the family of `numerics/conformal/checks/occupancy_equatorial_pair_check.py`, which take nothing from the programs of the replay. It computes no enclosure.

| quantity | ball arithmetic | binary64 |
|---|---|---|
| distance of the minimizer from the anchor, at the two ends of each of the 516 slabs | below 0.001356 | at most 0.000509 |
| gradient within the family at the anchor, 10 slabs | | of opposite signs at the two ends of each slab, of size 2.2e-5 to 2.6e-5 and 1.3e-5 to 1.4e-5 |
| smallest eigenvalue of the Hessian, at 6 random points and 4 corners of the box, 10 slabs at both ends | above $\frac{1}{1024}$ = 0.000977 | 0.00749 to 0.01003 |
| smallest $(\mathcal{V}_s - \min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s) / \lVert \mathbf{y} - \mathbf{y}_{\mathrm{e}} \rVert_2^2$ at the same points | at least $\frac{1}{2048}$ = 0.000488 | 0.0108 |

The enclosures of §2 rest on the one program.

**The lemma on the cap coefficients and the two further theorems of §2.**

- **By hand.** The lemma on the convexity in the cap coefficients: the second derivative of a mode, the bounds $\mathsf{N}_n$, the coefficients $l_{n,σ}$ and the tail. For the theorem on the minimum over the cap points: the variance in the basis without $h$ and its gradient; the derivatives of $\tilde{a}_n$ in $t$ and in $s$ and the cancellation of the terms from the cut; the Krawczyk test; the Schur complement as the Hessian of the minimum; the cap coordinates of the image; the two symmetries that reduce $H$. For the theorem outside $H$: the two values of a vertex and the alignment of the hole with the bisection and with the cells of $λ_{bc}$.
- **Runs,** on 2026-12-10 with Python 3.13.18, python-flint 0.9.0, NumPy 2.5.3, SciPy 1.18.1 and GCC 13.3.0, each ending with `PASS`: `convexity_cap_coefficients.py` in 1 s; `check_two_cap_local.py` in 1580 s; `check_two_cap_hole.py` in 2044 s on two cores.
- **Separate evaluations,** in binary64, none with an enclosure: `numerics/conformal/checks/occupancy_gap_cap_convexity_check.py` for the lemma; `numerics/conformal/checks/occupancy_gap_neighbourhood_branch_check.py` and `numerics/conformal/checks/occupancy_gap_two_cap_local_check.py` for the theorem on the minimum over the cap points, the first from the general evaluation of the variance alone, the second against the blocks of the program; `numerics/conformal/checks/occupancy_gap_neighbourhood_radius_check.py` for the Hessian in seven coordinates.

| quantity | proved or enclosed | binary64 |
|---|---|---|
| smallest eigenvalue of the Hessian in the cap coefficients, 40 band points of $H$ and 150 pairs of cap coefficients of the closed disk each, at $s$ = 0.7775 and 0.779 | at least 0.006 | 0.0242, 0.0248; on $\lvert t \rvert ≤ 0.3$ and $λ_{bc}$ between $\frac{18π}{32}$ and $\frac{27π}{32}$: 0.0203, 0.0217 |
| eigenvalues of the Schur complement at $\mathbf{y}_{\mathrm{e}}$, $s$ = 0.7775, 0.778818, 0.779 | positive on $H$ | 0.0391, 0.1442, 0.1925; 0.0390, 0.1432, 0.1926; 0.0390, 0.1430, 0.1926 |
| smallest eigenvalue of the Schur complement along the minimizing cap points, 10 random band points with every coordinate between half and the whole of $R$ from those of the family, $R$ = 0.06, 0.1, 0.2 | positive on $H$ | at least 0.0373, 0.0349, 0.0233 over the three inclinations |
| the Schur complement from the blocks of the program against central differences of the variance, 15 points, three inclinations | | entries within 0.00012; the cap coordinates within $1.5 × 10^{-7}$ |
| smallest eigenvalue of the Hessian in seven coordinates, 14 random points with every coordinate up to $R$ from $\mathbf{y}_{\mathrm{e}}$, $R$ = 0.003, 0.06, 0.1, 0.15 | above $\frac{1}{1024}$ at 0.003 | 0.0075, at least 0.0043, at least 0.0025, negative at two of the three inclinations |

## 6. Scope

All statements concern four cone points of weight $\frac{1}{2}$ under $μ_i$ for one orbit.

- **Proved:** the lemma of §2 on the convexity in the cap coefficients, with constants enclosed by `convexity_cap_coefficients.py`; the reduction of the theorem of §2 to its enclosures and its corollary, given the sign of $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$; the reductions of the two further theorems of §2 to their enclosures; the theorems of §3, given those of `mercator-limit.md` §4 to §6 and of §2 and the sign of $\min_{\mathcal{C}_{\mathrm{e}}} \mathcal{V}_s - \mathcal{V}_s(A_{\mathrm{M}})$.
- **Resting on one program each:** the theorem of §2 on the minimum over the cap points on 9249 boxes in ball arithmetic, with the Hessian routine of the program for the boxes $D_k$; the theorem of §2 outside $H$ on 52840 rectangles at seven anchors; the position of the minimizer in each box of §2, the positions of the cone points against the band and the pivots, in ball arithmetic.
- **Numerical:** the paragraphs of §2 marked as numerical or as in floating point, and the right columns of the tables of §5.

The questions left open are in `open-questions.md`.
