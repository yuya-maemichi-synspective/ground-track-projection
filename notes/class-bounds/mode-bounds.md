# Lower bounds of the variance through the modes

Companion note to `report.md`. It collects the lower bounds of the variance that hold at every inclination and that are shared by the proofs of the Mercator limit, of the identification of the minimizer and of the theorem at $s = \frac{23}{25}$. It builds on `closure.md` and `classification.md`; it states no range of inclinations in which a configuration is optimal.

## Result

Throughout, $ι$ is the effective inclination of the orbit and $s = \sin ι$. A minimizer of the variance other than Mercator has two, three or four cone points in the closed band and at most one in each cap (`classification.md` §4). For each of these cases the note gives lower bounds of the variance of every configuration of the case.

- Two cone points of the band bound the azimuthal part through a nonnegative test function, $\mathcal{T}_m$ and $B_{\mathrm{pair}}$. With the zonal part this gives the bounds $\mathcal{L}_s(ξ_b, ξ_c)$ and $\mathcal{L}_{s,κ}$, functions of the latitudes of the band points alone, with azimuthal terms nonincreasing in $s$, and the bound $\mathcal{L}^{\ast}_s ≥ \mathcal{L}_{s,2}$ with one longitude difference for the whole track (§2).
- With two cone points in the band and one in each cap, the two cap points are projected out mode by mode, which gives the bound $\mathcal{L}^{\mathrm{P}}_s$ (§3). The contribution of a cap point to the mode $n$ is the $n$-th power of one number, and coupling the first two or the first three modes, for each cap or for the two caps together, adds a nonnegative term to the projection bound (§4).
- With three cone points in the band and one in a cap, the projection gives the bound $\mathcal{L}^{\mathrm{P}}_{s,3,N}$, whose minimum over the two free angles is bounded from its values on a mesh (§5).
- With four cone points in the band the truncation $\mathcal{V}^{(N)}_s$ of the sum over the modes is a lower bound for every $N$ (§6).
- The cap coefficient $c_n(t)$ and its first two derivatives are bounded by multiples of $ρ^n$ (§7).
- For the polar orbit every $\lVert \mathsf{B}_n \rVert^2$ and the second derivatives of the zonal part are elementary (§8).
- For $0 < s < 1$ the second derivative of the ordinate $T$ in the phase is at most $\frac{s}{1 - s^2}$ in modulus (§9).

All statements are proved by hand and use no enclosure. The values quoted for $B_{\mathrm{pair}}$ in §2 and the checks of §11 are numerical; two steps are also checked by a solver and by computer algebra (§11).

## 1. Prerequisites

The note uses the following, by section of the note cited.

- `occupancy-covariance-kernel.md` §5, §8: the Mercator ordinates $T = \operatorname{artanh} X$ of the track and $t_a = \operatorname{artanh} y_a$ of a cone point, with $r_a = e^{-\lvert T - t_a \rvert}$ and $\ln C_a = \lvert T - t_a \rvert - \ln\cosh T - \ln\cosh t_a$; the density $h_i$ of $T$ on $\lvert T \rvert < β = \operatorname{artanh} s$; the variance $\mathcal{V}_s(A_{\mathrm{M}})$ of Mercator, the configuration $A_{\mathrm{M}}$ with two cone points at each pole.
- `configuration-variations.md` §1: the variance in the form $\operatorname{Var} f + \frac{1}{8} \sum_{n ≥ 1} \lVert \mathsf{B}_n \rVert^2 / n^2$, used in §5 and §6.
- `closure.md` §4: the zonal field of a cone point of a cap on the band.
- `classification.md` §2: the power sums $\mathcal{A}_n$ of the four numbers $u_j$, the coefficients $c_{m,n}$ with the nonnegative function $Ψ_m$, the bound $B$ through one cone point and the bound $\mathcal{L}_s(ξ)$, nonincreasing in $s$.
- `classification.md` §4: a minimizer other than Mercator has at most one cone point in each cap.

Expectations, norms and inner products are those of the phase $U$, uniform on $[-\frac{π}{2}, \frac{π}{2}]$, with $T = \operatorname{artanh}(s \sin U)$; $r_j = e^{-\lvert T - t_j \rvert}$.

## 2. Two cone points of the band

By `classification.md` §4 a minimizer other than Mercator has at most one cone point in each cap, hence $κ ≥ 2$ cone points in the closed band. With $n_N$, $n_S$ the numbers in the two caps, $(n_N, κ, n_S)$ is $(1, 2, 1)$, $(1, 3, 0)$, $(0, 3, 1)$ or $(0, 4, 0)$. The estimate of `classification.md` §2 uses one of these points. This section uses two of them, then all $κ$ together with the zonal part, and last two of them with their longitude difference held fixed along the track.

*Lemma (two cone points).* Let $m ≥ 2$ and let two of the four numbers $u_j$ have moduli $r_1$, $r_2$ and arguments $λ_1$, $λ_2$, with the difference $λ_{12} = λ_1 - λ_2$. Then

$$\sum_{n ≥ 1} \frac{\lvert \mathcal{A}_n \rvert^2}{n^2} ≥ \mathcal{T}_m(r_1, r_2, λ_{12}), \qquad \mathcal{T}_m(r_1, r_2, θ) := \frac{\big[\big(\sum_{n=1}^m c_{m,n} (r_1^n + r_2^n)(1 + \cos nθ) - 2\big)^{+}\big]^2}{2 \sum_{n=1}^m n^2 c_{m,n}^2 (1 + \cos nθ)}.$$

*Proof.* Let $Ψ_m(z) = 1 + 2 \operatorname{Re} \sum_{n=1}^m c_{m,n} z^n ≥ 0$ on the closed disk, as in `classification.md` §2. Summing $Ψ_m(u_j e^{-\mathrm{i}λ_1}) + Ψ_m(u_j e^{-\mathrm{i}λ_2})$ over the four numbers gives $8 + 2 \operatorname{Re} \sum_n c_{m,n} \mathcal{A}_n (e^{-\mathrm{i}nλ_1} + e^{-\mathrm{i}nλ_2})$. The terms of the two selected numbers add up to $4 + 2 \sum_n c_{m,n} (r_1^n + r_2^n)(1 + \cos nλ_{12})$ and the others are nonnegative, so

$$\operatorname{Re} \sum_{n=1}^m c_{m,n}\,\mathcal{A}_n \big(e^{-\mathrm{i}nλ_1} + e^{-\mathrm{i}nλ_2}\big) ≥ \sum_{n=1}^m c_{m,n} (r_1^n + r_2^n)(1 + \cos nλ_{12}) - 2.$$

The left side is at most $\sum_n \frac{\lvert \mathcal{A}_n \rvert}{n} \cdot n c_{m,n} \lvert e^{-\mathrm{i}nλ_1} + e^{-\mathrm{i}nλ_2} \rvert$ with $\lvert e^{-\mathrm{i}nλ_1} + e^{-\mathrm{i}nλ_2} \rvert^2 = 2 (1 + \cos nλ_{12})$, and the Cauchy–Schwarz inequality gives the claim. The denominator is positive: $1 + \cos θ$ and $1 + \cos 2θ$ do not vanish together. ∎

$\mathcal{T}_m$ is nondecreasing in $r_1$ and in $r_2$, since every coefficient $c_{m,n} (1 + \cos nθ)$ is nonnegative. Let

$$B_{\mathrm{pair}}(r) = \max_{m \in \{32, 40\}}\ \min_{0 ≤ θ ≤ π} \mathcal{T}_m(r, r, θ),$$

nondecreasing in $r$ and independent of the longitudes. For two of the four numbers with moduli $r_{(1)} ≥ r_{(2)}$, the lemmas of `classification.md` §2 applied to the first and the lemma above applied to both give

$$\sum_{n ≥ 1} \frac{\lvert \mathcal{A}_n \rvert^2}{n^2} ≥ \max\big\{B(r_{(1)}),\ B_{\mathrm{pair}}(r_{(2)})\big\}.$$

$B_{\mathrm{pair}}$ vanishes for $r ≤ 0.63$ and exceeds $B$ for $r ≥ 0.77$; at $r = 1$ it is 0.65 against 0.33 (§11).

**The bounds.** Let the cone points of the closed band have $\tanh t_j = s\,ξ_j$, $\lvert ξ_j \rvert ≤ 1$, $j = 1, \dots, κ$, and at each ordinate $T$ of the track let $r_{(1)}(T) ≥ r_{(2)}(T)$ be the two largest of the radii $e^{-\lvert T - t_j \rvert}$. The inequality above holds at every $T$ for the two cone points that realize them; these may change with $T$, and the minimum over $θ$ is taken separately at each $T$. For two cone points of the band, with every generalized configuration $A$ containing them,

$$\mathcal{V}_s(A) ≥ \mathcal{L}_s(ξ_b, ξ_c) := \tfrac{1}{8}\,\mathbb{E} \max\big\{B(r_{(1)}),\ B_{\mathrm{pair}}(r_{(2)})\big\}.$$

On the band a cone point of the northern cap has $\ln C_j = -T - \ln\cosh T$ up to a constant and one of the southern cap $T - \ln\cosh T$ (`closure.md` §4), so the zonal field of a generalized configuration with $κ$ points in the closed band and $n_N$, $n_S$ in the caps is, up to a constant,

$$f_κ(T) = \tfrac{1}{4} \sum_{j=1}^{κ} \lvert T - t_j \rvert + \tfrac{n_S - n_N}{4}\,T - \ln\cosh T,$$

whatever the positions inside the caps. Hence

$$\mathcal{V}_s(A) ≥ \mathcal{L}_{s,κ}(ξ_1, \dots, ξ_κ) := \operatorname{Var} f_κ + \tfrac{1}{8}\,\mathbb{E} \max\big\{B(r_{(1)}),\ B_{\mathrm{pair}}(r_{(2)})\big\},$$

a function of the latitudes of the band points alone: the positions in the caps and all longitudes are eliminated. The zonal and the azimuthal term are evaluated at the same latitudes.

*Claim.* For fixed $ξ_j$ the azimuthal terms of $\mathcal{L}_s(ξ_b, ξ_c)$ and $\mathcal{L}_{s,κ}$ are nonincreasing in $s$.

*Proof.* Each $\lvert T - t_j \rvert$ is nondecreasing in $s$ at fixed $\sin U$ and $ξ_j$ (`classification.md` §2), so each radius and both order statistics are nonincreasing, and $B$, $B_{\mathrm{pair}}$ are nondecreasing. ∎

The zonal term has no such monotonicity and is enclosed over intervals of $s$.

**One longitude difference.** Let $κ = 2$, with band points $b$, $c$ of longitude difference $λ_{bc} = λ_b - λ_c$, the same at every ordinate of the track. With the two radii kept separate, let

$$B^{\ast}(T, λ_{bc}) = \max\big\{B(r_b),\ B(r_c),\ \mathcal{T}_{32}(r_b, r_c, λ_{bc}),\ \mathcal{T}_{40}(r_b, r_c, λ_{bc})\big\}.$$

At every $T$ the lemmas give $\sum_n \lvert \mathcal{A}_n \rvert^2 / n^2 ≥ B^{\ast}(T, λ_{bc})$, so

$$\mathcal{V}_s(A) ≥ \mathcal{L}^{\ast}_s(ξ_b, ξ_c) := \operatorname{Var} f_2 + \tfrac{1}{8} \min_{0 ≤ λ_{bc} ≤ π} \mathbb{E}\,B^{\ast}(T, λ_{bc}).$$

The expectation is taken before the minimum. Since $\mathcal{T}_m$ is nondecreasing in both radii, $\min_{λ_{bc}} \mathbb{E} B^{\ast} ≥ \mathbb{E} \min_{λ_{bc}} B^{\ast} ≥ \mathbb{E} \max\{B(r_{(1)}), B_{\mathrm{pair}}(r_{(2)})\}$, so $\mathcal{L}^{\ast}_s ≥ \mathcal{L}_{s,2}$. For fixed $ξ_b$, $ξ_c$ and $λ_{bc}$, $B^{\ast}$ is nondecreasing in each radius, so $\min_{λ_{bc}} \mathbb{E} B^{\ast}$ is nonincreasing in $s$ like the azimuthal terms above. For a partition of $[0, π]$ into cells $I$,

$$\min_{λ_{bc}} \mathbb{E}\,B^{\ast}(T, λ_{bc}) ≥ \min_I\ \mathbb{E} \inf_{λ_{bc} \in I} B^{\ast}(T, λ_{bc}),$$

which is the form in which the bound is enclosed. For $κ = 3, 4$ the pair with the two largest radii changes with $T$, a fixed pair does not dominate $\mathcal{L}_{s,κ}$, and $\mathcal{L}_{s,κ}$ is kept.

## 3. Two cone points in the band and one in each cap: the projection

Let $κ = 2$, as at the end of §2. A minimizer other than Mercator then has one cone point in each cap (`classification.md` §4), and the Fourier sums of these two are spanned by two functions of $T$, whatever their positions.

*Lemma (projection with one cone point in each cap).* Let the band points $b$, $c$ have longitude difference $λ_{bc}$, and let the two other cone points lie one in the northern and one in the southern cap, poles included. For $n ≥ 1$ let $Π_n$ be the orthogonal projection of $L^2(μ_i)$ onto the span of $\cosh nT$ and $\sinh nT$, and

$$\hat{r}_{j,n} = r_j^n - Π_n r_j^n, \qquad a_{j,n} = \mathbb{E}\,\hat{r}_{j,n}^2, \qquad d_n = \mathbb{E}\,\hat{r}_{b,n} \hat{r}_{c,n}.$$

Then for every $N$

$$\mathcal{V}_s(A) ≥ \operatorname{Var} f_2 + \tfrac{1}{8} \sum_{n=1}^{N} \frac{a_{b,n} + a_{c,n} + 2 d_n \cos nλ_{bc}}{n^2},$$

each term of the sum being nonnegative.

*Proof.* A cone point in the northern cap has $r_j = e^{T - t_j}$ on the whole track, so $u_j^n = e^{nT} w^n$ with the constant $w = e^{-t_j + \mathrm{i}λ_j}$; one in the southern cap has $u_j^n = e^{-nT} w^n$ with $w = e^{t_j + \mathrm{i}λ_j}$; at a pole $w = 0$. Both lie in the complex span of $\cosh nT$ and $\sinh nT$. The projection $1 - Π_n$, extended to complex functions, does not increase the norm, annihilates the two cap terms and maps the real functions $r_b^n$, $r_c^n$ to real ones, so

$$\mathbb{E} \lvert \mathcal{A}_n \rvert^2 ≥ \mathbb{E}\,\big\lvert e^{\mathrm{i}nλ_b} \hat{r}_{b,n} + e^{\mathrm{i}nλ_c} \hat{r}_{c,n} \big\rvert^2 = a_{b,n} + a_{c,n} + 2 d_n \cos nλ_{bc}.$$

The two cap points add a constant to the zonal field, which is $f_2$ up to it. ∎

The two functions are orthogonal, one being even and one odd in $T$. For any real $α_j$, $ν_j$ and $v_j = r_j^n - α_j \cosh nT - ν_j \sinh nT$,

$$\mathbb{E}\,\hat{r}_{i,n} \hat{r}_{j,n} = \mathbb{E}\,v_i v_j - \frac{\mathbb{E}[v_i \cosh nT]\ \mathbb{E}[v_j \cosh nT]}{\mathbb{E} \cosh^2 nT} - \frac{\mathbb{E}[v_i \sinh nT]\ \mathbb{E}[v_j \sinh nT]}{\mathbb{E} \sinh^2 nT},$$

since $v_j$ and $r_j^n$ differ by an element of the span; with $α_j$, $ν_j$ near the projection coefficients the three terms are enclosed without cancellation. Let

$$\mathcal{L}^{\mathrm{P}}_s(ξ_b, ξ_c) := \operatorname{Var} f_2 + \tfrac{1}{8} \min_{0 ≤ λ_{bc} ≤ π} \sum_{n=1}^{6} \frac{a_{b,n} + a_{c,n} + 2 d_n \cos nλ_{bc}}{n^2},$$

with one $λ_{bc}$ for the six modes. It is a lower bound of the variance of every configuration with the band points at $ξ_b$, $ξ_c$ and one cone point in each cap, and it depends on $s$ without the monotonicity of the azimuthal terms above, so both of its terms are enclosed over intervals of $s$. This projection differs from that of `classification.md` §4, which removes two cone points of one cap.

## 4. Two cone points in the band and one in each cap: the cap coefficients

Let a p2 configuration have two cone points in the closed band, with ordinates $t_b, t_c$, $t_j = \operatorname{artanh}(s ξ_j)$, $-1 ≤ ξ_j ≤ 1$, and the longitude difference $λ_{bc}$, and one cone point in each open cap, at any position, a pole included. The two cap points contribute $\mp \frac{1}{4} T$ to the zonal function, which cancel, and constant multiples of $e^{nT}$ and $e^{-nT}$ to the mode $n$. Two lower bounds of §2 and §3 hold for it:

$$\mathcal{V}_s ≥ \mathcal{L}_{s,2} ≥ \operatorname{Var} f_2 + \tfrac{1}{8}\,\mathbb{E}\,B(\max(r_b, r_c)), \qquad f_2 = \tfrac{1}{4} \lvert T - t_b \rvert + \tfrac{1}{4} \lvert T - t_c \rvert - \ln\cosh T,$$

with the nondecreasing bound $B$ through one cone point, and, with $Π_n$ the projection onto the span of $e^{nT}$ and $e^{-nT}$ and $\hat{r}_{j,n} = (1 - Π_n)\,r_j^n$,

$$\mathcal{V}_s ≥ \operatorname{Var} f_2 + \tfrac{1}{8} \sum_{n=1}^{24} \frac{\lVert \hat{r}_{b,n} + e^{\mathrm{i} n λ_{bc}}\,\hat{r}_{c,n} \rVert^2}{n^2},$$

whose minimum over $λ_{bc}$ is the bound $\mathcal{L}^{\mathrm{P}}_s$ with 24 modes. At $ξ_j = \pm 1$ the function $r_j^n$ is a multiple of $e^{\pm nT}$ and $\hat{r}_{j,n} = 0$; both bounds are continuous up to the edges.

**The cap coefficients in two modes.** The projection treats the contribution of a cap point to each mode as a free multiple of $e^{\pm nT}$. It is the $n$-th power of one number. Fix $h ≥ \operatorname{artanh} s$. A cone point of the northern cap at the ordinate $t_{\mathrm{N}}$ and longitude $λ_{\mathrm{N}}$ contributes $r^n e^{\mathrm{i} n λ_{\mathrm{N}}} = \mathsf{Z}_{\mathrm{N}}^n\,e^{n(T - h)}$ to the mode $n$, with $\mathsf{Z}_{\mathrm{N}} = e^{h - t_{\mathrm{N}} + \mathrm{i} λ_{\mathrm{N}}}$; one of the southern cap contributes $\mathsf{Z}_{\mathrm{S}}^n\,e^{-n(T + h)}$, with $\mathsf{Z}_{\mathrm{S}} = e^{h - \lvert t_{\mathrm{S}} \rvert + \mathrm{i} λ_{\mathrm{S}}}$; $\mathsf{Z}_σ = 0$ at a pole, and $\lvert \mathsf{Z}_σ \rvert ≤ \mathsf{R}$ for any $\mathsf{R} ≥ e^{h - \operatorname{artanh} s}$. With the band sum $\mathsf{B}_n = r_b^n + e^{\mathrm{i} n λ_{bc}} r_c^n$ and the map $\mathsf{K}_n(v_{\mathrm{N}}, v_{\mathrm{S}}) = v_{\mathrm{N}}\,e^{n(T - h)} + v_{\mathrm{S}}\,e^{-n(T + h)}$ from $\mathbb{C}^2$ to the functions of the phase,

$$\mathcal{V}_s = \operatorname{Var} f_2 + \sum_{n ≥ 1} \frac{\lVert \mathsf{B}_n + \mathsf{K}_n(\mathsf{Z}_{\mathrm{N}}^n, \mathsf{Z}_{\mathrm{S}}^n) \rVert^2}{8 n^2}.$$

Let $\hat{\mathsf{Z}}_n = (\hat{\mathsf{Z}}_{n,\mathrm{N}}, \hat{\mathsf{Z}}_{n,\mathrm{S}})$ be the pair that minimizes $\lVert \mathsf{B}_n + \mathsf{K}_n(v) \rVert$ over $v \in \mathbb{C}^2$, so that $\mathsf{B}_n + \mathsf{K}_n(\hat{\mathsf{Z}}_n) = (1 - Π_n)\,\mathsf{B}_n$, and let $\mathsf{q}_n$ be the smallest eigenvalue of the Gram matrix of $e^{n(T - h)}$ and $e^{-n(T + h)}$, divided by $8 n^2$. The two functions are independent for $s > 0$, so $\mathsf{q}_n > 0$.

*Lemma (coupling of the first two modes).* For every position of the two cap points,

$$\mathcal{V}_s ≥ \operatorname{Var} f_2 + \sum_{n=1}^{24} \frac{\lVert (1 - Π_n)\,\mathsf{B}_n \rVert^2}{8 n^2} + \sum_{σ = \mathrm{N}, \mathrm{S}} \frac{\lvert \hat{\mathsf{Z}}_{1,σ}^2 - \hat{\mathsf{Z}}_{2,σ} \rvert^2}{(\mathsf{R} + \lvert \hat{\mathsf{Z}}_{1,σ} \rvert)^2 / \mathsf{q}_1 + 1 / \mathsf{q}_2}.$$

*Proof.* The functions $(1 - Π_n) \mathsf{B}_n$ and $\mathsf{K}_n(v)$ are orthogonal, so $\lVert \mathsf{B}_n + \mathsf{K}_n(\mathsf{Z}^{[n]}) \rVert^2 = \lVert (1 - Π_n) \mathsf{B}_n \rVert^2 + \lVert \mathsf{K}_n(\mathsf{Z}^{[n]} - \hat{\mathsf{Z}}_n) \rVert^2$ with $\mathsf{Z}^{[n]} = (\mathsf{Z}_{\mathrm{N}}^n, \mathsf{Z}_{\mathrm{S}}^n)$, and the second term divided by $8 n^2$ is at least $\mathsf{q}_n \sum_σ \lvert \mathsf{Z}_σ^n - \hat{\mathsf{Z}}_{n,σ} \rvert^2$. Keep the first terms up to $n = 24$ and the second for $n = 1, 2$. For one cap write $a = \hat{\mathsf{Z}}_{1,σ}$, $d = \hat{\mathsf{Z}}_{2,σ}$, $w = \mathsf{Z}_σ$. Then

$$\lvert a^2 - d \rvert ≤ \lvert a^2 - w^2 \rvert + \lvert w^2 - d \rvert ≤ (\mathsf{R} + \lvert a \rvert)\,\lvert w - a \rvert + \lvert w^2 - d \rvert,$$

and by the Cauchy–Schwarz inequality the square of the right side is at most $\big((\mathsf{R} + \lvert a \rvert)^2 / \mathsf{q}_1 + 1 / \mathsf{q}_2\big)\big(\mathsf{q}_1 \lvert w - a \rvert^2 + \mathsf{q}_2 \lvert w^2 - d \rvert^2\big)$. $\blacksquare$

The last term of the lemma measures how far the coefficients that the projection would choose in the first two modes are from the first and second power of one number. It does not depend on the cap points.

**The cap coefficients in three modes.** At the band points of the minimizer of the equatorial-pair family the projection gives away most in the third mode (`open-questions.md`), which the last lemma does not see. The same splitting keeps the first three modes.

*Lemma (coupling of the first three modes).* For every position of the two cap points and every $N ≥ 3$,

$$\mathcal{V}_s ≥ \operatorname{Var} f_2 + \sum_{n=1}^{N} \frac{\lVert (1 - Π_n)\,\mathsf{B}_n \rVert^2}{8 n^2} + \sum_{σ = \mathrm{N}, \mathrm{S}}\ \min_{\lvert w \rvert ≤ \mathsf{R}}\ \sum_{n=1}^{3} \mathsf{q}_n\,\lvert w^n - \hat{\mathsf{Z}}_{n,σ} \rvert^2.$$

*Proof.* As in the proof of the lemma on two modes, $\lVert \mathsf{B}_n + \mathsf{K}_n(\mathsf{Z}^{[n]}) \rVert^2 / (8 n^2) ≥ \lVert (1 - Π_n) \mathsf{B}_n \rVert^2 / (8 n^2) + \mathsf{q}_n \sum_σ \lvert \mathsf{Z}_σ^n - \hat{\mathsf{Z}}_{n,σ} \rvert^2$. Keep the first terms up to $n = N$ and the second for $n ≤ 3$. For each cap the second terms are the value at $w = \mathsf{Z}_σ$ of one function of $w$, and $\lvert \mathsf{Z}_σ \rvert ≤ \mathsf{R}$. $\blacksquare$

**The two caps together.** The lemma on three modes replaces the Gram matrix of the two cap functions of a mode by its smallest eigenvalue, which separates the two caps. With $h = \operatorname{artanh} s$ the Gram matrix of $e^{n(T - h)}$ and $e^{-n(T + h)}$ has the diagonal $\mathsf{g}_n = \mathbb{E}\,e^{-2n(h - T)}$ and the off-diagonal entry $\mathsf{o}_n = e^{-2nh}$, so for $v \in \mathbb{C}^2$

$$\frac{\lVert \mathsf{K}_n(v) \rVert^2}{8 n^2} = \mathsf{q}_n \big(\lvert v_{\mathrm{N}} \rvert^2 + \lvert v_{\mathrm{S}} \rvert^2\big) + \mathsf{k}_n\,\lvert v_{\mathrm{N}} + v_{\mathrm{S}} \rvert^2, \qquad \mathsf{q}_n = \frac{\mathsf{g}_n - \mathsf{o}_n}{8 n^2}, \quad \mathsf{k}_n = \frac{\mathsf{o}_n}{8 n^2}.$$

*Lemma (three modes, the two caps together).* For every position of the two cap points, every $N ≥ 3$, and all complex $μ_1, μ_2, μ_3$ and real $ϱ_n$ with $0 ≤ \mathsf{q}_n ϱ_n ≤ \mathsf{k}_n$,

$$\mathcal{V}_s ≥ \operatorname{Var} f_2 + \sum_{n=1}^{N} \frac{\lVert (1 - Π_n)\,\mathsf{B}_n \rVert^2}{8 n^2} + \sum_{σ}\ \min_{\lvert w \rvert ≤ \mathsf{R}}\ \sum_{n=1}^{3} \mathsf{q}_n\,\lvert w^n - \hat{\mathsf{Z}}_{n,σ} + ϱ_n μ_n \rvert^2 - \sum_{n=1}^{3} \mathsf{q}_n ϱ_n (2 ϱ_n + 1)\,\lvert μ_n \rvert^2.$$

*Proof.* As before, with the identity above for $v = \mathsf{Z}^{[n]} - \hat{\mathsf{Z}}_n$, $n ≤ 3$, in place of the bound by $\mathsf{q}_n$. Write $d_σ = \mathsf{Z}_σ^n - \hat{\mathsf{Z}}_{n,σ}$. For every complex $μ$, $\lvert x \rvert^2 ≥ 2 \operatorname{Re}(\bar{μ} x) - \lvert μ \rvert^2$, so $\mathsf{k}_n \lvert d_{\mathrm{N}} + d_{\mathrm{S}} \rvert^2 ≥ \mathsf{q}_n ϱ_n \big(2 \operatorname{Re}(\bar{μ}_n (d_{\mathrm{N}} + d_{\mathrm{S}})) - \lvert μ_n \rvert^2\big)$, and $\mathsf{q}_n \lvert d_σ \rvert^2 + 2 \mathsf{q}_n ϱ_n \operatorname{Re}(\bar{μ}_n d_σ) = \mathsf{q}_n \lvert d_σ + ϱ_n μ_n \rvert^2 - \mathsf{q}_n ϱ_n^2 \lvert μ_n \rvert^2$. The sum over the two caps and the three modes separates the caps, and each cap coefficient lies in the disk. $\blacksquare$

With $μ_n = 0$ this is the lemma on three modes. The bound is largest for $μ_n$ equal to $d_{\mathrm{N}} + d_{\mathrm{S}}$ at the minimizing cap coefficients, and any $μ_n$ gives a bound.

## 5. Three cone points in the band and one in a cap

Let a p2 configuration have three cone points in the closed band, with ordinates $t_j = \operatorname{artanh}(s ξ_j)$, $-1 ≤ ξ_j ≤ 1$, and longitudes $λ_1 = 0$, $λ_2 = θ$, $λ_3 = ψ$ after a rotation, and the fourth in the open northern cap, at the ordinate $t_c > \operatorname{artanh} s$ and the longitude $λ_c$, or at the pole. Expectations, norms and inner products are those of the phase $U$, uniform on $[-\frac{π}{2}, \frac{π}{2}]$, with $T = \operatorname{artanh}(s \sin U)$; $r_j = e^{-\lvert T - t_j \rvert}$.

*Lemma (projection with one cone point in a cap).* Let $\mathsf{E}_n = e^{n (T - \operatorname{artanh} s)}$, and for $j, l \in \{1, 2, 3\}$

$$\mathsf{G}^{(n)}_{jl} = \mathbb{E}[r_j^n r_l^n] - \frac{\mathbb{E}[r_j^n \mathsf{E}_n]\,\mathbb{E}[r_l^n \mathsf{E}_n]}{\mathbb{E}[\mathsf{E}_n^2]}, \qquad \mathsf{D}_n = \sum_j \mathsf{G}^{(n)}_{jj} + 2 \mathsf{G}^{(n)}_{12} \cos nθ + 2 \mathsf{G}^{(n)}_{13} \cos nψ + 2 \mathsf{G}^{(n)}_{23} \cos n(θ - ψ).$$

Then for every $N ≥ 1$

$$\mathcal{V}_s ≥ \mathcal{L}^{\mathrm{P}}_{s,3,N} := \operatorname{Var}\Big[\tfrac{1}{4} \sum_{j=1}^{3} \lvert T - t_j \rvert - \tfrac{1}{4} T - \ln\cosh T\Big] + \tfrac{1}{8} \sum_{n=1}^{N} \frac{\mathsf{D}_n}{n^2},$$

for every position of the cap point. Every $\mathsf{D}_n$ is nonnegative.

*Proof.* In the variance of `configuration-variations.md` §1, the cap point contributes $\frac{1}{4} (t_c - T)$ to $f$, which is $-\frac{1}{4} T$ up to a constant, and to the sum over the modes $r_c^n e^{\mathrm{i} n λ_c} = \mathsf{Z}^n \mathsf{E}_n$ with $\mathsf{Z} = e^{\operatorname{artanh} s - t_c + \mathrm{i} λ_c}$, and $\mathsf{Z} = 0$ at the pole. With $\mathsf{B}_n = \sum_{j=1}^{3} r_j^n e^{\mathrm{i} n λ_j}$,

$$\mathcal{V}_s = \operatorname{Var} f + \tfrac{1}{8} \sum_{n ≥ 1} \frac{\lVert \mathsf{B}_n + \mathsf{Z}^n \mathsf{E}_n \rVert^2}{n^2}.$$

Let $Π_{\mathsf{E}_n}$ be the orthogonal projection onto the line spanned by the real function $\mathsf{E}_n$. Then $\lVert \mathsf{B}_n + \mathsf{Z}^n \mathsf{E}_n \rVert^2 = \lVert (1 - Π_{\mathsf{E}_n})\,\mathsf{B}_n \rVert^2 + \mathbb{E}[\mathsf{E}_n^2]\,\lvert \mathsf{Z}^n + \mathbb{E}[\mathsf{B}_n \mathsf{E}_n] / \mathbb{E}[\mathsf{E}_n^2] \rvert^2 ≥ \lVert (1 - Π_{\mathsf{E}_n})\,\mathsf{B}_n \rVert^2$, and $\lVert (1 - Π_{\mathsf{E}_n})\,\mathsf{B}_n \rVert^2 = \mathsf{D}_n$ by expansion, since $\mathsf{G}^{(n)}_{jl}$ is the inner product of $(1 - Π_{\mathsf{E}_n})\,r_j^n$ and $(1 - Π_{\mathsf{E}_n})\,r_l^n$. The modes beyond $N$ are dropped. $\blacksquare$

The bound uses the cap point through the term $-\frac{1}{4} T$ and through the projection, and the longitudes through $θ$ and $ψ$; the bound $\mathcal{L}_{s,3}$ of §2 uses neither. All its terms are continuous up to $ξ_j = \pm 1$: at $ξ_j = 1$, $r_j^n = \mathsf{E}_n$ and $(1 - Π_{\mathsf{E}_n})\,r_j^n = 0$. A cap point in the south is the mirror image.

*The chord inequality.* A continuous function on an interval of length $\ell$ whose second derivative is at most $C$ lies above its chord less $\frac{C \ell^2}{8}$, since the subtraction of $\frac{C}{2} x^2$ leaves a concave function.

*Lemma (the two angles on a mesh).* At fixed $s$ and band phases write $\mathcal{L}^{\mathrm{P}}_{s,3,20} - \mathcal{V}_s(A_{\mathrm{M}}) = z + L_{12}(θ) + L_{13}(ψ) + L_{23}(θ - ψ)$ with $L_{jl}(x) = \sum_{n=1}^{20} b_{jl,n} \cos nx$, $b_{jl,n} = \mathsf{G}^{(n)}_{jl} / (4 n^2)$, and $C_{jl} = \sum_n n^2 \lvert b_{jl,n} \rvert$. On a periodic mesh of step $η$ in both angles, the minimum over all $(θ, ψ)$ is at least the minimum over the mesh less $\frac{1}{8} (C_{12} + C_{13} + 2 C_{23})\,η^2$. It is also at least $z$ plus the three separate minima of the $L_{jl}$.

*Proof.* The second derivative in $θ$ is at most $C_{12} + C_{23}$ and that in $ψ$ at most $C_{13} + C_{23}$; the chord inequality above in $θ$ and then in $ψ$, on every cell of the torus, gives the first claim, the difference of two mesh values being a mesh value. The second is evident. $\blacksquare$

## 6. Four cone points in the band: the truncation

Let all four cone points lie in the closed band, with ordinates $t_j = \operatorname{artanh}(s ξ_j)$, $-1 ≤ ξ_1 ≤ ξ_2 ≤ ξ_3 ≤ ξ_4 ≤ 1$ after a relabelling, and longitudes $λ_1 = 0$ and $λ_2, λ_3, λ_4$ after a rotation. No cone point lies in a cap, so nothing is projected: with $f = \frac{1}{4} \sum_{j=1}^{4} \lvert T - t_j \rvert - \ln\cosh T$ and $\mathsf{B}_n = \sum_{j=1}^{4} r_j^n e^{\mathrm{i} n λ_j}$, the variance of `configuration-variations.md` §1 is $\operatorname{Var} f + \frac{1}{8} \sum_{n ≥ 1} \lVert \mathsf{B}_n \rVert^2 / n^2$, and for every $N ≥ 1$

$$\mathcal{V}_s ≥ \mathcal{V}^{(N)}_s := \operatorname{Var} f + \tfrac{1}{8} \sum_{n=1}^{N} \frac{\lVert \mathsf{B}_n \rVert^2}{n^2}.$$

The truncation uses all six longitude differences, through the three free longitudes. It is continuous in the ordinates up to $ξ_j = \pm 1$ and through equal ordinates, and it is defined for coincident band points as well.

## 7. The tail of the cap coefficient

*Lemma (the tail of the cap coefficient).* Let $0 < s < 1$, $β = \operatorname{artanh} s$, $\lvert t \rvert < β$, $n ≥ 1$, $ρ = e^{-(β - t)}$, $p$ the density of $T$ at $t$ and $F(t) = \mathbb{P}(T < t)$. With $A_n$ and $B_n$ the parts of $c_n(t) = \mathbb{E}[e^{-n \lvert T - t \rvert} e^{-n(β - T)}]$ over $T < t$ and over $T > t$:

1. $0 ≤ c_n ≤ ρ^n$;
2. $c_n' = n\,(B_n - A_n)$, so $\lvert c_n' \rvert ≤ n\,c_n ≤ n ρ^n$;
3. $c_n'' = n^2 c_n - 2 n ρ^n p$, so $\lvert c_n'' \rvert ≤ (n^2 + 2 n p)\,ρ^n$.

*Proof.* The exponent of the integrand is $-n(β - t)$ for $T ≥ t$ and $-n\,[(β - t) + 2(t - T)]$ for $T < t$, at most $-n(β - t)$ in both cases; this is 1. Hence

$$A_n = e^{-n(t + β)}\,\mathbb{E}[e^{2nT}; T < t], \qquad B_n = e^{n(t - β)}\,(1 - F(t)).$$

The density $p$ is continuous on $\lvert t \rvert < β$, so $\frac{d}{dt} \mathbb{E}[e^{2nT}; T < t] = e^{2nt} p$ and $F' = p$, and

$$A_n' = -n A_n + ρ^n p, \qquad B_n' = n B_n - ρ^n p.$$

The terms with the density cancel in the sum: $c_n' = n\,(B_n - A_n)$, and $\lvert B_n - A_n \rvert ≤ \max(A_n, B_n) ≤ c_n$; this is 2. Then $c_n'' = n\,(B_n' - A_n') = n^2 c_n - 2 n ρ^n p$, a difference of two nonnegative terms, at most $n^2 ρ^n$ and $2 n p\,ρ^n$; this is 3. $\blacksquare$

## 8. The polar orbit

For the polar orbit, $s = 1$, all four cone points are in the band, the variance is that of §6, and $T$ has the density $\frac{1}{π} \operatorname{sech} T$ on the whole line.

*Lemma (modes of the polar orbit).* For $s = 1$, $n ≥ 1$, $a ≤ b$, $r_a = e^{-\lvert T - a \rvert}$ and the Gudermannian $\operatorname{gd} t = 2 \arctan\tanh\frac{t}{2}$,

$$\mathbb{E}[r_a^n r_b^n] = \tfrac{1}{π} \big[e^{-n(a+b)} J_{2n}(e^a) + e^{-n(b-a)} (\operatorname{gd} b - \operatorname{gd} a) + e^{n(a+b)} J_{2n}(e^{-b})\big], \qquad J_m(X) = \int_0^X \frac{2 x^m}{1 + x^2}\,dx,$$

with $J_0 = 2 \arctan X$ and $J_m + J_{m+2} = \frac{2 X^{m+1}}{m+1}$; and

$$\partial_{t_j} \partial_{t_l} \operatorname{Var} f = \tfrac{1}{8} \operatorname{Cov}(ε_j, ε_l) + δ_{jl}\,\tfrac{1}{π} \operatorname{sech} t_j\,\big(f(t_j) - \mathbb{E} f\big), \qquad \operatorname{Cov}(ε_j, ε_l) = 4 F(t_j ∧ t_l)\big(1 - F(t_j ∨ t_l)\big),$$

with $ε_j = \operatorname{sgn}(t_j - T)$ and $F(t) = \frac{1}{2} + \frac{1}{π} \operatorname{gd} t$. So every $\lVert \mathsf{B}_n \rVert^2$ and the second derivatives of the zonal part are elementary for the polar orbit.

*Proof.* On $T < a$ the product is $e^{n(2T - a - b)}$, on $a < T < b$ it is $e^{-n(b - a)}$, and on $T > b$ it is $e^{n(a + b - 2T)}$. With $x = e^{T}$ on the first piece and $x = e^{-T}$ on the third, $\operatorname{sech} T\,dT = \frac{2\,dx}{1 + x^2}$ up to the sign of $dx$, and $\int_a^b \operatorname{sech} = \operatorname{gd} b - \operatorname{gd} a$. The recurrence is $\int_0^X 2 x^m\,dx$. For the zonal part, $\partial_{t_j} f = \frac{1}{4} ε_j$ and $\partial_{t_j}^2 f = \frac{1}{2} δ(T - t_j)$, so $\partial_{t_j} \partial_{t_l} \operatorname{Var} f = 2 \operatorname{Cov}(\partial_{t_j} f, \partial_{t_l} f) + 2 \operatorname{Cov}(f, \partial_{t_j} \partial_{t_l} f)$ gives the two terms; and $ε_j = 2 \cdot \mathbf{1}_{T < t_j} - 1$, $\operatorname{Cov}(\mathbf{1}_{T < t_j}, \mathbf{1}_{T < t_l}) = F(t_j ∧ t_l) - F(t_j) F(t_l)$. ∎

## 9. The second derivative of the ordinate

Write $T(s, U) = \operatorname{artanh}(s \sin U)$ and $x = s \sin U$. Then $\partial_U T = \frac{s \cos U}{1 - s^2 \sin^2 U}$ and $\partial_U^2 T = \frac{s \sin U\,(2 s^2 - 1 - x^2)}{(1 - x^2)^2}$.

*Claim (the second derivative of the ordinate).* For $0 < s < 1$ and every phase $U$, $\lvert \partial_U^2 T \rvert ≤ \frac{s}{1 - s^2}$, with equality exactly at $U = \pm\frac{π}{2}$. The bound is below 5.99 at $s = \frac{23}{25}$ and below 1.99 at $\frac{779}{1000}$.

*Proof.* Let $c = 2 s^2 - 1$ and $x = s \lvert \sin U \rvert \in [0, s]$, so that $\lvert \partial_U^2 T \rvert = \frac{x\,\lvert c - x^2 \rvert}{(1 - x^2)^2}$ by the formula above. Where $x^2 ≥ c$ this is $\frac{x^3 - c x}{(1 - x^2)^2}$: the numerator is nonnegative with the derivative $3 x^2 - c ≥ 0$, and the denominator is positive and decreases, so the quotient increases in $x$; at $x = s$, which belongs to this case since $s^2 > c$, it is $\frac{s (1 - s^2)}{(1 - s^2)^2}$. Where $x^2 < c$, put $u = 1 - x^2$ and $δ = 1 - c = 2 (1 - s^2)$, so that $c - x^2 = u - δ > 0$; from $(u - 2δ)^2 ≥ 0$, $\frac{u - δ}{u^2} ≤ \frac{1}{4δ}$, and with $x ≤ s$ the modulus is at most $\frac{s}{4δ} = \frac{s}{8 (1 - s^2)} < \frac{s}{1 - s^2}$. ∎

## 10. Evaluation

`numerics/conformal/checks/occupancy_multi_point_check.py` evaluates the lemma on two cone points, $B_{\mathrm{pair}}$ and the bounds of §2 in floating point. The programs that code the bounds of §4 to §9 are named with their checks in §11.

## 11. Validation

Each paragraph gives the checks of one section. None of the floating-point checks computes an enclosure.

**§2.** In `numerics/conformal/checks/occupancy_multi_point_check.py`, which writes `occupancy_multi_point_check.log` and runs in about 1 min: on 20000 random choices of the four $u_j$ and all six pairs, the left side of the lemma on two cone points, truncated at $n = 300$, is at least 1.53 times $\mathcal{T}_{32}$ and $\mathcal{T}_{40}$ wherever these are positive; on 4001 values of $θ$, $B_{\mathrm{pair}}$ is 0, 0.000346, 0.005652, 0.051571, 0.210039, 0.654993 at $r$ = 0.6, 0.65, 0.7, 0.8, 0.9, 1, against 0.005253, 0.009132, 0.014990, 0.034868, 0.101813, 0.327496 for $B$, it is positive from $r = 0.6315$ and above $B$ from $r = 0.7605$, and the minimum over $θ$ is at $θ = π$ except near $r = 1$; the table of the checker gives 0.005579, 0.051145, 0.208526, 0.650960 at $r$ = 0.7, 0.8, 0.9, 1. On 300 random generalized configurations for each $κ$ = 2, 3, 4 at $s$ = 0.59, 0.61, 0.7, with at most one cone point in each cap, the zonal part equals $\operatorname{Var} f_κ$ within 4.4e-15 and the variance exceeds $\mathcal{L}_{s,κ}$ by at least 0.019. With 361 values of $λ_{bc}$, on 200 random pairs of band points at $s$ = 0.61 and 0.62 the azimuthal term of $\mathcal{L}^{\ast}_s$ is at least that of $\mathcal{L}_{s,2}$ to rounding, and the variance of the configuration with the two poles added and random longitudes exceeds $\mathcal{L}^{\ast}_s$ by at least 0.030.

**§4.** By hand: the cancellation of the two cap points in the zonal function; the first bound as a consequence of $\mathcal{L}_{s,2}$; the powers $\mathsf{Z}_σ^n$ for the two caps and the bound $\mathsf{R}$; the orthogonal splitting and the bound by the smallest eigenvalue; the inequality of the lemma on two modes; the lemma on three modes; the identity for the Gram matrix and the lemma with $μ_n$ and $ϱ_n$. By solver, `formalization/smt/attainment_*.smt2`, run by `formalization/run.py` with Z3 5.4.2 on 2026-12-19: for the lemma on two modes the factorization, the Cauchy–Schwarz step and the resulting bound, each unsatisfiable when negated. `numerics/conformal/checks/occupancy_gap_mode_consistency_check.py` codes the lemma on two modes with $h = \operatorname{artanh} s$ and $\mathsf{R} = 1$, by a complex least-squares fit on the nodes of a Gauss–Legendre rule, and computes no enclosure.

| quantity | `diagnostic_two_cap_consistency_072.log` | binary64, coded from the note |
|---|---|---|
| the variance less the bound of the lemma, 12 random configurations with a cone point in each cap, variance from the general evaluation | | positive, smallest 0.0420 |

`numerics/conformal/checks/occupancy_gap_two_cap_three_modes_check.py` codes the bound on three modes, with the minimum over the disk by a polar grid and a descent; it computes no enclosure.

| quantity | enclosure | binary64, coded from the note |
|---|---|---|
| the variance less the bound on three modes, 12 random configurations with a cone point in each cap, $0.70 ≤ s ≤ 0.78$ | | positive, smallest 0.0132 |

**§5.** By hand: the contribution of the cap point to the two parts of the variance; the identity for the projection; the lemma on the mesh of the two angles, with the factor 2 for the pair of the second and third point. `numerics/conformal/checks/occupancy_gap_three_band_check.py` codes the bound from the lemma, with a Gauss–Legendre rule on the pieces of the phase between the ordinates of the band points, and computes no enclosure.

| quantity | programs of the enclosure | binary64, coded from the note |
|---|---|---|
| the variance less $\mathcal{L}^{\mathrm{P}}_{s,3,20}$, 12 random configurations with the fourth point in the northern cap, variance from the general evaluation | | positive, smallest 0.0131 |

**§6.** By hand: the truncation. `numerics/conformal/checks/occupancy_gap_four_band_check.py` codes the truncation, with a Gauss–Legendre rule on the pieces of the phase, and computes no enclosure.

| quantity | programs of the enclosure | binary64, coded from the note |
|---|---|---|
| the variance less $\mathcal{V}^{(4)}_s$, 10 random configurations with four band points, variance from the general evaluation | 0.0031 to 0.0073 at the four configurations of `crosscheck_four_band_gap.log` | positive, 0.0040 to 0.0067 |

**§7.** The lemma was derived by hand. `numerics/conformal/checks/occupancy_cap_coefficient_tail_check.py`, in mpmath at 40 digits on 2026-12-11, takes $c_n$ from a quadrature of the integrand as written at six ordinates and $n$ = 1, 2, 3, 5, 10, 11, 12, 20: the formulas for $c_n'$ and $c_n''$ agree with central differences within $1.1 \times 10^{-14} ρ^n$; the three bounds hold, the largest ratios of the two sides being 0.912, 0.804 and 0.771. The program ends with `PASS` in 3 s.

**§8.** Runs of 2026-12-10 with Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, in `numerics/minimizer_identity/`: the closed form of the lemma agrees with quadrature to $5.6 \times 10^{-17}$ on 200 random $(n, a, b)$ with $n ≤ 8$ and $\lvert a \rvert, \lvert b \rvert ≤ 2.5$ (`polar/polar_mode_closed_form_check.py`).

**§9.** `formalization/attainment_inputs.py`, run on 2026-12-10, checks the closed forms of the derivatives of $T$ in the phase as identities in sympy. `numerics/conformal/checks/occupancy_minimizer_survey_check.py`: on 2000001 phases the largest $\lvert \partial_U^2 T \rvert$ is 1.891427, 1.981387 and 5.989583 at $s$ = 0.77, 0.779 and 0.92, at $U = \pm 90°$, equal to $\frac{s}{1 - s^2}$ to the digits given. `numerics/conformal/checks/second_derivative_bound_check.py`: for 125 values of $s$ from 0.01 to $1 - 10^{-7}$, on 400001 phases each, the largest $\lvert \partial_U^2 T \rvert \frac{1 - s^2}{s}$ is 1.000000000000, and where $x^2 < c$ the largest $\lvert \partial_U^2 T \rvert \frac{8 (1 - s^2)}{s}$ is 0.999997, so the estimate of the second case of the proof is nearly attained near the polar orbit.

## 12. Scope

The statements of §2 to §7 and of §9 concern a non-equatorial orbit with $0 < s < 1$, and those of §2 to §7 four cone points of weight $\frac{1}{2}$ under $μ_i$; §8 concerns the polar orbit. All are proved by hand. Numerical: the values quoted for $B_{\mathrm{pair}}$ in §2 and the floating-point checks of §11. The note bounds the variance from below and decides no range of inclinations; the enclosures that turn the bounds into statements on minimizers are in `mercator-limit.md`, `identification.md` and `minimizers-at-23-25.md`.
