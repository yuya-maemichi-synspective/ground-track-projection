# The minimizers of the variance: Mercator or a p2 configuration

Companion note to `report.md`. It builds on `closure.md`, which extends the variance to configurations with coincident cone points. This note shows that Mercator is the only minimizer at low inclinations, that an optimal p2 configuration exists at high inclinations, and that at every inclination a minimizer is Mercator or a p2 configuration. It does not identify the optimal configuration where one exists.

## Result

Let $μ_i$ be the occupancy measure of a non-equatorial orbit of effective inclination $ι$, $s = \sin ι$, and let $\mathcal{V}_s(A)$ be the variance of $\ln k$ for four cone points $A = (A_1, \dots, A_4)$ of weight $\frac{1}{2}$, not necessarily distinct. Mercator is the configuration $A_{\mathrm{M}}$ with two cone points at each pole, and its variance is $\mathcal{V}_s(A_{\mathrm{M}}) = \frac{1}{2} \mathrm{Li_2}(\tan^4\frac{ι}{2})$.

- For $ι ≤ 34.40°$ ($s ≤ \frac{113}{200}$) Mercator is the only minimizer: the infimum of the variance over p2 configurations is $\mathcal{V}_s(A_{\mathrm{M}})$ and no p2 configuration attains it (§2).
- For $ι ≥ 64.16°$ ($s ≥ \frac{9}{10}$) every minimizer has four distinct points, and the infimum over p2 configurations is attained. For the polar orbit no cone point of a local minimum lies at a pole (§3).
- For every inclination a minimizer is either Mercator or a p2 configuration: no minimizer is a fourfold point, a triple point with a single one, or a double point with two single ones, and two double points occur only as Mercator (§4, with `closure.md` §6).
- Consequently the infimum over p2 configurations is attained exactly when some p2 configuration has variance at most $\mathcal{V}_s(A_{\mathrm{M}})$. It is attained from the transition of the two-ring family on, hence for every $ι ≥ 56.10°$ (§4).

Both ranges are widened to their final form in `identification.md`: Mercator is the only minimizer below 51.15°, and the infimum over p2 configurations is attained from 51.15° on.

The range up to 17.45° ($s ≤ \frac{3}{10}$) is proved by hand. Its extension to 34.40° ($s ≤ \frac{113}{200}$) uses one interval computation through a single cone point of the band. The existence of an optimal p2 configuration from $\frac{9}{10}$ on uses one evaluation in interval arithmetic. The classification and the attainment rest on interval arithmetic: the enclosure of §4 and, through $s_{\mathrm{a}} < \frac{83}{100}$, the certificates of `two-ring-family.md` §6 and §7.

## 1. Prerequisites

The note uses the following, by section of the note cited.

- `closure.md` §2 to §6: the variance $\mathcal{V}_s$ on the generalized configurations and its continuity; the absence of repeated points in the closed band at a local minimum; Mercator as the only minimizer among the configurations outside the band; the coordinate $w$ and the variations of a repeated point outside the band; the types of collision.
- `occupancy-covariance-kernel.md` §3, §4: for a cone point $a$ with $y_a = a \cdot z$ and a point of the track with $X = s \sin U$, $C_a = 1 - X y_a + \lvert X - y_a \rvert$ and $r_a = \sqrt{(1 - X^2)(1 - y_a^2)}\,/\,C_a$, with $r_a = 0$ for a cone point at a pole; the kernel $K(a, b) = \operatorname{Cov}[\ln C_a, \ln C_b] + 2\,\mathbb{E} \operatorname{Re} \mathrm{Li_2}(r_a r_b e^{\mathrm{i}(λ_a - λ_b)})$.
- `occupancy-covariance-kernel.md` §5, §8: the Mercator ordinates $T = \operatorname{artanh} X$ of the track and $t_a = \operatorname{artanh} y_a$ of a cone point, with $r_a = e^{-\lvert T - t_a \rvert}$ and $\ln C_a = \lvert T - t_a \rvert - \ln\cosh T - \ln\cosh t_a$; the density $h_i$ of $T$ on $\lvert T \rvert < β = \operatorname{artanh} s$; the variance $\mathcal{V}_s(A_{\mathrm{M}})$ of Mercator.
- `two-ring-family.md` §7: the variance $\hat{F}(s, ω)$ of the member of phase $ω$ of the two-ring family, and the bound $\partial_s \hat{F}(s, ω) ≤ \frac{\ln 2}{4} + \frac{1}{10 s}$ for $s ≥ \frac{163}{200}$ and $\sin ω < \frac{7}{10}$; the derivative $\frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}}) = -2 \ln(1 - q^4)\,/\,(s \sqrt{1 - s^2})$, $q = \tan\frac{ι}{2}$, increasing for $s^2 ≥ \frac{1}{2}$.

For the polar orbit, $s = 1$, the density of $T$ is $\frac{1}{π} \operatorname{sech} T$ on the whole line and the band is the sphere without its poles. The equatorial orbit is excluded.

## 2. Low inclinations: the optimum is the Mercator limit

*Lemma (power sums).* Let $u_1, \dots, u_4$ be complex numbers with $\max_j \lvert u_j \rvert ≥ ρ > 0$, and $\mathcal{A}_n = \sum_j u_j^n$. Then

$$\sum_{n ≥ 1} \frac{\lvert \mathcal{A}_n \rvert^2}{n^2} ≥ \frac{(\ln 2)^2}{ρ^{-2} + ρ^{-4} + ρ^{-6} + ρ^{-8}}.$$

*Proof.* $P(z) = \prod_j (1 - u_j z) = \exp\big(-\sum_{n ≥ 1} \mathcal{A}_n z^n / n\big)$ as formal power series. The coefficients of $P$ up to degree 4 are those of $\exp\big(-\sum_{n ≤ 4} \mathcal{A}_n z^n / n\big)$, and are bounded in modulus by the coefficients $c_k ≥ 0$ of $\exp\big(\sum_{n ≤ 4} \lvert \mathcal{A}_n \rvert z^n / n\big)$. Let $z_0 = 1/u_j$ for a $u_j$ of largest modulus, so $x = \lvert z_0 \rvert ≤ ρ^{-1}$. From $P(z_0) = 0$, $1 ≤ \sum_{k=1}^4 c_k x^k ≤ \exp\big(\sum_{n ≤ 4} \lvert \mathcal{A}_n \rvert x^n / n\big) - 1$, hence $\sum_{n ≤ 4} \lvert \mathcal{A}_n \rvert ρ^{-n} / n ≥ \ln 2$, and the Cauchy–Schwarz inequality gives the claim. ∎

With $\frac{69}{100}$ in the place of $\ln 2$ and the sum restricted to $n ≤ 4$, the lemma is proved in Lean for any absolute value with $\lvert 2 \rvert = 2$, $\lvert 3 \rvert = 3$ (`formalization/lean/PowerSums.lean`); there the truncated exponential series $y + \frac{y^2}{2} + \frac{y^3}{6} + \frac{y^4}{24}$ takes the place of the logarithm.

*Lemma (a nonnegative test function).* For an integer $m ≥ 1$ let $c_{m,n} = \binom{2m}{m+n} / \binom{2m}{m}$. If one of the four numbers has modulus $r$, then

$$\sum_{n ≥ 1} \frac{\lvert \mathcal{A}_n \rvert^2}{n^2} ≥ B_m(r) := \frac{\big[\big(\sum_{n=1}^m c_{m,n} r^n - \frac{3}{2}\big)^{+}\big]^2}{\sum_{n=1}^m n^2 c_{m,n}^2}.$$

*Proof.* $\lvert 1 + e^{\mathrm{i}θ} \rvert^{2m} / \binom{2m}{m} = 1 + 2 \sum_{n=1}^m c_{m,n} \cos nθ$ is nonnegative, so its harmonic extension $Ψ_m(z) = 1 + 2 \operatorname{Re} \sum_{n=1}^m c_{m,n} z^n$ is nonnegative on the closed unit disk. Rotating the four numbers together changes no $\lvert \mathcal{A}_n \rvert$; rotate so that the selected one is $r ≥ 0$. Then $\sum_j Ψ_m(u_j) ≥ Ψ_m(r)$, that is, $\operatorname{Re} \sum_n c_{m,n} \mathcal{A}_n ≥ \sum_n c_{m,n} r^n - \frac{3}{2}$, and $\operatorname{Re} \sum_n c_{m,n} \mathcal{A}_n ≤ \sum_n (n c_{m,n}) \frac{\lvert \mathcal{A}_n \rvert}{n}$ with the Cauchy–Schwarz inequality gives the claim. ∎

Let $B_0(r) = (\ln 2)^2 / (r^{-2} + r^{-4} + r^{-6} + r^{-8})$, the bound of the first lemma, and $B = \max(B_0, B_{32}, B_{40})$. Each is nondecreasing in $r$ on $[0, 1]$. The first lemma is the stronger for small $r$ and the second near $r = 1$; the degrees 32 and 40 are those used below, with no claim that they are the best.

For a cone point in the closed band, $\tanh t = s\,ξ$ with $\lvert ξ \rvert ≤ 1$, the two lemmas applied at every ordinate $T$ of the track give, for every generalized configuration $A$ containing it,

$$\mathcal{V}_s(A) ≥ \mathcal{L}_s(ξ) := \tfrac{1}{8}\,\mathbb{E}\,B\big(e^{-\lvert T - t \rvert}\big).$$

*Claim.* For fixed $ξ$, $\mathcal{L}_s(ξ)$ is nonincreasing in $s$.

*Proof.* With $T = \operatorname{artanh}(s z)$, $z = \sin U$, and $t = \operatorname{artanh}(s ξ)$: $\frac{d}{ds} \operatorname{artanh}(s v) = \frac{v}{1 - s^2 v^2}$ increases in $v$, so $\lvert T - t \rvert$ is nondecreasing in $s$ for every $z$, and $B$ is nondecreasing. ∎

*Theorem (Mercator up to $\frac{113}{200}$).* For $0 < s ≤ \frac{113}{200}$, that is $ι ≤ 34.40°$, Mercator is the only minimizer, up to the order of the points. The infimum of the variance over p2 configurations is $\mathcal{V}_s(A_{\mathrm{M}})$, and it is not attained.

*Proof.* At $s_0 = \frac{113}{200}$, $\mathcal{L}_{s_0}(ξ) > \mathcal{V}_{s_0}(A_{\mathrm{M}})$ for $0 ≤ ξ ≤ 1$, by interval enclosure on 1024 cells of $ξ$ (§6); negative $ξ$ follow by reflection. For $s ≤ s_0$, $\mathcal{L}_s(ξ) ≥ \mathcal{L}_{s_0}(ξ) > \mathcal{V}_{s_0}(A_{\mathrm{M}}) ≥ \mathcal{V}_s(A_{\mathrm{M}})$. So a generalized configuration with a point in the closed band has a larger variance than Mercator, and among the others Mercator is the only minimizer (`closure.md` §4). ∎

For $s ≤ \frac{3}{10}$ no computation is needed: there $r_j ≥ e^{-2β} = \frac{1 - s}{1 + s} ≥ \frac{7}{13}$ for every $T$, and $B_0(\frac{7}{13})$ with $\ln 2 > \frac{69}{100}$ gives an azimuthal part above $\frac{1}{8} \big(\frac{6}{125}\big)^2 = \frac{9}{31250}$, while $\sqrt{1 - s^2} > \frac{19}{20}$ gives $q = \tan\frac{ι}{2} < \frac{2}{13}$ and $\mathcal{V}_s(A_{\mathrm{M}}) ≤ \frac{q^4}{2 (1 - q^4)} < \frac{8}{28545} < \frac{9}{31250}$.

The bound $\frac{113}{200}$ is close to where this estimate stops, numerically $s = 0.567$ (§6); it is not a threshold of the problem. The estimate uses one cone point of the band and ignores the other three and the zonal part; `mercator-limit.md` uses more of the configuration and reaches $\frac{13}{20}$. On random samples the variance of a configuration with a point in the band at $s = 0.565$ is about eight times that of Mercator.

## 3. High inclinations: an optimal p2 configuration exists

*Lemma (two points in one cap).* Let $0 < s < 1$ and let at least two of the four cone points lie in the spherical cap north of the band, the pole included; or let $s = 1$ and at least two lie at the north pole. Then $\mathcal{V}_s(A) ≥ \frac{1}{2}\,\mathcal{V}_s(A_{\mathrm{M}})$. The same holds for the south.

*Proof.* Up to a constant the zonal field is $f(T) = \frac{1}{4} \sum_j \lvert T - t_j \rvert - \ln\cosh T$, with $\mp T$ in place of $\lvert T - t_j \rvert$ for a point at a pole. For $T ≥ 0$ in the band, the points of the northern cap contribute $-b_N ≤ -\frac{1}{2}$ to $f'$ and the others at most $1 - b_N$, so $f'(T) ≤ -\tanh T$: $-f = \ln\cosh T + g$ with $g$ nondecreasing on $T ≥ 0$. Two nondecreasing functions have a nonnegative covariance, so the variance of $f$ conditional on $T ≥ 0$ is at least that of $\ln\cosh T$, which is $\mathcal{V}_s(A_{\mathrm{M}})$ by symmetry. The variance of $f$ is at least half of its conditional variance on $T ≥ 0$, and the azimuthal part is nonnegative. ∎

*Lemma (a competitor).* A competitor is a p2 configuration whose variance is compared with the bound of the first lemma. For $\frac{9}{10} ≤ s ≤ 1$ the member of phase $ω = \frac{3}{5}$ of the two-ring family has $\hat{F}(s, \frac{3}{5}) < \frac{1}{2}\,\mathcal{V}_s(A_{\mathrm{M}})$.

*Proof.* At $s = \frac{9}{10}$, $\hat{F} - \frac{1}{2} \mathcal{V}_s(A_{\mathrm{M}}) < -0.0018$ by interval enclosure (§6). For $\frac{9}{10} ≤ s < 1$, $\partial_s \hat{F} ≤ \frac{\ln 2}{4} + \frac{1}{10 s} < 0.2862$, as $\sin\frac{3}{5} < \frac{7}{10}$, while $\frac{1}{2} \frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}})$ increases and exceeds 0.4147 at $\frac{9}{10}$, by $\sqrt{1 - s^2} < \frac{11}{25}$ and $-\ln(1 - x) ≥ x + \frac{1}{2} x^2$. The difference decreases, at a rate above $\frac{1}{10}$. Both sides are continuous at $s = 1$. ∎

*Theorem (four distinct points from $\frac{9}{10}$).* For $\frac{9}{10} ≤ s ≤ 1$, that is $ι ≥ 64.16°$, every minimizer has four distinct points. The infimum of the variance over p2 configurations is attained.

*Proof.* The minimum of $\mathcal{V}_s$ is below $\frac{1}{2} \mathcal{V}_s(A_{\mathrm{M}})$ by the second lemma. A repeated point of a minimizer is outside the closed band for $s < 1$, or at a pole for $s = 1$ (`closure.md` §3); then two cone points lie in one cap, or at one pole, and the first lemma gives $\mathcal{V}_s ≥ \frac{1}{2} \mathcal{V}_s(A_{\mathrm{M}})$. ∎

The theorem does not use the count of stationary points of the two-ring family; §4 extends the attainment down to $s_{\mathrm{a}}$ with it. Neither says which configuration is optimal: the minimum of the family is a local minimum among all p2 configurations (`two-ring-family.md` §8), and whether it is the global one is open.

*Claim (polar orbit).* For $s = 1$ no local minimum of $\mathcal{V}_1$ has a cone point at a pole.

*Proof.* Let a cone point sit at the north pole, the total normalized weight there being $b_N ≥ \frac{1}{4}$, and move it to the ordinate $t$, large. Its term $\frac{1}{4} (-T)$ of the zonal field becomes $\frac{1}{4} \lvert T - t \rvert$ up to a constant, a change $δf = \frac{1}{2} (T - t)^{+}$. For large $T$ the zonal field is $-2 b_N T + O(1)$ and the density is $\frac{2}{π} e^{-T} (1 + O(e^{-2T}))$, so $2 \operatorname{Cov}[f, δf] = -\frac{4 b_N}{π}\,t\,e^{-t} + O(e^{-t})$ and $\operatorname{Var}[δf] = O(e^{-t})$. The azimuthal terms of the moved point are $O(e^{-t})$: its own, by $\mathrm{Li_2}(x) ≤ \frac{π^2}{6} x$ and $\mathbb{E}\,e^{-2\lvert T - t \rvert} = O(e^{-t})$; those with a point at $t_j$, by $e^{-\lvert T - t \rvert - \lvert T - t_j \rvert} ≤ e^{-\lvert t - t_j \rvert}$; those with points at the poles vanish. So $δ\mathcal{V}_1 = -\frac{4 b_N}{π}\,t\,e^{-t} + O(e^{-t}) < 0$ for large $t$, which is a move by a small distance on the sphere. ∎

## 4. Two cone points in one cap, at every inclination

The first lemma of §3 bounds the variance of a generalized configuration with two cone points in one cap by $\frac{1}{2} \mathcal{V}_s(A_{\mathrm{M}})$, which decides the matter only for $s ≥ \frac{9}{10}$. This section gives a sharper bound when a third cone point lies in the closed band, and with it the classification of the minimizers for all inclinations.

Let $0 < s < 1$, let $a_1$, $a_2$ be two cone points in the cap north of the band, coincident or not, the pole included, and let $b$, $c$ be the other two. For a cone point $j$ and $n ≥ 1$ let

$$g_{j,n}(T) = e^{-nT} r_j^n = \begin{cases} e^{-n t_j}, & T ≤ t_j, \\ e^{n t_j - 2nT}, & T > t_j, \end{cases}$$

with $g_{j,n} = 0$ for a pole; $\langle φ, ψ \rangle_n = \mathbb{E}[e^{2nT} φ ψ]$; $\tilde{g} = g - \langle g, 1 \rangle_n / \langle 1, 1 \rangle_n$; and

$$D_n = \langle \tilde{g}_{b,n}, \tilde{g}_{c,n} \rangle_n, \qquad L_n = \lVert \tilde{g}_{b,n} - \tilde{g}_{c,n} \rVert_n^2.$$

*Lemma (projection bound).* $D_n ≥ 0$, and

$$\mathcal{V}_s(A) ≥ \mathcal{B} := \operatorname{Var}[f] + \tfrac{1}{8} \big[L_1 + \tfrac{1}{4} L_2 + \min(D_1, D_2)\big], \qquad f(T) = -\ln\cosh T + \tfrac{1}{2} \big[(t_b - T)^{+} + (t_c - T)^{+}\big].$$

$\mathcal{B}$ depends on $s$ and on the latitudes of $b$ and $c$ only.

*Proof.* Zonal part. On the band $\lvert T - t_a \rvert = t_a - T$ for the two points of the cap and $\lvert T - t \rvert = T - t + 2 (t - T)^{+}$ for $b$ and $c$; the terms linear in $T$ cancel in $\frac{1}{4} \sum_j \lvert T - t_j \rvert$, which leaves $f$ up to a constant. For $c$ north of the band $(t_c - T)^{+}$ is $-T$ up to a constant on the band, the same as for $t_c = β$; for $c$ south of the band it vanishes.

Azimuthal part. In the coordinate $w$ of `closure.md` §5, $u_a^n = e^{nT} w_a^n$ for the two points of the cap, so $\mathcal{A}_n = e^{nT} (w_1^n + w_2^n) + u_b^n + u_c^n$, and the first term lies in the complex line spanned by $e^{nT}$ in $L^2$ of the band. The norm of $\mathcal{A}_n$ is at least that of the component of $u_b^n + u_c^n$ orthogonal to this line. With $u_j^n = e^{\mathrm{i} n λ_j} e^{nT} g_{j,n}$ that component is $e^{nT} (e^{\mathrm{i} n λ_b} \tilde{g}_{b,n} + e^{\mathrm{i} n λ_c} \tilde{g}_{c,n})$, of squared norm $L_n + 2 D_n (1 + \cos nδ)$, $δ = λ_b - λ_c$. The functions $g_{j,n}$ are nonincreasing in $T$, so their covariance $D_n$ under the probability measure proportional to $e^{2nT}$ on the band is nonnegative. Keeping $n = 1, 2$ and writing $x = \cos δ$,

$$\sum_{n ≥ 1} \frac{\mathbb{E} \lvert \mathcal{A}_n \rvert^2}{n^2} ≥ L_1 + \tfrac{1}{4} L_2 + 2 D_1 (1 + x) + D_2\,x^2 ≥ L_1 + \tfrac{1}{4} L_2 + \min(D_1, D_2),$$

since $2 (1 + x) + x^2 = (1 + x)^2 + 1 ≥ 1$. ∎

The bound uses neither stationarity nor the positions of $a_1$, $a_2$ in the cap, nor the longitudes.

*The domain.* Let $b$ lie in the closed band, $\tanh t_b = s\,ξ_b$ with $\lvert ξ_b \rvert ≤ 1$. For $c$ there are two cases: $c$ in the closed band, $\tanh t_c = s\,ξ_c$ with $\lvert ξ_c \rvert ≤ 1$, where $ξ_c = 1$ also represents every $c$ north of the band, since then $\tilde{g}_{c,n} = 0$ and the zonal term is that of $t_c = β$; and $c$ south of the band, $e^{t_c} = η\,e^{-β}$ with $0 ≤ η ≤ 1$, the pole being $η = 0$, where $g_{c,n} = η^n e^{-nβ} e^{-2nT}$ and the zonal term vanishes. With $H = e^{2T} = \frac{1 + X}{1 - X}$ and $v_j = e^{-t_j}$, $g_{j,1} = \min(v_j, \frac{1}{v_j H})$ and $g_{j,n} = g_{j,1}^n$. On $\frac{1}{4} ≤ s ≤ \frac{29}{32}$ all these quantities are bounded and continuous, and each case is a compact box in three variables.

*An upper bound of the minimum.* For the minimum over the generalized configurations $\overline{\mathcal{C}}_4$ of `closure.md` §2, $\min_{\overline{\mathcal{C}}_4} \mathcal{V}_s ≤ \mathcal{U}(s) = \min\{\mathcal{V}_s(A_{\mathrm{M}}), \hat{F}(s, \frac{267}{500})\}$. On an interval $[s_-, s_+]$ of $s$, $\mathcal{V}_s(A_{\mathrm{M}}) ≤ \mathcal{V}_{s_+}(A_{\mathrm{M}})$; and for an anchor $a ≤ s_-$ with $a ≥ \frac{53}{64}$, $\hat{F}(s, \frac{267}{500}) ≤ e_a + \frac{3}{10} (s_+ - a)$, where $e_a$ is an upper bound of $\hat{F}(a, \frac{267}{500})$ and $\partial_s \hat{F} ≤ \frac{\ln 2}{4} + \frac{1}{10 s} < \frac{3}{10}$ for $s ≥ \frac{53}{64}$ (`two-ring-family.md` §7). The anchors are $\frac{53}{64}, \frac{27}{32}, \frac{55}{64}, \frac{7}{8}, \frac{57}{64}$ with $e_a$ = 0.0411, 0.0406, 0.0401, 0.0396, 0.0391.

*Theorem (two points in one cap).* Let $0 < s < 1$. A minimizer with at least two cone points in one cap outside the band, the pole included, is Mercator.

*Proof.* By reflection the cap is the northern one. Three ranges of $s$ cover $(0, 1)$.

- $0 < s ≤ \frac{3}{10}$: Mercator is the only minimizer (§2).
- $\frac{1}{4} ≤ s ≤ \frac{29}{32}$: if a cone point lies in the closed band, $\mathcal{V}_s ≥ \mathcal{B} > \mathcal{U}(s) ≥ \min_{\overline{\mathcal{C}}_4} \mathcal{V}_s$, by interval enclosure of $\mathcal{B} - \mathcal{U}$ on 11401 boxes covering both cases of the domain (§6); otherwise all four points are outside the band and `closure.md` §4 applies.
- $\frac{9}{10} ≤ s < 1$: $\mathcal{V}_s ≥ \frac{1}{2} \mathcal{V}_s(A_{\mathrm{M}}) > \min_{\overline{\mathcal{C}}_4} \mathcal{V}_s$ (§3). ∎

*Theorem (classification).* For $0 < s ≤ 1$ every minimizer of $\mathcal{V}_s$ is Mercator or a p2 configuration. No minimizer is of type 4, 3+1 or 2+1+1, and the only one of type 2+2 is Mercator.

*Proof.* For $s < 1$ a repeated point of a minimizer lies outside the closed band (`closure.md` §3), so two cone points lie in one cap, and the minimizer is Mercator. For $s = 1$ every minimizer has four distinct points (§3). ∎

*Theorem (attainment).* For $0 < s ≤ 1$ the infimum of the variance over p2 configurations is attained if and only if some p2 configuration has variance at most $\mathcal{V}_s(A_{\mathrm{M}})$; otherwise Mercator is the only minimizer and the infimum is $\mathcal{V}_s(A_{\mathrm{M}})$. In particular it is attained for $s_{\mathrm{a}} ≤ s ≤ 1$, with $s_{\mathrm{a}}$ the transition of the two-ring family (`two-ring-family.md` §7), hence for every $ι ≥ 56.10°$; and for $s > s_{\mathrm{a}}$ every minimizer has four distinct points.

*Proof.* If a p2 configuration has variance below $\mathcal{V}_s(A_{\mathrm{M}})$, Mercator is not a minimizer and every minimizer is a p2 configuration. If some p2 configuration has variance $\mathcal{V}_s(A_{\mathrm{M}})$ and none has less, it is a minimizer beside Mercator. If every p2 configuration has a larger variance than Mercator, no p2 configuration is a minimizer. For $s > s_{\mathrm{a}}$ the minimum of the two-ring family is below $\mathcal{V}_s(A_{\mathrm{M}})$, and at $s_{\mathrm{a}}$ it equals it. ∎

The classification concerns minimizers of $\mathcal{V}_s$. It says nothing about local minima with coincident cone points, for which `closure.md` §3 and §5 give necessary conditions, nor about the smallest variance within one type of collision. The inclination $ι_{\mathrm{a}}$ is the transition of the two-ring family; below it the attainment depends on p2 configurations outside that family, and `first-attainment.md` gives one from 51.27° on. Whether the set of inclinations with attainment is an interval is not known.

## 5. Evaluation

The variance is evaluated as in `closure.md` §7. `formalization/crossing/check_collision.py` holds the rational arithmetic of §2 and §3 and the interval enclosure of the competitor, using the functions of `formalization/crossing/check_transition.py`; `formalization/crossing/collision_bounds_check.py` is a second program for the same three statements. For the theorem of §2, `formalization/crossing/mercator_bound_check.py` encloses $\mathcal{L}_s(ξ)$ at $s = \frac{113}{200}$ in binary64 interval arithmetic with outward steps, on the functions of the two programs it imports, and `formalization/crossing/check_mercator_range.py` does the same separately on mpmath interval arithmetic. Both use 1024 cells of $ξ$, 2048 panels of the phase, and a table of lower bounds of $B$ at the multiples of $\frac{1}{8192}$, into which a lower bound of $r$ on each product cell is rounded down. For §4, `formalization/crossing/mixed-projection-certificate.json` records four binary trees of boxes in $(s, ξ_b, ξ_c)$ and $(s, ξ_b, η)$, with the number of panels for each leaf; `mixed_projection_certificate.py` generates and replays them in binary64 interval arithmetic with outward steps, on the functions of `transverse_certificate.py`; and `check_projection.py`, written separately on mpmath interval arithmetic, traverses the trees, checks that the leaves tile each root box, and re-encloses $\mathcal{B} - \mathcal{U}$ on every leaf.

## 6. Validation

Runs of 2026-12-05. `formalization/crossing/result_collision.txt` is the output of `check_collision.py`.

| statement | `check_collision.py` | `collision_bounds_check.py` |
|---|---|---|
| $s ≤ \frac{3}{10}$: azimuthal part $> \frac{9}{31250} > \frac{8}{28545} ≥ \mathcal{V}_s(A_{\mathrm{M}})$ | exact rationals, with $\ln 2 > \frac{69}{100}$ by intervals | exact rationals |
| $\hat{F}(\frac{9}{10}, \frac{3}{5}) - \frac{1}{2} \mathcal{V}_{9/10}(A_{\mathrm{M}})$ | in [−0.002284, −0.001955], 2048 panels | below −0.001870, 1024 panels |
| $s ≥ \frac{9}{10}$: $\frac{1}{2} \frac{d}{ds} \mathcal{V}_s(A_{\mathrm{M}}) > 0.41472$, $\partial_s \hat{F} < 0.28612$ | exact rationals | exact rationals |
| $\sin 17.45° < \frac{3}{10}$, $\sin 64.16° > \frac{9}{10}$ | intervals | |

**The enclosure of §2.** Runs of 2026-12-05. `formalization/crossing/result_mercator_range.txt` is the output of `check_mercator_range.py`.

| | `mercator_bound_check.py`, binary64 intervals | `check_mercator_range.py`, mpmath intervals |
|---|---|---|
| upper bound of $\mathcal{V}_{113/200}(A_{\mathrm{M}})$ | 0.004602840516 | 0.004602840516 |
| smallest lower bound of $\mathcal{L}_s(ξ) - \mathcal{V}_s(A_{\mathrm{M}})$ over the 1024 cells | 5.2151e-5, on cell 3 | 6.2893e-5, on cell 3 |
| time | under 1 s | 39 s on two processes |

The first program bounds $r$ through $\min(H/J, J/H)$ with $H = e^{2T}$, $J = e^{2t}$ and replaces $\ln 2$ by $\frac{69}{100}$; the second bounds $\lvert T - t \rvert$ directly and encloses $\ln 2$, which accounts for its larger bound. In `numerics/conformal/checks/occupancy_collision_check.py`: on 20000 random choices of the four $u_j$ the left side of each lemma is at least $B_0$, $B_{32}$ and $B_{40}$ at each of the four moduli, and the two harmonic test functions are nonnegative at sampled points of the disk; at $s = \frac{113}{200}$ the floating $\mathcal{L}_s(ξ)$ on 41 values of $ξ$ is between 0.004702, at $ξ = 0$, and 0.006593, against $\mathcal{V}_s(A_{\mathrm{M}})$ = 0.004603; $\min_ξ \mathcal{L}_s = \mathcal{V}_s(A_{\mathrm{M}})$ at $s = 0.56702$, 34.54°; and the smallest variance found on 400 random configurations with a point in the band is 0.0381, 0.0437, 0.0489 at $s$ = 0.565, 0.7, 0.8, against $\mathcal{V}_s(A_{\mathrm{M}})$ = 0.0046, 0.0140, 0.0318.

**The certificate of §4.** Runs of 2026-12-05. `formalization/crossing/result_projection.txt` is the output of `check_projection.py`.

| case of $c$, range of $s$ | leaves | replay, binary64 intervals: smallest lower bound of $\mathcal{B} - \mathcal{U}$ | checker, mpmath intervals |
|---|---|---|---|
| band, $[\frac{1}{4}, \frac{53}{64}]$ | 976 | | 5.932957e-6 |
| band, $[\frac{53}{64}, \frac{29}{32}]$ | 1877 | | 4.217334e-8 |
| south, $[\frac{1}{4}, \frac{53}{64}]$ | 2448 | | 7.551712e-7 |
| south, $[\frac{53}{64}, \frac{29}{32}]$ | 6100 | | 1.146603e-7 |
| all | 11401 | 4.217333388761845e-8 | 4.217334e-8 |

The replay passes in 13 s and the checker, on two processes and without bisecting any leaf, in 156 s. On 24 leaves compared individually the two bounds differ by at most 2.1e-14. Both verify the five values $e_a$: the replay bounds $\hat{F}(a, \frac{267}{500})$ by 0.04109, 0.04058, 0.04007, 0.03956, 0.03904, and the checker, with 2048 panels, by 0.04098, 0.04047, 0.03996, 0.03945, 0.03894. The smallest bound occurs where the enclosures are widest; on samples the gap itself is far larger: in `numerics/conformal/checks/occupancy_collision_check.py`, on 400 random generalized configurations each at six values of $s$ from 0.25 to $\frac{29}{32}$, $\mathcal{V}_s - \mathcal{B}$ is at least 4.8e-3, $D_1$, $D_2$, $L_1$, $L_2$ are nonnegative to rounding, and $\mathcal{B} - \mathcal{U}$ is at least 6.0e-3; on an 81 × 81 grid of $(ξ_b, ξ_c)$ at $s$ = $\frac{53}{64}$, 0.85, 0.875, 0.9 the smallest $\mathcal{B} - \mathcal{U}$ is 8.5e-3. The replay relies on IEEE 754 binary64 with rounding to nearest, a correctly rounded square root and NumPy; the checker on the interval arithmetic of mpmath.

The floating value of the gap at $(\frac{9}{10}, \frac{3}{5})$ is −0.002123. The floating checks are those of `numerics/conformal/checks/occupancy_collision_check.py`, as in `closure.md` §8:

| check | result |
|---|---|
| §2: the lemma on 20000 random choices of the four $u_j$, with near-opposite pairs and near-squares | smallest left side over right side 2.24 |
| §2: azimuthal part with a point in the closed band, 300 generalized configurations each at $s$ = 0.1, 0.2, 0.3 | at least 0.059, 0.049, 0.039; bound 5.0e-3, 1.4e-3, 3.0e-4; $\mathcal{V}_s(A_{\mathrm{M}})$ 3.2e-6, 5.2e-5, 2.8e-4 |
| §3: zonal part over $\frac{1}{2} \mathcal{V}_s(A_{\mathrm{M}})$ with two points in the northern cap, 300 generalized configurations each at $s$ = 0.3, 0.6, 0.9, 1 | at least 1.48, 1.34, 1.30, 1.15 |
| §3: $\hat{F}(s, \frac{3}{5}) - \frac{1}{2} \mathcal{V}_s(A_{\mathrm{M}})$ at $s$ = 0.9, 0.92, 0.95, 0.98, 0.999, 1 | −0.0021, −0.0130, −0.0381, −0.0926, −0.2535, −0.3772 |
| §3: its derivative in $s$ at 0.9, 0.95, 0.99 | −0.47, −1.12, −6.02; bound −0.1 |
| §3, polar orbit: $δ\mathcal{V}_1$ over $-\frac{4 b_N}{π} t e^{-t}$ at $t$ = 3, 4, 6, 8, 10, for $b_N = \frac{1}{4}$ and $\frac{1}{2}$ | 0.73 to 0.91, and 1.12 to 1.04; the remainder times $e^{t}$ settles at +0.274 and −0.227 |

## 7. Scope

All statements concern four cone points of weight $\frac{1}{2}$ under $μ_i$ for a non-equatorial orbit. Proved: the two lower bounds of the azimuthal part through one cone point and the monotonicity of $\mathcal{L}_s$; the optimality of the Mercator limit, without attainment, for $s ≤ \frac{3}{10}$; the two lemmas of §3 apart from one number; the absence of cone points at the poles in local minima for the polar orbit; the projection bound of §4. Resting on interval arithmetic: the same optimality for $\frac{3}{10} < s ≤ \frac{113}{200}$, through an enclosure at one value of $s$ by two programs; the existence of an optimal p2 configuration for $s ≥ \frac{9}{10}$, through one evaluation; the theorem on two points in one cap for $\frac{3}{10} < s < \frac{9}{10}$, and with it the classification of the minimizers, through the enclosure on 11401 boxes; and the attainment from the transition of the two-ring family on, which uses in addition the certificates of `two-ring-family.md` §6 and §7 behind $s_{\mathrm{a}} < \frac{83}{100}$. Numerical: the tabulated checks of §6.

The note does not treat other signatures, the mean or maximum over a fleet, or the equatorial orbit. The assumptions of the occupancy measure are inherited: an ideal circular orbit, and no bound on the difference between a finite track and $μ_i$. The questions left open are in `open-questions.md`.
