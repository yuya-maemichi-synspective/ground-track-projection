# Symmetry breaking on the equatorial-pair family: the branches of stationary points born at its degeneracies

A companion note to `equatorial-pair-family.md`: the theorems stated in `frozen/equatorial-pair-family-9.md` and `frozen/equatorial-pair-family-10.md` are proved here. It holds the expansion of the variance to fourth order along the displacements that become null at the three degeneracies of the equatorial-pair family, the reduction that gives the branches of stationary points born there, the loss of the last reflection symmetry on the branches from the second degeneracy, and the programs and checks behind the enclosures.

The subject is the local structure of $\mathcal{V}_s$ at inclinations below 21.15°, where Mercator is the only minimizer (`mercator-limit.md` §2). No result of the other notes depends on this one, and the continuation of the branches is not pursued.

## Result

- At each of the three degeneracies $s_1 < s_2 < s_3$ of the equatorial-pair family the reflections of the family are broken: near the minimizer of the family there are, on one side of $s_j$, exactly two further branches of stationary points, mirror images of each other. They exist for $s > s_1$ with 3 negative eigenvalues, for $s > s_2$ with 2, and for $s < s_3$ with none; the two branches from $s_3$ are nondegenerate strict local minima with a variance below $\mathcal{E}_{\mathrm{e}}(s)$ by a term of order $(s_3 - s)^2$, and at $s_3$ itself the minimizer of the family is a degenerate strict local minimum. The expansion of the variance to fourth order along the two kinds of displacement that become null is given with its derivation (§2).
- Each of the two branches from $s_2$, which keeps one reflection symmetry, loses it at an inclination $s_\star$ between 0.12526040632158 and 0.12526040632162, that is 7.196°, at a point joined to the minimizer of the family at $s_2$ by a continuous curve of stationary points: its number of negative eigenvalues goes from 2 to 3 there, and two further branches of saddles without symmetry, with 2 negative eigenvalues each, are born towards higher inclinations (§3).

The expansion to fourth order, the reduction at the three degeneracies, the analytic continuation of the first variations, the reduction at $s_\star$ and the symmetries are proved. The signs of the fourth-order coefficients and of the slopes at the three degeneracies rest on one program each, in binary64 interval arithmetic; the enclosures of §3 rest on one program in ball arithmetic, and agree with an evaluation at 50 digits written separately (§6).

## 1. Prerequisites

- `equatorial-pair-family.md` §2 to §4, §7, §8: the family $A(ϱ, c)$ with $p = ϱ^2$, $η = c / ϱ$, the reflections $σ$, $τ$ and the convex extension $W_s$; the minimizer of the family and $\mathcal{E}_{\mathrm{e}}(s)$; the stationarity of the minimizer among all p2 configurations, the eight coordinates $(t, λ)$ with their unit vectors $e_1, \dots, e_8$, the four blocks of the Hessian and the quantities $N_\pm$, $S_\pm$, $\mathsf{e}_\pm$, $\mathsf{C}$, $\mathsf{L}$, $\mathsf{m}$, $δ_{\mathrm{L}}$, $δ_{\mathrm{T}}$; the smoothness of $\mathcal{V}_s$ near a p2 configuration with its cone points off the edge of the band; the first variations with the identity (1) of §7; the three degeneracies $s_1 < s_2 < s_3$ and the numbers of negative eigenvalues between them.
- `configuration-variations.md` §2 to §4: the smoothness of $\mathcal{V}_s$, the first variations with the identity (1), and the second derivatives of a pair of cone points.
- `kernel-diagonal.md` §5: the density $h_i$ of $T$ with $h_0$, $h_2$, and the fourth derivative $γ(ι)$ of the diagonal at the equator.
- `occupancy-covariance-kernel.md` §3 to §5: $T$, $β$, $r_j$, $u_j$, $R = e^{-2 \lvert T \rvert}$, $x = s \lvert \sin U \rvert$, $M = \mathbb{E} \ln(1 + x)$.
- `mercator-limit.md` §2: for $s ≤ \frac{13}{20}$ every p2 configuration has a larger variance than Mercator.

## 2. Symmetry breaking at the three degeneracies

At each of $s_1$, $s_2$, $s_3$ one block of the Hessian has a simple null vector, and by `equatorial-pair-family.md` §8 the Hessian is nonsingular in the six other directions of the slice that fixes the common rotation, with 2, 1 and 0 negative eigenvalues among them. The null vector is a latitude shift at $s_1$, with signs $(-, +)$, fixed by $τ$; at $s_2$ and $s_3$ it is a mixed tilt, with signs $(-, -)$, fixed by $στ$.

$\mathcal{V}_s$ is $C^\infty$ near a p2 configuration whose cone points lie off the edge of the band (`configuration-variations.md` §2). The one-dimensional integrals of that section differentiate term by term only to second order; in the fourth-order terms below, the kinks of $\lvert T - t_j \rvert$ on the track contribute integrals over the strip between the equator and the displaced equatorial points, and the smoothness is what guarantees that the odd powers they produce cancel.

**The two displacements.** Take a member $A(ϱ, c)$ with $0 < ϱ < e^{-β}$ and $0 < c < 1$, real numbers $B$, $X$, $D$ and an amplitude $a$. The mixed tilt and the latitude shift of the member are the configurations with ordinates and longitudes

$$\text{mixed tilt:} \qquad t = (aB,\ -aB,\ t_c,\ -t_c), \qquad λ = (θ,\ -θ,\ π + aX,\ π - aX),$$

$$\text{latitude shift:} \qquad t = (aB,\ aB,\ t_c + aD,\ -t_c + aD), \qquad λ = (θ,\ -θ,\ π,\ π).$$

So $b = aB$ is the ordinate of the first equatorial point, $χ = aX$ the change of longitude of the northern cap point and $d = aD$ the common change of the two cap ordinates. In both, $σ$ maps $a$ to $-a$; $τ$ maps $a$ to $-a$ in the mixed tilt and fixes the latitude shift. The variance is therefore even in $a$, and by the smoothness

$$\mathcal{V}_s(a) - \mathcal{V}_s(0) = \mathsf{Q}\,a^2 + \mathsf{C}_4\,a^4 + O(a^6), \tag{1}$$

locally uniformly in $s$, $ϱ$, $c$ and the direction. The member need not be stationary.

**The second-order coefficient.** The mixed tilt is $a \sqrt{2}\,\big[B\,\frac{e_1 - e_2}{\sqrt{2}} + X\,\frac{e_7 - e_8}{\sqrt{2}}\big]$ and the latitude shift $a \sqrt{2}\,\big[B\,\frac{e_1 + e_2}{\sqrt{2}} + D\,\frac{e_3 + e_4}{\sqrt{2}}\big]$ in the unit vectors of `equatorial-pair-family.md` §7, so $\mathsf{Q}$ is the quadratic form of the block:

$$\mathsf{Q}_{\mathrm{tilt}}(B, X) = \mathsf{e}_-\,B^2 + 2\,\mathsf{m}\,BX + p\,\mathsf{L}\,X^2, \qquad \mathsf{Q}_{\mathrm{shift}}(B, D) = \mathsf{e}_+\,B^2 + 2p\,\mathsf{n}\,BD + p\,\mathsf{C}\,D^2, \qquad \mathsf{n} = \tfrac{1}{8} (S_+ - S_-).$$

In the latitude-shift block the four entries between an equatorial and a cap ordinate are equal: with the second derivatives of `configuration-variations.md` §4, $ε = -\operatorname{sgn} T$ for an equatorial point and $ε = \pm 1$ for the cap points, each is $\frac{1}{16} \big(\mathbb{E} \frac{1 - pR^2}{N_-} - \frac{1 - p}{N_+}\big) = \frac{p}{16} (S_+ - S_-)$, since $\frac{1 - p}{N_+} = 1 - pS_+$ and $\mathbb{E} \frac{1 - pR^2}{N_-} = 1 - pS_-$. The determinants of the two forms are $p\,δ_{\mathrm{T}}$ and $p\,δ_{\mathrm{L}}$.

**The fourth-order coefficient.** Let $h_0 = \frac{1}{πs}$, $h_2 = h_0 (s^{-2} - 2)$ and $γ(ι)$ be the density of $T$ at the equator, its second derivative there, and the fourth derivative of the diagonal at the equator (`kernel-diagonal.md` §5); $M = \mathbb{E} \ln(1 + x)$ and $G = -\frac{1}{2} \mathbb{E} \ln(1 - x^2)$ as in `equatorial-pair-family.md` §7; $ϖ = ϱ\,e^{\mathrm{i}(θ - π)}$, so that $\lvert 1 - ϖ \rvert^2 = N_+$; $\mathrm{Li}_{-1}(z) = \frac{z}{(1 - z)^2}$ and $\mathrm{Li}_{-2}(z) = \frac{z (1 + z)}{(1 - z)^3}$; and

$$\mathfrak{m} = \mathrm{i} X \ \text{in the mixed tilt}, \qquad \mathfrak{m} = D \ \text{in the latitude shift}.$$

*Proposition (fourth-order terms).* $\mathsf{C}_4$ is the sum of seven terms. Four are common to the two displacements:

$$\mathrm{(i)}\ \frac{B^4 γ}{192}, \qquad \mathrm{(ii)}\ \frac{B^4}{8} \Big(-\frac{h_0}{6} - h_0^2 - \frac{M h_2}{6}\Big), \qquad \mathrm{(iv)}\ \frac{B^4 (h_2 G - h_0)}{24},$$

$$\mathrm{(v)}\ \tfrac{1}{48} \operatorname{Re}\Big[\mathrm{Li}_{-2}(ϖ)\,(B - \mathfrak{m})^4 + \mathbb{E}\,\mathrm{Li}_{-2}(ϖR)\,(B + \mathfrak{m})^4\Big],$$

$$\mathrm{(vi)}\ \frac{h_0}{6} \operatorname{Re}\Big[\mathrm{Li}_{-1}(ϖ) \big(-B^4 + 2\,\mathfrak{m} B^3 - 3\,\mathfrak{m}^2 B^2\big)\Big] + \frac{h_2 B^4}{24} \ln N_+.$$

The two others are, in the mixed tilt,

$$\mathrm{(iii)}\ \frac{B^4}{4} \Big(\frac{h_0}{2 (1 - q)} + \frac{h_2 \ln(4 (1 - q))}{12}\Big), \qquad \mathrm{(vii)}\ \frac{X^4\,p (1 + p)}{6 (1 - p)^3},$$

and in the latitude shift

$$\mathrm{(iii)}\ B^4 \Big(\tfrac{1}{6}\,\mathbb{E} \operatorname{Re} \mathrm{Li}_{-2}\big(e^{2\mathrm{i}θ} R\big) + \frac{h_0}{24 (1 - q)} + \frac{h_2 \ln(4 (1 - q))}{48}\Big), \qquad \mathrm{(vii)}\ \frac{D^4}{12}\,\mathbb{E}\Big[\mathrm{Li}_{-2}\Big(\frac{p}{R}\Big) + \mathrm{Li}_{-2}(pR)\Big].$$

They are, in order: (i) the two equatorial diagonal terms; (ii) the zonal and (iii) the azimuthal part of the equatorial pair; (iv) the zonal part of the four pairs of an equatorial and a cap point; (v) their azimuthal part with the kinks removed; (vi) its correction on the strip; (vii) the cap points.

The proof uses the moments of the strip. Let $Y = \lvert T \rvert$, with density $2 h_i(y)$ on $(0, β)$ and $h_i(y) = h_0 + \frac{1}{2} h_2 y^2 + O(y^4)$, and for $b ≥ 0$ let $\hat{u} = (b - Y)^{+}$ and $\hat{v} = \min(Y, b)$. With $Y - \ln\cosh Y = \ln(1 + x) = Y - \frac{1}{2} Y^2 + O(Y^4)$,

$$\mathbb{E}\,\hat{u} = h_0 b^2 + \frac{h_2 b^4}{12} + O(b^6), \qquad \mathbb{E}\big[\hat{u} \ln(1 + x)\big] = \frac{h_0 b^3}{3} - \frac{h_0 b^4}{12} + O(b^5),$$

$$\mathbb{E}\,\hat{u}^2 = \frac{2 h_0 b^3}{3} + O(b^5), \qquad \mathbb{E}\,\hat{v}^2 = b^2 - \frac{4 h_0 b^3}{3} + O(b^5), \qquad \mathbb{E}\big[\hat{u} \ln\cosh Y\big] = \frac{h_0 b^4}{12} + O(b^6),$$

each by integration of a polynomial over $0 < y < b$; in the fourth, $\mathbb{E}\,\hat{v}^2 = 2 \int_0^b h_i\,y^2\,dy + b^2 \big(1 - 2 \int_0^b h_i\,dy\big)$.

*Proof of the proposition.* With $g_j = \lvert T - t_j \rvert - \ln\cosh T$,

$$\mathcal{V}_s = \tfrac{1}{16} \sum_j \big\{\operatorname{Var} g_j + 2\,\mathbb{E}\,\mathrm{Li_2}(r_j^2)\big\} + \tfrac{1}{8} \sum_{j < l} \operatorname{Cov}(g_j, g_l) + \tfrac{1}{4} \sum_{j < l} \mathbb{E} \operatorname{Re} \mathrm{Li_2}(u_j \bar{u}_l).$$

Both sides of (1) are even in $a$, so take $b = aB ≥ 0$; for $B = 0$ the strip is empty and only (v) and (vii) remain. Each piece below has an expansion in $a$ to fourth order with a remainder $O(a^5)$, and the coefficients of $a^4$ add up to $\mathsf{C}_4$ by (1). The derivatives of $t \mapsto \mathrm{Li_2}(z e^t)$ at 0 are $-\ln(1 - z)$, $\frac{z}{1 - z}$, $\mathrm{Li}_{-1}(z)$, $\mathrm{Li}_{-2}(z)$.

(i) For an equatorial point the brace is the diagonal $K$ of the kernel at the ordinate $\pm b$, an even smooth function of the ordinate with fourth derivative $γ$ at 0: the two points give $2 \cdot \frac{1}{16} \cdot \frac{γ b^4}{24}$.

(ii) With $ϵ = \operatorname{sgn} T$, $\lvert T \mp b \rvert - \ln\cosh T = \ln(1 + x) + \hat{u} \mp ϵ\,\hat{v}$, and $ϵ$ is independent of $Y$ with mean 0. So the covariance of the two equatorial fields is $\operatorname{Var}[\ln(1 + x) + \hat{u}] - \mathbb{E}\,\hat{v}^2$ in the mixed tilt and $\operatorname{Var}[\ln(1 + x) + \hat{u}] + \mathbb{E}\,\hat{v}^2$ in the latitude shift, where

$$\operatorname{Var}[\ln(1 + x) + \hat{u}] - \operatorname{Var} \ln(1 + x) = 2\,\mathbb{E}[\hat{u} \ln(1 + x)] - 2M\,\mathbb{E}\,\hat{u} + \mathbb{E}\,\hat{u}^2 - (\mathbb{E}\,\hat{u})^2.$$

By the moments the coefficient of $b^4$ is $-\frac{h_0}{6} - \frac{M h_2}{6} - h_0^2$, with the weight $\frac{1}{8}$. The terms in $b^3$ add up to $\frac{h_0 b^3}{3}$ in the mixed tilt and to 0 in the latitude shift.

(iii) Let $f(t) = \operatorname{Re} \mathrm{Li_2}(e^{2\mathrm{i}θ} e^t)$, with $f'(0) = -\frac{1}{2} \ln(4 (1 - q))$, $f''(0) = -\frac{1}{2}$ and $f'''(0) = -\frac{1}{4 (1 - q)}$; $f$ is real-analytic near 0, since $e^{2\mathrm{i}θ} ≠ 1$. In the mixed tilt $r_1 r_2 = e^{-2 \max(Y, b)}$, and the pair changes by

$$\tfrac{1}{4}\,\mathbb{E}\big[f(-2 \max(Y, b)) - f(-2Y)\big] = \tfrac{1}{2} \int_0^b h_i(y)\,\big[f(-2b) - f(-2y)\big]\,dy.$$

The second-order term of $f$ gives $-\frac{h_0 b^3}{3}$, which cancels the term of (ii); the third-order term gives $-\frac{1}{2} h_0 f'''(0)\,b^4$, and the first-order term against $\frac{1}{2} h_2 y^2$ gives $-\frac{1}{24} h_2 f'(0)\,b^4$. In the latitude shift $r_1 r_2 = e^{-2 \lvert T - b \rvert}$. Replacing $\lvert T - b \rvert$ by $T - b$ on the whole half $T > 0$ of the track and by $b - T$ on $T < 0$ gives $\frac{1}{8}\,\mathbb{E}\big[f(-2Y + 2b) + f(-2Y - 2b)\big]$, with fourth-order term $\frac{b^4}{6}\,\mathbb{E} f''''(-2Y)$. On $0 < T < b$ this replaces $f(-2 (b - T))$ by $f(2 (b - T))$; the correction is

$$\tfrac{1}{4} \int_0^b h_i(y)\,\big[f(-2 (b - y)) - f(2 (b - y))\big]\,dy = -\frac{h_0 f'(0)}{2}\,b^2 - \frac{h_2 f'(0)}{24}\,b^4 - \frac{h_0 f'''(0)}{6}\,b^4 + O(b^6),$$

the bracket being $-4 f'(0) (b - y) - \frac{8}{3} f'''(0) (b - y)^3 + \dots$ There is no term in $b^3$.

(iv) While the cap points stay outside the band, the two cap fields add up to $2 (t_c - \ln\cosh T)$ in both displacements, and the two equatorial fields to $2 [\ln(1 + x) + \hat{u}]$ plus a multiple of $ϵ\,\hat{v}$, which is uncorrelated with every even function of $T$. The four covariances change by $\frac{1}{8} \operatorname{Cov}(2 \hat{u}, -2 \ln\cosh T) = -\frac{1}{2} \big(\mathbb{E}[\hat{u} \ln\cosh Y] - G\,\mathbb{E}\,\hat{u}\big)$.

(v), (vi) Let $H(t) = \mathrm{Li_2}(ϖ e^t)$. For the equatorial point $(b, θ)$ and the northern and the southern cap point, $u_j \bar{u}_l$ is $ϖ$ times the exponential of

$$(T - a\mathfrak{m}) - \lvert T - b \rvert \qquad \text{and} \qquad -(T - a\mathfrak{m}) - \lvert T - b \rvert,$$

and the other equatorial point gives the same sum over the two cap points, by $στ$ in the mixed tilt and by $τ$ in the latitude shift; the four pairs contribute $\frac{1}{2} \operatorname{Re} \mathbb{E}$ of the sum of the two values of $H$. Replacing $\lvert T - b \rvert$ by $T - b$ on $T > 0$ and by $b - T$ on $T < 0$ gives

$$\tfrac{1}{4} \operatorname{Re} \mathbb{E}\big\{H(b - a\mathfrak{m}) + H(-b + a\mathfrak{m}) + H(-2Y + b + a\mathfrak{m}) + H(-2Y - b - a\mathfrak{m})\big\},$$

an even function of $a$ whose fourth-order term is (v). On $0 < T < b$, with $y = T$, $\hat{u} = b - y$ and $\hat{w} = y - a\mathfrak{m}$, the correction is

$$\tfrac{1}{2} \operatorname{Re} \int_0^b h_i(y) \sum_\pm \big[H(\pm \hat{w} - \hat{u}) - H(\pm \hat{w} + \hat{u})\big]\,dy, \qquad \tfrac{1}{2} \sum_\pm \big[\,\cdot\,\big] = -2 \hat{u}\,H'(0) - \big(\hat{u} \hat{w}^2 + \tfrac{1}{3} \hat{u}^3\big) H'''(0) + \dots,$$

the terms of odd order in $\hat{w}$ cancelling between the two cap points and the omitted terms being of fifth order in $(\hat{u}, \hat{w})$. With $\operatorname{Re} H'(0) = -\frac{1}{2} \ln N_+$, $\int_0^b \hat{u}\,y^2\,dy = \frac{b^4}{12}$ and

$$\int_0^b \big(\hat{u} \hat{w}^2 + \tfrac{1}{3} \hat{u}^3\big)\,dy = \frac{b^4}{6} - \frac{a\mathfrak{m}\,b^3}{3} + \frac{(a\mathfrak{m})^2 b^2}{2},$$

the fourth-order term of the correction is (vi). It has no term of third order.

(vii) Each cap field changes by a constant, so the variances and the covariance of the cap fields are constant. In the mixed tilt the cap diagonals are constant and the cap pair is $\frac{1}{4} \operatorname{Re} \mathrm{Li_2}(p\,e^{2\mathrm{i}aX})$. In the latitude shift the cap pair is $\frac{1}{4} \mathrm{Li_2}(p)$, and the two cap diagonals together are $\frac{1}{16}\,\mathbb{E}\big[\mathrm{Li_2}(\frac{p}{R} e^{2aD}) + \mathrm{Li_2}(\frac{p}{R} e^{-2aD}) + \mathrm{Li_2}(pR\,e^{2aD}) + \mathrm{Li_2}(pR\,e^{-2aD})\big]$, by the symmetry of $T$.

In (iii), (v) and (vi) the arguments of $\mathrm{Li_2}$ stay in a compact set on which it is analytic: $e^{2\mathrm{i}θ} e^t$ near the unit circle away from 1, and $ϖ e^t$ with $\lvert ϖ \rvert e^{β} < 1$; in (vii), $p\,e^{2β} < 1$. The strip lies in a neighbourhood of the equator on which $h_i$ is smooth. So each piece has the expansion claimed. ∎

**The reduction.** The following table fixes, at each degeneracy, the null direction, the amplitude and the function $Q(s)$, taken along the minimizers of the family.

| degeneracy | displacement | null direction | amplitude $a$ | $Q(s)$ |
|---|---|---|---|---|
| $s_1$ | latitude shift | $(B, D) = (1,\ -\mathsf{n} / \mathsf{C})$ | $b$ | $δ_{\mathrm{L}} / \mathsf{C}$ |
| $s_2$ | mixed tilt | $(B, X) = (1,\ -\mathsf{m} / (p \mathsf{L}))$ | $b$ | $δ_{\mathrm{T}} / \mathsf{L}$ |
| $s_3$ | mixed tilt | $(B, X) = (ζ, 1)$, $ζ = -\mathsf{m} / \mathsf{e}_-$ | $χ$ | $p\,δ_{\mathrm{T}} / \mathsf{e}_-$ |

The null direction is evaluated at $s_j$. $Q(s)$ is what remains of the quadratic form of the block when the other coordinate of the block is eliminated by its stationarity equation; the eliminated diagonal entries $p\,\mathsf{C}$, $p\,\mathsf{L}$, $\mathsf{e}_-$ are positive, negative and positive on the three brackets of the theorem below (§6). $Q(s_j) = 0$, and $Q'(s_j) = δ_{\mathrm{L}}' / \mathsf{C}$, $δ_{\mathrm{T}}' / \mathsf{L}$, $p\,δ_{\mathrm{T}}' / \mathsf{e}_-$, with the derivatives along the minimizers.

*Claim (reduction).* Near the minimizer of the family at $s_j$ and for $s$ near $s_j$, the stationary points of $\mathcal{V}_s$ modulo rotation are the critical points in $a$ of a smooth function $Ψ(s, a)$, even in $a$, with

$$Ψ(s, a) = Q(s)\,a^2 + \mathsf{C}_{\mathrm{red}}\,a^4 + O\big(\lvert s - s_j \rvert a^4 + a^6\big), \qquad \mathsf{C}_{\mathrm{red}} = \mathsf{C}_4 - \tfrac{1}{2}\,\mathsf{g}^{\mathsf{T}} H_{\mathrm{F}}^{-1} \mathsf{g}.$$

Here $\mathsf{C}_4$ is taken at the minimizer of the family at $s_j$ in the null direction, $\mathsf{g} = \nabla_{(p, η)} \mathsf{Q}$ with the direction held fixed, and $H_{\mathrm{F}}$ is the Hessian of $(p, η) \mapsto W_s(p, pη^2, pη)$, positive definite by `equatorial-pair-family.md` §3. The value of $Ψ$ at a critical point is the variance there minus $\mathcal{E}_{\mathrm{e}}(s)$, and the number of negative eigenvalues of the Hessian of $\mathcal{V}_s$ there, modulo rotation, is that of the six other directions at $s_j$, increased by one where $\partial_a^2 Ψ < 0$, provided $\partial_a^2 Ψ ≠ 0$.

*Proof.* On a slice that fixes the common rotation and is invariant under $σ$ and $τ$, take as coordinates the amplitude $a$ along the null direction and six others: the other coordinate of the block, measured from its value on the null direction, the two coordinates $(p, η)$ of the family, and the three of the two remaining blocks. The Hessian at $s_j$ restricted to the six is nonsingular: a vector $y$ of their span with $y'^{\mathsf{T}} H y = 0$ for all $y'$ of the span has $Hy$ orthogonal to the span and to the null vector, so $Hy = 0$, and $y = 0$ since the kernel of $H$ on the slice is the null line. By the implicit function theorem the six stationarity equations have a unique solution $y(s, a)$ near the minimizer, smooth by the smoothness of $\mathcal{V}_s$, and $Ψ(s, a) = \mathcal{V}_s(a, y(s, a)) - \mathcal{E}_{\mathrm{e}}(s)$; its critical points are the stationary points, and $y(s, 0)$ is the minimizer of the family.

The reflections act on $a$ by the signs of the null vector, and by uniqueness $y$ is equivariant. In the mixed tilt $σ$ and $τ$ both map $a$ to $-a$, so a coordinate with signs $(-, +)$ or $(+, -)$ is at once even and odd in $a$ and vanishes; in the latitude shift the same holds for the signs $(+, -)$ and $(-, -)$ through $τ$. The other coordinate of the block is odd in $a$, and at $s_j$ its linear term vanishes, the direction being null, so it is $O(\lvert s - s_j \rvert a + a^3)$. The family coordinates are even in $a$. $Ψ$ is even.

At $s_j$, write the family coordinates as the minimizer plus $y_{\mathrm{F}}$. By (1) applied at the neighbouring members of the family, the variance is $\mathcal{E}_{\mathrm{e}} + \frac{1}{2} y_{\mathrm{F}}^{\mathsf{T}} H_{\mathrm{F}} y_{\mathrm{F}} + (\mathsf{Q} + \mathsf{g}^{\mathsf{T}} y_{\mathrm{F}})\,a^2 + \mathsf{C}_4 a^4$ up to terms of sixth order for $y_{\mathrm{F}} = O(a^2)$, with $\mathsf{Q} = 0$; the other coordinate of the block enters at sixth order. Stationarity in $y_{\mathrm{F}}$ gives $y_{\mathrm{F}} = -H_{\mathrm{F}}^{-1} \mathsf{g}\,a^2 + O(a^4)$ and the value $\mathsf{C}_{\mathrm{red}}\,a^4$. For $s$ near $s_j$ the coefficient of $a^2$ in $Ψ$ is half the second derivative of the reduced function at $a = 0$, the quotient of the determinant of the block by the eliminated diagonal entry, with the normalization of the table: this is $Q(s)$.

For the eigenvalues, the Hessian of $\mathcal{V}_s$ in the coordinates $(a, y)$ at a stationary point has the block of the six coordinates nonsingular, with as many negative eigenvalues as at $s_j$ by continuity, and $\partial_a^2 Ψ$ is its Schur complement; the numbers of negative eigenvalues add. ∎

*Theorem (symmetry breaking).* The three degeneracies lie in

$$\tfrac{2387}{20000} < s_1 < \tfrac{239}{2000}, \qquad \tfrac{769}{6250} < s_2 < \tfrac{1231}{10000}, \qquad \tfrac{1803}{5000} < s_3 < \tfrac{361}{1000},$$

$Q'(s_j) > 0$ at all three, and $\mathsf{C}_{\mathrm{red}} < 0$ at $s_1$ and $s_2$, $\mathsf{C}_{\mathrm{red}} > 0$ at $s_3$. Consequently, in a neighbourhood of the minimizer of the family at $s_j$ and modulo rotation, the stationary points of $\mathcal{V}_s$ are the minimizers of the family and exactly two further branches, which exist on one side of $s_j$:

| degeneracy | side | each branch is fixed by | the two are exchanged by | negative eigenvalues | variance against $\mathcal{E}_{\mathrm{e}}(s)$ |
|---|---|---|---|---|---|
| $s_1$ | $s > s_1$ | $τ$ | $σ$ | 3 | above |
| $s_2$ | $s > s_2$ | $στ$ | $σ$ and $τ$ | 2 | above |
| $s_3$ | $s < s_3$ | $στ$ | $σ$ and $τ$ | 0 | below |

On the two branches

$$a = \pm \mathsf{A}_j \sqrt{\lvert s - s_j \rvert} + O\big(\lvert s - s_j \rvert^{3/2}\big), \qquad \mathsf{A}_j = \sqrt{\frac{Q'(s_j)}{2\,\lvert \mathsf{C}_{\mathrm{red}} \rvert}}, \qquad \mathcal{V}_s = \mathcal{E}_{\mathrm{e}}(s) - \frac{Q'(s_j)^2}{4\,\mathsf{C}_{\mathrm{red}}} (s - s_j)^2 + O\big(\lvert s - s_j \rvert^3\big),$$

and both are nondegenerate modulo rotation. The branches from $s_3$ are strict local minima of $\mathcal{V}_s$ among all p2 configurations. At $s_j$ itself the minimizer of the family is the only stationary point of the neighbourhood, degenerate in one direction: a saddle at $s_1$ and $s_2$, a strict local minimum at $s_3$.

*Proof.* The signs of $δ_{\mathrm{L}}$, respectively $δ_{\mathrm{T}}$, at the two ends of each bracket, the signs of the eliminated diagonal entries, and the following enclosures over the brackets are obtained by one program for each degeneracy (§6), with the minimizer enclosed as in `equatorial-pair-family.md` §8.

| | ratio in the null direction | $\mathsf{C}_4$ | $\frac{1}{2} \mathsf{g}^{\mathsf{T}} H_{\mathrm{F}}^{-1} \mathsf{g}$ | $\mathsf{C}_{\mathrm{red}}$ | $Q'$ | $\mathsf{A}_j$ |
|---|---|---|---|---|---|---|
| $s_1$ | $\frac{d}{b} \in [-0.3516, -0.3475]$ | $[-14.7699, -14.6354]$ | $[0.6309, 0.6502]$ | $[-15.4200, -15.2663]$ | $[7.2514, 7.4203]$ | $[0.4849, 0.4930]$ |
| $s_2$ | $\frac{χ}{b} \in [-0.1860, -0.1847]$ | $[-13.0929, -13.0455]$ | $[0.5196, 0.5265]$ | $[-13.6194, -13.5652]$ | $[6.4150, 6.4749]$ | $[0.4852, 0.4886]$ |
| $s_3$ | $\frac{b}{χ} = ζ \in [0.0727, 0.0749]$ | $[0.04870, 0.04915]$ | $[0.04163, 0.04522]$ | $[0.00348, 0.00752]$ | $[0.0650, 0.0796]$ | $[2.08, 3.38]$ |

The quotient $\partial_a Ψ / a = 2Q(s) + 4\,\mathsf{C}_{\mathrm{red}}\,a^2 + \dots$ is smooth and even in $a$, with derivative $2Q'(s_j) ≠ 0$ in $s$ at $(s_j, 0)$, so its zeros form the graph $s = s_j - \frac{2\,\mathsf{C}_{\mathrm{red}}}{Q'(s_j)} a^2 + O(a^4)$, which lies on the side stated and gives the two branches, and $\partial_a Ψ$ has no other zero than these and $a = 0$. The reflections that map $a$ to $-a$ exchange the two, and the one that fixes $a$ fixes each. On the branches $\partial_a^2 Ψ = -4Q(s) + O((s - s_j)^2)$, negative at $s_1$ and $s_2$ and positive at $s_3$, and $Ψ = -\frac{Q^2}{4\,\mathsf{C}_{\mathrm{red}}}$ to leading order; with the 2, 1 and 0 negative eigenvalues of the six other directions the claim gives 3, 2 and 0. At $s_j$, $Ψ = \mathsf{C}_{\mathrm{red}}\,a^4 + O(a^6)$, and at $s_3$ the six other directions are positive. ∎

Numerically $\mathsf{C}_{\mathrm{red}}$ = −15.34, −13.59, 0.0055, $Q'$ = 7.335, 6.445, 0.0722 and $\mathsf{A}_j$ = 0.489, 0.487, 2.55 at the three degeneracies, and the stationary points found near them have the predicted amplitudes, variances and eigenvalues (§4, §6). At $s_3$ the fourth-order coefficient is the small difference of 0.0489 and 0.0434, and its enclosure is correspondingly wide. The statements are local: the extent of the neighbourhoods and the continuation of the six branches are not addressed, and the count of negative eigenvalues holds near $s_j$ only; on the branches from $s_2$ it changes at $s - s_2 = 0.00219$ (§3). At these inclinations every p2 configuration has a variance above Mercator's (`mercator-limit.md` §2), so the branches bear on the local structure of $\mathcal{V}_s$ and not on its minimizers.

## 3. A further symmetry breaking on the branch from $s_2$

The two branches that leave the family at $s_2$ are fixed by $στ$. This section follows the one with $b > 0$, writes $A_2^{+}$ for its members, and shows that it loses this last symmetry at an inclination $s_\star$ shortly above $s_2$. The other branch is its mirror image and behaves in the same way.

**Coordinates.** Seven coordinates on the slice that fixes the common rotation: four even ones $\mathbf{x} = (b, t_c, θ, χ)$ and three odd ones $\mathbf{u} = (y, d, \ell)$, with ordinates and longitudes

$$t = (y + b,\ y - b,\ d + t_c,\ d - t_c), \qquad λ = (\ell + θ,\ \ell - θ,\ π - \ell + χ,\ π - \ell - χ).$$

For $\mathbf{u} = 0$ these are the configurations fixed by $στ$, with the coordinates of the mixed tilt of §2; $y$ is the mean ordinate of the two equatorial points, $d$ the common shift of the cap ordinates, and $\ell$ turns the equatorial pair against the cap pair. With the labels of the two pairs exchanged, $στ$ acts by $(\mathbf{x}, \mathbf{u}) \mapsto (\mathbf{x}, -\mathbf{u})$. So $\mathcal{V}_s$ is even in $\mathbf{u}$, its gradient in $\mathbf{u}$ vanishes at $\mathbf{u} = 0$, and the Hessian there splits into an even block $H_{\mathrm{e}} = \partial_{\mathbf{x}}^2 \mathcal{V}_s$ and an odd block $H_{\mathrm{o}} = \partial_{\mathbf{u}}^2 \mathcal{V}_s$. The seven coordinate directions are orthogonal in the Euclidean metric of the eight coordinates $(t, λ)$ of `equatorial-pair-family.md` §7, with squared lengths 2 for the even ones and $(2, 2, 4)$ for the odd ones; eigenvalues below are those of the blocks normalized by these lengths, which are the eigenvalues of the Hessian of `equatorial-pair-family.md` §7 modulo rotation.

**The first variations.** The gradient of $\mathcal{V}_s$ is taken in the form of `configuration-variations.md` §3, with the phases $U_j$ of the two points inside the band, the three pieces of $U$ cut at $U_2$ and $U_1$ while $t_2 < t_1$ (`equatorial-pair-family.md` §7), and the identity (1) of `configuration-variations.md` §3, which leaves on each piece, rescaled to $[0, 1]$, an integrand analytic up to both ends.

*Claim (analytic continuation).* Near a configuration with $t_1 = t_2$ inside the band, the two cap points outside and the two equatorial longitudes distinct, the formula for the gradient written with the signs of $t_2 < t_1$ and the middle piece taken with its signed length extends analytically across $t_1 = t_2$, and the extension is the gradient of $\mathcal{V}_s$ on both sides.

*Proof.* The formula is an integral over $[0, 1]$ of a function analytic in the rescaled phase and in the parameters, the arguments of its logarithms staying away from 0 near such a configuration, by the identity (1) of `configuration-variations.md` §3 for the two points inside the band and because the equatorial longitudes differ; so it is analytic in the parameters; call it $\mathcal{G}_+$, and $\mathcal{G}_-$ the one written with the signs of $t_1 < t_2$. The gradient of $\mathcal{V}_s$ is $C^\infty$ by the smoothness claim of `configuration-variations.md` §2 and equals $\mathcal{G}_+$ for $t_2 < t_1$ and $\mathcal{G}_-$ for $t_1 < t_2$. At a point with $t_1 = t_2$ both have the Taylor series of the gradient, so $\mathcal{G}_+ = \mathcal{G}_-$ near it. ∎

In particular the gradient of $\mathcal{V}_s$ is real-analytic near such configurations, with the holomorphic extension given by the formula. On $\mathbf{u} = 0$, where $t_1 - t_2 = 2b$, the reflection $(b, χ) \mapsto (-b, -χ)$ is the restriction of $σ$, so $\partial_b \mathcal{V}_s$ and $\partial_χ \mathcal{V}_s$ are odd and $\partial_{t_c} \mathcal{V}_s$, $\partial_θ \mathcal{V}_s$ even under it, also for the extension.

*Theorem (secondary symmetry breaking).* There is an inclination $s_\star$ and a stationary point of $\mathcal{V}_{s_\star}$ fixed by $στ$ with

$$0.12526040632158 < s_\star < 0.12526040632162,$$

$$0.02288036254479 < b < 0.02288036254481, \qquad 0.7204369972961 < t_c < 0.7204369972963,$$

$$0.9490447787637 < θ < 0.9490447787639, \qquad -0.00436796680988 < χ < -0.00436796680986,$$

at which the Hessian modulo rotation has a simple eigenvalue 0. The null direction is odd under $στ$: $\mathbf{n} = (1, n_d, n_\ell)$ in the coordinates $(y, d, \ell)$, with $n_d \in (-0.361160, -0.361159)$ and $n_\ell \in (0.042783, 0.042785)$. The other six eigenvalues are

| block | eigenvalues in |
|---|---|
| even | $(-0.03009, -0.03006)$, $(-0.01897, -0.01894)$, $(0.13140, 0.13143)$, $(0.40448, 0.40451)$ |
| odd | $(0.02923, 0.02926)$, $(0.27004, 0.27007)$ |

This point lies on the branch from $s_2$ with $b > 0$: it is joined to the minimizer of the family at $s_2$ by a continuous curve of stationary points fixed by $στ$, a graph over $0 ≤ b ≤ 0.024$, on which $s_2 \in (0.123072290248566,\ 0.123072290248568)$ at $b = 0$. Near the point the stationary points fixed by $στ$ form a smooth curve $A_2^{+}(s)$, along which the vanishing eigenvalue has a slope in $(-10.122, -10.120)$ in $s$, and the stationary points of $\mathcal{V}_s$ in a neighbourhood of it, modulo rotation, are exactly:

| inclination | stationary points | symmetry | negative eigenvalues |
|---|---|---|---|
| $s < s_\star$ | $A_2^{+}(s)$ | fixed by $στ$ | 2 |
| $s = s_\star$ | $A_2^{+}(s_\star)$ | fixed by $στ$ | 2, and one eigenvalue 0 |
| $s > s_\star$ | $A_2^{+}(s)$ | fixed by $στ$ | 3 |
| $s > s_\star$ | two further saddles, exchanged by $στ$ | none | 2 each |

On the two further branches the displacement along the null direction, measured by its Euclidean length $a$ with the sign of $y$, is

$$a = \pm \mathsf{A}_\star \sqrt{s - s_\star} + O\big((s - s_\star)^{3/2}\big), \qquad 0.3639 < \mathsf{A}_\star < 0.3642;$$

in the mean equatorial ordinate, $y = \pm \mathsf{A}_\star ν^{-1} \sqrt{s - s_\star} + \dots$ with $ν^2 = 2 + 2 n_d^2 + 4 n_\ell^2$ and $\mathsf{A}_\star ν^{-1} \in (0.2415, 0.2419)$. The same holds at the mirror image on the branch with $b < 0$.

*Proof.* The enclosures are obtained in ball arithmetic by one program, from the first variations in the form (1) of `configuration-variations.md` §3 (§5, §6).

*The point.* The seven equations

$$\partial_{\mathbf{x}} \mathcal{V}_s(\mathbf{x}, 0) = 0, \qquad H_{\mathrm{o}}(s, \mathbf{x})\,(1, n_d, n_\ell)^{\mathsf{T}} = 0 \tag{2}$$

in the seven unknowns $(s, \mathbf{x}, n_d, n_\ell)$ have a zero in a box of radius $10^{-32}$ in the maximum norm, by a contraction: with a fixed matrix $\mathsf{P}$ close to the inverse of the Jacobian, the map $z \mapsto z - \mathsf{P}\,\mathcal{F}(z)$ moves the centre by less than $5.6 \times 10^{-44}$ and has a Lipschitz constant below $4.8 \times 10^{-5}$ on the box. The enclosures of the theorem contain the box. On the box the eigenvalues of the two normalized blocks are separated by the numbers of negative pivots of the block minus a multiple of the identity at the ends of the six intervals of the table. The odd block has exactly one eigenvalue below 0.02923, and by (2) it is 0. So the eigenvalue 0 is simple, the even block is invertible with two negative eigenvalues, and the odd block is positive on any complement of the null direction.

*The curve from $s_2$.* Put $χ = bK$ and, at $\mathbf{u} = 0$,

$$\mathcal{F}_2(b;\ s, t_c, θ, K) = \Big(\frac{\partial_b \mathcal{V}_s}{b},\ \partial_{t_c} \mathcal{V}_s,\ \partial_θ \mathcal{V}_s,\ \frac{\partial_χ \mathcal{V}_s}{b}\Big), \tag{3}$$

with $\partial_b$ at fixed $χ$. By the claim and the parities, $\mathcal{F}_2$ is analytic and even in $b$, the quotients being removable at $b = 0$. For $b ≠ 0$ its zeros are the stationary points fixed by $στ$. At $b = 0$ the second and third components are the stationarity equations of the family, whose only solution with the cap points outside the band is the minimizer (`equatorial-pair-family.md` §3), and the first and fourth are twice the mixed-tilt block of `equatorial-pair-family.md` §7 applied to $(1, K)$. For every $b$ in $[0, 0.024]$ a contraction with one fixed matrix shows that $\mathcal{F}_2(b; \cdot) = 0$ has exactly one solution within $10^{-21}$, in the maximum norm, of a recorded even polynomial in $b$, with a Jacobian that is invertible there; so the solutions form a continuous curve. At $b = 0$ its inclination lies in $(0.12304, 0.12310)$ and the mixed-tilt block is singular; by the theorem of `equatorial-pair-family.md` §8 this is $s_2$, by the theorem of §2 the curve for small $b > 0$ is the branch from $s_2$ with $b > 0$, and $K(0) = -\mathsf{m} / (p \mathsf{L})$. The box of the first step, written in $(s, t_c, θ, χ / b)$ at its $b$, lies within $5.3 \times 10^{-31}$ of the polynomial, so the point is on the curve.

*The reduction.* As in §2, with the curve $A_2^{+}(s)$ in the place of the family: it exists and is smooth near the point because $H_{\mathrm{e}}$ is invertible. Write $\mathbf{u} = y\,\mathbf{n} + (0, u_2, u_3)$ and eliminate $\mathbf{x}$, $u_2$, $u_3$ by their stationarity equations; the six-dimensional block is invertible, being the sum of $H_{\mathrm{e}}$ and of the odd block on a complement of $\mathbf{n}$. By the uniqueness of the solution and the action of $στ$, the displacement of $\mathbf{x}$ is even in $y$ and $(u_2, u_3)$ is odd, of order $\lvert s - s_\star \rvert\,\lvert y \rvert + \lvert y \rvert^3$ since $H_{\mathrm{o}} \mathbf{n} = 0$ at $s_\star$. The reduced function, the variance minus that of $A_2^{+}(s)$, is

$$Ψ(s, y) = Q(s)\,y^2 + \mathsf{C}_{\mathrm{red}}\,y^4 + O\big(\lvert s - s_\star \rvert y^4 + y^6\big), \qquad \mathsf{C}_{\mathrm{red}} = \mathsf{C}_4 - \tfrac{1}{2}\,\mathsf{g}^{\mathsf{T}} H_{\mathrm{e}}^{-1} \mathsf{g},$$

with, $D_{\mathbf{n}}$ denoting the derivative along $\mathbf{n}$ in the odd coordinates,

$$\mathsf{C}_4 = \tfrac{1}{24}\,D_{\mathbf{n}}^4 \mathcal{V}_s, \qquad \mathsf{g} = \tfrac{1}{2}\,D_{\mathbf{n}}^2\,\partial_{\mathbf{x}} \mathcal{V}_s, \qquad Q'(s_\star) = \tfrac{1}{2}\,\mathbf{n}^{\mathsf{T}} \big(\partial_s + D_{\mathbf{x}'}\big) H_{\mathrm{o}}\,\mathbf{n}, \qquad \mathbf{x}' = -H_{\mathrm{e}}^{-1}\,\partial_s \partial_{\mathbf{x}} \mathcal{V}_s.$$

Here the displacement of $\mathbf{x}$ is $-H_{\mathrm{e}}^{-1} \mathsf{g}\,y^2 + O(y^4)$ at $s_\star$, which gives the correction; $Q(s)$ is half the Schur complement of the odd block along $A_2^{+}(s)$ with the first coordinate kept, and in its derivative at $s_\star$ the derivative of the eliminating vector is multiplied by $H_{\mathrm{o}} \mathbf{n} = 0$; $\mathbf{x}'$ is the tangent of the curve. The simple eigenvalue has the slope $2 Q'(s_\star) / ν^2$. The enclosures are

| | in $y$ | in $a = νy$ |
|---|---|---|
| $\mathsf{C}_4$ | $(-15.08727, -15.08726)$ | $(-2.93259, -2.93257)$ |
| $\frac{1}{2} \mathsf{g}^{\mathsf{T}} H_{\mathrm{e}}^{-1} \mathsf{g}$ | $(-113.31314, -113.31313)$ | $(-22.02521, -22.02518)$ |
| $\mathsf{C}_{\mathrm{red}}$ | $(98.22586, 98.22588)$ | $(19.09260, 19.09263)$ |
| $Q'(s_\star)$ | $(-11.47864, -11.47862)$ | $(-5.06070, -5.06068)$ |
| $\sqrt{-Q' / (2\,\mathsf{C}_{\mathrm{red}})}$ | $(0.24172250, 0.24172252)$ | $(0.36404680, 0.36404682)$ |

the second column being the first divided by $ν^4$, $ν^4$, $ν^4$, $ν^2$ and multiplied by $ν$. So $Q'(s_\star) < 0$ and $\mathsf{C}_{\mathrm{red}} > 0$. The quotient $\partial_y Ψ / y$ is smooth and even, with derivative $2Q'(s_\star) ≠ 0$ in $s$, and its zeros form the graph $s = s_\star - \frac{2\,\mathsf{C}_{\mathrm{red}}}{Q'(s_\star)}\,y^2 + O(y^4)$, on the side $s > s_\star$: these are the two further branches, and there are no other stationary points near the point than these and $A_2^{+}(s)$. On them $\partial_y^2 Ψ = -4Q(s) + O((s - s_\star)^2) > 0$; on $A_2^{+}(s)$, $\partial_y^2 Ψ = 2Q(s)$, positive below $s_\star$ and negative above. The six eliminated directions carry two negative eigenvalues, and the numbers add as in §2.

*The symmetries.* Near the point the four ordinates are distinct. A symmetry in longitude alone that preserves a configuration then fixes each of its points: a rotation other than the identity fixes none, and a reflection requires all four longitudes to be equal modulo $π$, while the equatorial longitudes differ by $2θ$. A symmetry that reverses the latitudes exchanges the two points inside the band, which requires $y = 0$, and the two cap points. For $y = 0$, combined with the rotation by $α$ it requires $2θ + α = α - 2θ = 0$ modulo $2π$, so $4θ = 0$ modulo $2π$, which is excluded; combined with the reflection $λ \mapsto 2λ_0 - λ$ it requires $λ_0 = 0$ modulo $π$, and this is $στ$. ∎

The correction from the even block is negative here, $H_{\mathrm{e}}$ being indefinite, and it decides the side: $\mathsf{C}_4$ alone is negative. Numerically $\mathsf{C}_{\mathrm{red}}$ = 19.0926115 and $\mathsf{A}_\star$ = 0.36404681 in the amplitude $a$, the slope of the eigenvalue is −10.12138123, and the stationary points found on the three branches agree with the table (§4, §6). At $s_\star$, an inclination of 7.196°, the variance of $A_2^{+}$ is above that of Mercator, like that of every p2 configuration at these inclinations (`mercator-limit.md` §2). The statement is local; where the two further branches lead is not addressed.

## 4. Numerical observations

- **The branches of §2 from $s_3$.** Descent of the general evaluation from the minimizer of the family displaced along the mixed tilt, in either sense, ends at two mirror-image minima with $χ / \sqrt{s_3 - s}$ = 2.371, 2.456, 2.502, 2.527 and $(\mathcal{V}_s - \mathcal{E}_{\mathrm{e}}) / (s - s_3)^2$ = −0.2318, −0.2333, −0.2336, −0.2320 at $s_3 - s$ = 0.016, 0.008, 0.004, 0.002; the two together give $Q'$ = 0.0825, 0.0773, 0.0746, 0.0727 and $\mathsf{C}_{\mathrm{red}}$ = 0.00733, 0.00641, 0.00596, 0.00569, tending to the values 0.072 and 0.0055 obtained at $s_3$.
- **The branches of §2 from $s_1$ and $s_2$.** Solving the stationarity equations with the symmetry of the branch imposed, at $s - s_j$ = 0.004, 0.002, 0.001: from $s_1$, $b / \sqrt{s - s_1}$ = 0.4931, 0.4910, 0.4900 and $d / b$ = −0.3603, −0.3549, −0.3522, with 3 negative eigenvalues modulo rotation at each; from $s_2$, $b / \sqrt{s - s_2}$ = 0.4910, 0.4889, 0.4879 and $χ / b$ = −0.1956, −0.1904, −0.1879, with 3, 2, 2 negative eigenvalues, the first point lying beyond $s_\star$ of §3. The variance exceeds $\mathcal{E}_{\mathrm{e}}$ by 8.71e-7 and 7.58e-7 at $s - s_j = 0.001$, against 8.77e-7 and 7.64e-7 from the leading term of §2.
- **Near $s_\star$ of §3.** On the branch from $s_2$ with $b > 0$ the eigenvalue that vanishes at $s_\star$ is +0.001008 at $s_\star - 10^{-4}$ and −0.001016 at $s_\star + 10^{-4}$, with 2 and 3 negative eigenvalues. Stationary points with the mean equatorial ordinate prescribed, $y$ = 0.002, 0.001, 0.0005, lie at $s - s_\star$ = 6.8442e-5, 1.7114e-5, 4.2786e-6, with $\lvert y \rvert / \sqrt{s - s_\star}$ = 0.241751, 0.241730, 0.241724 against 0.241723 from §3, 2 negative eigenvalues each, and the eigenvalue born at 0 equal to 0.001302, 0.000341, 0.000086; $y = -0.0005$ gives the mirror image at the same inclination.

## 5. Evaluation

The programs for §2 are in `formalization/crossing/`, in binary64 interval arithmetic with outward steps, on the functions of the program of `equatorial-pair-family.md` §8; those for §3 are in `frozen/secondary-mixed-tilt/`.

- **§2.** Three programs on the functions of the program of `equatorial-pair-family.md` §8, one for each degeneracy: `check_s1_bifurcation.py`, `check_s2_bifurcation.py` and `check_equatorial_bifurcation.py`. Each gives the signs of $δ_{\mathrm{L}}$, respectively $δ_{\mathrm{T}}$, at the two ends of its bracket with 32768 panels, and over the bracket, with 32768 panels for $s_1$ and $s_2$ and 8192 for $s_3$, the minimizer, the ratio in the null direction, the sign of the eliminated diagonal entry, the seven terms of $\mathsf{C}_4$ with complex quantities as pairs of real intervals, $\mathsf{g}$, $H_{\mathrm{F}}$ with its positivity, $\mathsf{C}_{\mathrm{red}}$ and $Q'$. The opening comment of `check_s2_bifurcation.py` names $s_3$; the program works on the bracket of $s_2$ with the direction $(B, X) = (1, -\mathsf{m} / (p \mathsf{L}))$. Three floating-point programs compare with the general variance, the track being cut at the ordinates of the displaced points: `explore_equatorial_bifurcation.py` for $\mathsf{C}_4$ and $\mathsf{C}_{\mathrm{red}}$ at $s_3$; `crosscheck_local_quartic.py` for the same at $s_1$ and $s_2$, with the eigenvalues on the branches; `check_general_directions.py` for the seven terms in eight directions at a member that is not a minimizer. The last two use the evaluation of `occupancy_symmetry_branch_stable.py`.
- **§3.** In `frozen/secondary-mixed-tilt/`, one program in ball arithmetic at 288 bits, through python-flint: `replay.py` with `gradient.py`, `event.py` and `continuation.py`.
  - *First variations.* Each of the three pieces of the phase is rescaled to $[0, 1]$ and cut into 8 panels, with an $n$-point Gauss–Legendre rule on each, $n = 53$ for the point and $n = 36$ for the curve, the first term of the identity (1) of `configuration-variations.md` §3 being integrated in closed form. The program checks that the integrand, continued to complex values, is holomorphic and of modulus below 1000 on the disk of four times the half-length around each panel, for all parameters in complex rectangles around the region used: $s$ in $[0.116, 0.134]$, the two ordinates inside the band in $[-0.034, 0.034]$, $t_c$ in $[0.697, 0.744]$, $θ$ in $[0.920, 0.978]$, the cap longitudes in $[3.120, 3.163]$, with imaginary parts up to 0.005, 0.012, 0.013, 0.015 and 0.016; every logarithm is taken of a number with positive real part, and the largest modulus found is below 1.471. A function holomorphic and bounded by 1000 on such a disk differs on the panel from its Taylor polynomial of degree $2n - 1$ by at most $1000 \cdot 4^{-2n} / (1 - \frac{1}{4})$, and the rule is exact for the polynomial, so each first variation carries the error $6 \cdot 1000 \cdot 4^{-2n} / (1 - \frac{1}{4})$. On the complex rectangles each first variation is bounded by 3020 and each derivative in one of the seven coordinates by 13000.
  - *Derivatives.* The $k$-th derivative of a first variation along a direction is the symmetric difference formula on $2m + 1$ points of step $h$ that is exact through degree $2m$, with weights $w_j$ from the moment equations in rational arithmetic; for a function bounded by $M$ = 13000 on the complex disk of radius $r = 2^{-12}$ its error is at most $M h^{-k} \sum_j \lvert w_j \rvert\,(mh / r)^{2m + 1} / (1 - mh / r)$, by Cauchy's bound on the Taylor coefficients, with $h$ between $2^{-34}$ and $2^{-25}$ and $m$ from 3 to 5. Mixed derivatives are differences of second derivatives along the sum and the difference of two directions.
  - *The point.* The Jacobian of (2) is enclosed over the box by such derivatives; the eigenvalues are separated by the signs of the pivots of the elimination in ball arithmetic at the ends of the intervals, proposed in floating point.
  - *The curve.* With $b = 0.024\,x$, the recorded polynomial `predictor.json` has 24 vector coefficients of $T_0, T_2, \dots, T_{46}$. For $x$ in the ellipse with foci $\pm 1$ and sum of semi-axes $ρ = \frac{3}{2}$, and each of the four unknowns within 0.001 of the polynomial in the complex plane, the configuration stays in the rectangles above, so each component of (3) is bounded by $M_2 = 13000 / (0.024 \cdot \frac{ρ - ρ^{-1}}{2})$ there, the quotients by $b$ being bounded on the boundary and the bound extending inside by the maximum principle. The residual along the polynomial is interpolated at 204 Chebyshev nodes and its Jacobian at 88, with the interpolation error $4 M_2 ρ^{1 - n} / (ρ - 1)$, respectively the same with $M_2 / 0.001$; the Jacobian at a node is a central difference of step $2^{-40}$ with its Cauchy remainder, and $8 M_2 r / (0.001 - r)^2$ is added for the tube of radius $r = 10^{-21}$. The range of an interpolant is bounded by its constant coefficient and the sum of the moduli of the others.
  - `floating.py` repeats the computation in binary64 with a graded Gauss–Legendre rule and differences of the first variations, and solves for stationary points off the symmetry.

`numerics/conformal/checks/occupancy_symmetry_breaking_check.py` checks §2 in floating point with the formulas coded from this note. It evaluates the variance of four cone points by a 96-point Gauss–Legendre rule on each piece of the phase between the ordinates of the cone points inside the band, graded at both ends of a piece by the substitution with derivative proportional to $(1 - v^2)^3$; takes the quadratic forms from second differences and the fourth-order coefficient from the combination $[\mathcal{V}(2a) - 4 \mathcal{V}(a) + 3 \mathcal{V}(0)] / (12 a^4)$ at $a$ = 0.012 and 0.006, extrapolated; finds the minimizer of the family by a Newton iteration, $\mathsf{g}$, $H_{\mathrm{F}}$ and $Q'$ by central differences; and solves the stationarity equations of a branch in the four coordinates that its symmetry leaves free, with the gradient and the Hessian in all eight coordinates by central differences.

`numerics/conformal/checks/occupancy_secondary_tilt_check.py` checks §3 with mpmath at 50 digits, and at 30 digits for the stationary points, with no enclosure. It evaluates the first variations in the form given before the identity (1) of `configuration-variations.md` §3, without that identity, by a tanh–sinh rule of step $2^{-5}$ on each piece of the phase, 285 nodes at 50 digits; the distances of a node to the two ends of its piece are computed without cancellation, and $t_j - T$ for a point inside the band from $\tanh(T - t_j) = \frac{X - \tanh t_j}{1 - X \tanh t_j}$ with $X - \tanh t_j = 2s \cos\frac{U + U_j}{2} \sin\frac{U - U_j}{2}$. Derivatives are central differences of the first variations with steps from $10^{-14}$ to $10^{-7}$, and stationary points come from Newton iterations with such Jacobians. The program reads the centre of the box of §3 and `predictor.json`, and nothing else, from the ball-arithmetic program.

## 6. Validation

Runs of 2026-12-05. The received programs reproduce their recorded outputs.

| statement | received programs, binary64 intervals |
|---|---|
| §2, $δ_{\mathrm{L}}$ at $s = \frac{2387}{20000}$, $\frac{239}{2000}$ | in [−6.789e-5, −5.611e-5], [5.256e-5, 6.440e-5] |
| §2, $δ_{\mathrm{T}}$ at $s = \frac{769}{6250}$, $\frac{1231}{10000}$ | in [1.369e-5, 2.286e-5], [−2.024e-5, −1.109e-5] |
| §2, $δ_{\mathrm{T}}$ at $s = \frac{1803}{5000}$, $\frac{361}{1000}$ | in [−2.379e-5, −2.42e-6], [6.04e-6, 2.744e-5] |
| §2, $p$ and $η$ over the brackets of $s_1$, $s_2$, $s_3$ | in [0.23872, 0.23883], [1.19223, 1.19236]; [0.23771, 0.23777], [1.19461, 1.19467]; [0.16608, 0.16656], [1.39615, 1.39682] |
| §2, the seven terms of $\mathsf{C}_4$ at $s_1$, (i) to (vii) | about −21.94, −1.218, +3.831, −0.0839, −0.0108, +4.714, +0.0018; sum in [−14.76984, −14.63545] |
| the same at $s_2$ | about −19.84, −1.148, +3.842, −0.0815, −0.0054, +4.161, +0.00013; sum in [−13.09288, −13.04556] |
| the same at $s_3$ | about −1.4e-5, −4.1e-6, +7.9e-6, −8.8e-7, −0.00633, −0.00053, +0.05580; sum in [0.048701, 0.049149] |
| §2 at $s_1$: $\frac{1}{2} \mathsf{g}^{\mathsf{T}} H_{\mathrm{F}}^{-1} \mathsf{g}$; $\mathsf{C}_{\mathrm{red}}$; $δ_{\mathrm{L}}'$; $Q'$; $\mathsf{A}_1$ | in [0.63094, 0.65012]; [−15.41995, −15.26639]; [0.79597, 0.81051]; [7.25143, 7.42028]; [0.48490, 0.49298] |
| §2 at $s_2$: the same with $δ_{\mathrm{T}}'$ and $\mathsf{A}_2$ | in [0.51964, 0.52649]; [−13.61936, −13.56520]; [−0.56777, −0.56356]; [6.41507, 6.47490]; [0.48529, 0.48853] |
| §2 at $s_3$: the same with $δ_{\mathrm{T}}'$ and $\mathsf{A}_3$ | in [0.041637, 0.045216]; [0.003485, 0.007511]; [0.06795, 0.08148]; [0.06509, 0.07959]; [2.0816, 3.3788] |
| §2, lower bounds of $\det H_{\mathrm{F}}$ over the three brackets | 0.3405, 0.3395, 0.2237 |

| check, floating point | result |
|---|---|
| §2 at $s_3$: $\mathsf{C}_4$, $\mathsf{C}_{\mathrm{red}}$ from the general variance, `explore_equatorial_bifurcation.py`, 1024 nodes, amplitudes 0.04, 0.02, 0.01 | 0.048883, 0.048919, 0.048930; 0.005564, 0.005548, 0.005547 |
| §2: descent below $s_3$, $s_3 - s$ = 0.016, 0.008, 0.004, 0.002: $χ / \sqrt{s_3 - s}$; $ζ$; depth over $(s - s_3)^2$; smallest Hessian eigenvalue modulo rotation at the minimum found | 2.371, 2.456, 2.502, 2.527; 0.0680, 0.0709, 0.0724, 0.0731; −0.2318, −0.2333, −0.2336, −0.2320; +0.0028, +0.0013, +0.0006, +0.0003 |

`numerics/conformal/checks/occupancy_symmetry_breaking_check.py` writes `occupancy_symmetry_breaking_check.log` and runs in about 25 s. The two received floating-point programs for $s_1$, $s_2$ and for general directions are listed with it.

| check | result |
|---|---|
| evaluation of the variance against the general evaluation, five configurations | 13 decimals |
| moments of the strip at $s = 0.27$, $b$ = 0.04, 0.02, 0.01: difference to the series over $b^5$ | $\mathbb{E}\,\hat{u}$: 0.190, 0.094, 0.047; $2\,\mathbb{E}[\hat{u} \ln(1 + x)]$: 1.374, 1.375, 1.378; $\mathbb{E}\,\hat{u}^2$: 0.463, 0.461, 0.461; $\mathbb{E}\,\hat{v}^2$: −1.855, −1.845, −1.843 |
| $\mathsf{Q}_{\mathrm{tilt}}$ and $\mathsf{Q}_{\mathrm{shift}}$ against second differences, four directions each at $(s, ϱ, c)$ = (0.27, 0.44, 0.59) and (0.5, 0.3, 0.35) | within 2.8e-10 |
| the sum of the seven terms against fourth differences, six directions in each displacement at the same two members; values from −0.955 to +0.101 | within 3.6e-6 |
| the same by `check_general_directions.py`, eight directions at the first member | within 4.3e-7 |
| at $s_1$, $s_2$, $s_3$: zero; ratio in the null direction; $\mathsf{C}_4$; correction; $\mathsf{C}_{\mathrm{red}}$; $Q'$; $\mathsf{A}_j$ | 0.119427, −0.3496, −14.7017, 0.6404, −15.3422, 7.3353, 0.4889; 0.123072, −0.1853, −13.0684, 0.5230, −13.5914, 6.4445, 0.4869; 0.360776, 0.0738, 0.04893, 0.04339, 0.00554, 0.0722, 2.552; each inside the enclosure above |
| $\mathsf{C}_4$, $\mathsf{C}_{\mathrm{red}}$ at $s_1$ and $s_2$ from the general variance at amplitude 0.001, `crosscheck_local_quartic.py` | −14.7020, −15.3425; −13.0632, −13.5865 |
| branches from $s_1$, $s_2$, $s_3$ at $\lvert s - s_j \rvert$ = 0.004, 0.002, 0.001: amplitude over $\sqrt{\lvert s - s_j \rvert}$ | 0.4931, 0.4910, 0.4900; 0.4910, 0.4889, 0.4879; 2.5024, 2.5266, 2.5390 |
| the same: ratio $\frac{d}{b}$, $\frac{χ}{b}$, $\frac{b}{χ}$ | −0.3603, −0.3549, −0.3522; −0.1956, −0.1904, −0.1879; 0.0724, 0.0731, 0.0735 |
| the same: $\mathcal{V}_s - \mathcal{E}_{\mathrm{e}}$ against $-\frac{Q'^2}{4 \mathsf{C}_{\mathrm{red}}} (s - s_j)^2$ at 0.001 | +8.71e-7 against +8.77e-7; +7.58e-7 against +7.64e-7; −2.347e-7 against −2.350e-7 |
| the same: gradient in the eight coordinates; negative eigenvalues modulo rotation | at most 1.3e-11; 3, 3, 3; 3, 2, 2; 0, 0, 0, with smallest eigenvalue +0.00061, +0.00029, +0.00015 on the branches from $s_3$ |
| branch from $s_2$: third eigenvalue at $s - s_2$ = 0.002125, 0.002188, 0.002195 | +0.000637, +0.000006, −0.000073 |

The seven terms of §2 are thus compared, in their sum, with fourth differences of the variance by two programs written separately, and at the three degeneracies with evaluations of the general variance that do not use them. The value 0.00554 of $\mathsf{C}_{\mathrm{red}}$ at $s_3$ in this table and the value 0.005547 of the table before differ through the central differences behind $\mathsf{g}$ and $H_{\mathrm{F}}$.

For §3, `frozen/secondary-mixed-tilt/replay.py` ends with `PASS` in 52 s on two processes, with Python 3.13.18 and python-flint 0.9.0, and its output is identical to the recorded `certificate.log`. `floating.py` runs in 1 s and agrees with the recorded `floating.log` to 6 digits in the coefficients and to 9 digits in $\lvert y \rvert / \sqrt{s - s_\star}$. `numerics/conformal/checks/occupancy_secondary_tilt_check.py` writes `occupancy_secondary_tilt_check.log` and runs in about 3 min.

| statement of §3 | ball arithmetic, `replay.py` | mpmath at 50 digits, no enclosure |
|---|---|---|
| integrand on the complex disks; bounds used | modulus below 1.4707; 1000, 3020, 13000 | not covered |
| the seven equations (2) | zero in the box of radius $10^{-32}$ around $s$ = 0.125260406321589819796678…, $(b, t_c, θ, χ)$ = (0.022880362544799784…, 0.720436997296217800…, 0.949044778763801193…, −0.004367966809870071…), $(n_d, n_\ell)$ = (−0.361159571730037518…, 0.042784073260112617…); displacement of the centre below 5.52e-44, Lipschitz constant below 4.73e-5 | at that centre: the four first variations below 5.6e-48 in modulus, the three odd components of the derivative along $\mathbf{n}$ below 6.1e-27, with a step $10^{-14}$ |
| eigenvalues of the even block | in (−0.03009, −0.03006), (−0.01897, −0.01894), (0.13140, 0.13143), (0.40448, 0.40451) | −0.0300767706135, −0.0189543315679, 0.131412067484, 0.404495356614 |
| eigenvalues of the odd block | 0 and (0.02923, 0.02926), (0.27004, 0.27007) | −2.7e-23, 0.0292434654062, 0.270057645196 |
| $\mathsf{C}_4$, $\frac{1}{2} \mathsf{g}^{\mathsf{T}} H_{\mathrm{e}}^{-1} \mathsf{g}$, $\mathsf{C}_{\mathrm{red}}$ in the amplitude $a$ | −2.93258102 ± 1.5e-9, −22.0251925420 ± 3.2e-11, 19.09261152 ± 2.5e-9 | −2.93258102049, −22.025192542, 19.0926115215 |
| the same in $y$, and $Q'(s_\star)$ | −15.08726643 ± 7.1e-9, −113.313134636 ± 2.5e-10, 98.22586821 ± 6.7e-9; −11.4786300157 ± 3.1e-11 | −15.0872664279, −113.313134636, 98.2258682083; −11.4786300157 |
| slope of the eigenvalue; $\mathsf{A}_\star$; $\mathsf{A}_\star ν^{-1}$ | −10.1213812325 ± 1.4e-11; 0.3640468084 ± 4.4e-11; 0.24172250873 ± 8.3e-12 | −10.1213812325; 0.364046808434; 0.241722508728 |
| the curve: residual of (3) along the polynomial | below 1.87e-29 for all $b$ in $[0, 0.024]$; preconditioned displacement below 6.73e-28, contraction factor below 0.1215, tube $10^{-21}$ | at $b$ = 0.000024, 0.0012, 0.006, 0.012, 0.018, 0.024: 5.5e-31, 1.7e-38, 6.8e-39, 1.4e-38, 1.5e-38, 2.5e-38 |
| the curve at $b = 0$ | $s$ = 0.123072290248567, within $10^{-21}$ of the polynomial | the polynomial gives $(p, η)$ = (0.2377420601, 1.1946429354), the minimizer of the family there is (0.2377420604, 1.1946429328) in binary64; $δ_{\mathrm{T}}$ = 1.2e-17; $K$ = −0.185347739 = $-\mathsf{m} / (p \mathsf{L})$ |
| the point against the polynomial | within 5.26e-31 | 5.9e-36 at the centre |
| branch from $s_2$ at $s_\star \mp 10^{-4}$ | not covered | gradient below 3.4e-27; eigenvalues −0.0290268, −0.0187689, +0.00100811, … and −0.0311605, −0.0191042, −0.00101589, …: 2 and 3 negative |
| stationary points with $y$ = 0.002, 0.001, 0.0005, −0.0005 | not covered | $s - s_\star$ = 6.844229325e-5, 1.711356521e-5, 4.27857838e-6, 4.27857838e-6; $\lvert y \rvert / \sqrt{s - s_\star}$ = 0.24175069, 0.24172956, 0.24172427, 0.24172427; $(d, \ell) / y$ from (−0.3613059, 0.0429611) to (−0.3611687, 0.0427952); gradient below 1.6e-29; 2 negative eigenvalues each |
| the same by `floating.py`, binary64 | | $\lvert y \rvert / \sqrt{s - s_\star}$ = 0.241750685, 0.241729543, 0.241724221, 0.241724221; $\mathsf{C}_{\mathrm{red}}$ = 19.09260, 19.09259, 19.09267 and slope −10.121386, −10.121383, −10.121381 at 64, 96, 128 nodes |

The rule of the 50-digit evaluation changes the first variations by 1.3e-50 between the steps $2^{-5}$ and $2^{-6}$, and they agree with central differences of the variance of `occupancy_symmetry_breaking_check.py` to 6.7e-9 at a configuration off the symmetry. The two columns share the centre of the box and the polynomial, and nothing of the evaluation.

## 7. Scope and open items

All statements concern four cone points of weight $\frac{1}{2}$ under $μ_i$ for a non-equatorial orbit, near the minimizers of the equatorial-pair family at its three degeneracies and near the point of §3.

- **Proved:** the expansion to fourth order with its seven terms, the reduction and the count of negative eigenvalues of §2, given the signs of $\mathsf{C}_{\mathrm{red}}$, of $Q'$ and of the eliminated diagonal entries; the analytic continuation, the reduction and the symmetries of §3, given its enclosures.
- **Resting on one program:** the brackets, signs and enclosures of the theorem of §2, one program for each degeneracy, in binary64 interval arithmetic; the enclosures of the theorem of §3, in ball arithmetic, with the bounds of §5 behind them. The constants of §3 agree to 10 digits or more with a floating-point evaluation at 50 digits written separately, which is no second enclosure.
- **Numerical:** §4 and the tabulated checks.

Not addressed, and not pursued:

- The continuation of the six branches of §2 away from the degeneracies, beyond the curve from $s_2$ to $s_\star$ of §3; the extent of the neighbourhoods of the two theorems; whether the eigenvalues other than the one of §3 keep their signs along that curve; and where the four branches born at $s_\star$ and its mirror image lead.
- A second interval arithmetic for the signs of §2.
