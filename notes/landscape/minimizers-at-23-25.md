# The pole–triangle minimum at and near $s=\frac{23}{25}$

Supplement to `report.md` §5. At $s=\sin ι=23/25$ (about 66.93°) the pole–triangle family contains the global minimizer. The class bounds first restrict a minimizer to a set $H$. On this set elimination of the cap point reduces the variance comparison to a sum over the three pairs of band points. Their angular linear terms cancel, and their quadratic corrections add to a square. The positive quadratic remainder and compactness extend the identification to an open interval.

## Result

- At $s=23/25$ the minimizer is unique up to the symmetries. Its parallel lies at about 19.773707° on the side opposite to its pole point. The minimum variance lies between 0.02709429156 and 0.02709429158 (§2.1).
- On an open interval containing $23/25$ the unique minimizing orbit remains a pole–triangle, with a smoothly varying parallel and a positive definite Hessian modulo rotation (§2.3). No explicit width is claimed.
- Two class bounds hold on the explicit interval $[0.91995,0.92005]$ (§2.2). They do not establish global optimality on that entire interval.

## 1. Prerequisites

- `closure.md` §2 for compactness and joint continuity, and `configuration-variations.md` §2 for smoothness at distinct points off the turning latitudes.
- `classification.md` §4: every minimizer is Mercator or a p2 configuration, and one other than Mercator has at most one cone point in each cap.
- `mode-bounds.md` §3 to §7 and §9: the lower bounds of the variance for two, three and four cone points in the band; the lemma on the tail of the cap coefficient; the bound $\frac{s}{1 - s^2}$ of the second derivative of the ordinate.
- `mercator-limit.md` §4 to §6: the finite sums, the lemmas on their second derivatives and the covers by which the bounds are enclosed.
- `pole-triangle-family.md` §2 to §5 for the family, stationarity, location of the parallel and comparison with Mercator, and `kernel-diagonal.md` §7 for the log-sine integral.
- `two-cap-projection.md` §1 to §4 for the independent proof of statement 3 using just four modes.
- `three-band-exterior.md` §1 and §5 and `four-band-exclusion.md` §1 for the exterior comparisons and the interface with the interior estimate.

## 2. Localization, identification and persistence

**Numerical motivation.** Put $E=0.02709429$, the approximate value for the pole–triangle minimum at $s=0.92$. The smallest value of the bounds of `mode-bounds.md` §4 to §6 less $E$, by 14 descents each, with those at $s = 0.866025$ less the minimum 0.02634116 there:

| class | bound | $s = 0.866025$ | $s = 0.92$ |
|---|---|---|---|
| $κ = 4$ | truncation, 4 modes | +0.00985 | +0.00718 |
| | truncation, 12 modes | +0.01261 | +0.00966 |
| $κ = 3$ | projection, 5 modes | −0.00302 | −0.00277 |
| | projection, 20 modes | −0.00021 | −0.00017 |
| | projection, 40 modes | −0.00007 | −0.00004 |
| $κ = 2$ | projection, 12 modes | −0.00010 | +0.00387 |
| | projection, 24 modes | +0.00010 | +0.00405 |

In this search at $s = 0.92$ the bound for $κ = 3$ is smallest at the band points of the minimum, $ξ_j = -0.3677$ with the longitudes 120° apart, and does not exceed $E$ within 0.054 in $ξ_j$ and 0.070 rad in a longitude for 20 modes, and within 0.028 and 0.037 rad for 40 modes, along each band coordinate. The cap has the angular radius 23.07°; with the band points at the minimum and the cap point at the colatitude 1.15°, 4.61°, 9.23°, 18.46°, 22.84°, $\mathcal{V}_s - E$ is 0.00005, 0.0008, 0.0034, 0.015, 0.026. Over 120 configurations with the band coordinates within 0.03 in $ξ_j$ and 0.04 rad in the longitudes and the cap point at random in the cap, the second-smallest eigenvalue of the Hessian in a tangent chart is at least 0.0266.

The bounds of `mercator-limit.md` §4 on the derivatives of $T$ grow with $s$: $\mathsf{a} = 1.276$ and $\mathsf{b} = 33.0$ at $\frac{23}{25}$, against 0.7975 and 3.06 at $\frac{779}{1000}$. The second is replaced by the sharp bound $\frac{s}{1 - s^2}$ of `mode-bounds.md` §9, which is below 5.99 at $\frac{23}{25}$.

Where $2 s^2 ≥ 1$ the sharp bound is the smaller of the two, $\mathsf{b}$ being $\frac{s^2}{1 - s^2}$ times it. At $s = 1$ the second derivative is unbounded and the phase is the wrong coordinate.

*Theorem (localization and local stability at $\frac{23}{25}$).* Let $s = \frac{23}{25}$, $β = \operatorname{artanh} s$ and $E_{\mathrm{ref}} = 0.0270943$.

1. The member of the pole–triangle family with its parallel at $ξ = \frac{3677}{10000}$, latitude 19.7724°, has variance approximately $0.0270942918204876497 < E_{\mathrm{ref}}$; so the minimum over the generalized configurations $\overline{\mathcal{C}}_4$ of `closure.md` §2 satisfies $\min_{\overline{\mathcal{C}}_4} \mathcal{V}_s < E_{\mathrm{ref}}$.
2. Every p2 configuration with four cone points in the closed band has $\mathcal{V}_s ≥ \mathcal{V}^{(4)}_s > E_{\mathrm{ref}} + 2^{-12}$.
3. Every p2 configuration with two cone points in the closed band and one in each cap has $\mathcal{V}_s > E_{\mathrm{ref}} + 2^{-17}$.
4. For three cone points in the closed band and one in the northern cap, label the band points by increasing phase, $U_1 ≤ U_2 ≤ U_3$, and after a rotation let $λ_1 = 0$, $λ_2 = θ$, $λ_3 = ψ$, as in `mode-bounds.md` §5. The projection bound of `mode-bounds.md` §5 with 40 modes exceeds $E_{\mathrm{ref}} + 2^{-14}$ unless all three phases lie in $[-0.5584, -0.1948]$ and $(θ, ψ)$ or $(ψ, θ)$ lies in $(1.9144, 2.2580) \times (4.0252, 4.3688)$.
5. In the coordinates $(t_1, t_2, t_3, λ_2, λ_3, x, y)$, with $λ_1 = 0$ and $x + \mathrm{i} y = e^{β - t_c + \mathrm{i} λ_c}$ for the cap point, $\mathcal{V}_s$ is strictly convex on the box $\lvert t_j - t_0 \rvert ≤ 0.002$, $\lvert λ_2 - \frac{2π}{3} \rvert, \lvert λ_3 - \frac{4π}{3} \rvert ≤ 0.002$, $\lvert x \rvert, \lvert y \rvert ≤ 0.02$, where $\tanh t_0 = -s\,\frac{3677}{10000}$. The pole–triangle family has a stationary member in the box; it is the only stationary point of $\mathcal{V}_s$ in the box and a nondegenerate strict local minimum modulo rotation.

So every minimizer of $\mathcal{V}_s$ at $s = \frac{23}{25}$ has three cone points in the closed band and the fourth in a cap, and, up to the reflection in the equator, it lies in the set $H$ that statement 4 leaves. Statements 2 and 4 follow from the stronger bounds in §2.2. Statement 3 follows independently from `two-cap-projection.md` §1, which gives the stronger lower bound $0.029$. For the cover of `identity_two_cap_920.py` and the remaining enclosures see §3 and §4.

*Proof.* A minimizer exists and is a p2 configuration or Mercator, $A_{\mathrm{M}}$ (`classification.md` §4), and $\mathcal{V}_{23/25}(A_{\mathrm{M}}) > 0.1004 > E_{\mathrm{ref}}$; by statement 1 its variance is below $E_{\mathrm{ref}}$, so statements 2 and 3 and the theorem of `classification.md` §4 on two cone points in one cap leave the class of three band points, and statement 4 leaves $H$. For statement 5: the variance of the family at $ξ$ = 0.3660, 0.3677, 0.3694 is enclosed as 0.0270955869, 0.0270942918, 0.0270955176, and the three members lie on a segment of the box, $t$ changing by less than 0.0018 between them; so the family has a stationary member on the segment, which is a stationary point of $\mathcal{V}_s$ by `pole-triangle-family.md` §3, and a strictly convex function has at most one. ∎

The half-width 0.002 in statement 5 does not cover $H$. The next theorem compares values on all of $H$. It needs only statements 2 to 4 and gives its own comparison with Mercator.

### 2.1 The global minimum

**Theorem (computer-assisted).** Let $s=\frac{23}{25}$. The minimizers of $\mathcal{V}_s$ over generalized configurations are the members of the symmetry orbit of $\triangle(t_\ast)$, in the notation of `pole-triangle-family.md` §2. Here
$$
 0.352178477751430<t_\ast<0.352178477751432,\qquad
 0.02709429156<\min_{\mathcal{C}_\triangle}\mathcal{V}_s<0.02709429158.
$$
One cone point is at a pole. The other three are on the opposite side of the equator, on the parallel of absolute latitude approximately $19.77370687^\circ$, at successive longitude differences of $120^\circ$. Both choices of pole, all rotations about the axis and all orders of the points are included. In particular the infimum over p2 configurations is attained, and these are all the configurations attaining it.

The proof takes the northern pole for the cap point. The signed ordinate of the parallel is then $t_\circ=-t_\ast$. The proof gives a quantitative estimate inside the remaining region, with a right side vanishing only at the indicated configuration.

**Elimination of the cap point.**

Let $U$ be uniform on $[-π/2,π/2]$, $T=\operatorname{artanh}(s\sin U)$ and $β=\operatorname{artanh}s$. For the three band points write $t_j=T(U_j)$, $λ_j$ for their longitudes, and $b$ for these band data modulo a common rotation. Take the closure of $H$ from statement 4 of §2. The three phases belong to $[-0.5584,-0.1948]$. Keep the point of least phase as the first point as in statement 4, rotate it to longitude zero, and order the other two by longitude. Then the next two lie in
$$
 [1.9144,2.2580]\quad\text{and}\quad[4.0252,4.3688].
$$
The boundaries are included and the phases may come in any order. Write $α=2π/3$ and $λ_4=λ_1+2π$ for the cyclic convention on the three band points. For $j=1,2,3$, put
$$
 x_j=t_j-t_\circ,\qquad δ_j=λ_{j+1}-λ_j-α,\qquad
 d=\frac{37}{200},\quad e=\frac{361}{1000}.
$$
Then $|x_j|≤ d$, $|δ_j|≤ e$ and $\sum_j δ_j=0$. The bounds use all three gaps, including the difference of the two free longitudes. The checker verifies them for the whole bracket of $t_\circ$ and checks that the equilateral parallel lies in $H$.

Put $q_t=|T-t|$, $h(T)=-\ln\cosh T-T/4$, $c_n(t)=\mathbb{E}\exp[-n(q_t+β-T)]$, $c=c_1$, and
$$
 a_n(b)=\sum_{j=1}^3 c_n(t_j)e^{\mathrm{i}nλ_j},\qquad
 g_n=\mathbb{E}e^{-2n(β-T)}.
$$
As in `mode-bounds.md` §5 the cap coordinate is $\mathsf{Z}=e^{β-t_c+\mathrm{i}λ_c}$, zero at the pole. Its range lies in the closed unit disk. Since its variable zonal term is $-T/4$ throughout, the Fourier expansion of `mode-bounds.md` §5 gives
$$
 \mathcal{V}_s(b,\mathsf{Z})-\mathcal{V}_s(b,0)
 =\sum_{n≥1}\frac{2\operatorname{Re}(\bar{\mathsf{Z}}^{\,n}a_n(b))+g_n|\mathsf{Z}|^{2n}}{8n^2}.
$$
With $t_{\max}=T(-0.1948)$ and $ρ=e^{t_{\max}-β}$, $q_t+β-T≥β-t$ and hence $|a_n(b)|≤3ρ^n$. Retain the first mode and discard the nonnegative self terms of modes $n≥2$. Bound the remaining cross terms using $|\mathsf{Z}|^n≤|\mathsf{Z}|^2$ and $n^{-2}≤1/4$. Thus
$$
 8(\mathcal{V}_s(b,\mathsf{Z})-\mathcal{V}_s(b,0))
 ≥ 2\operatorname{Re}(\bar{\mathsf{Z}}a_1(b))+
 \left(g_1-\frac{3ρ^2}{2(1-ρ)}\right)|\mathsf{Z}|^2 .
$$
Here $g_1=e^{-2β}(2/\sqrt{1-s^2}-1)$ by integrating $e^{2T}=2/(1-s\sin U)-1$ (use symmetry and the tangent substitution). The coefficient in parentheses exceeds $0.1183>1/9$ by ball arithmetic. Completing the square gives
$$
 \mathcal{V}_s(b,\mathsf{Z})≥ W(b)
 :=\mathcal{V}_s(b,0)-\frac{9}{8}|a_1(b)|^2 .                 \tag{1}
$$
Equality holds precisely when $\mathsf{Z}=0$ and $a_1(b)=0$. Both hold at every equilateral parallel with a pole point.

**A support inequality for one pair.**

Define a single-point contribution and a pair contribution by
$$
 \begin{aligned}
 A(t)&=\frac{\operatorname{Var}q_t}{16}
       +\frac{\operatorname{Cov}(h,q_t)}{2}
       +\frac{1}{8}\mathbb{E}\operatorname{Li}_2(e^{-2q_t})
       -\frac{9}{8}c(t)^2,\\
 B(t,u,θ)&=\frac{\operatorname{Cov}(q_t,q_u)}{8}
       +\frac{1}{4}\mathbb{E}\operatorname{Re}
                 \operatorname{Li}_2(e^{-q_t-q_u+\mathrm{i}θ})
       -\frac{9}{4}c(t)c(u)\cos θ,\\
 P(t,u,θ)&=\frac{A(t)+A(u)}{2}+B(t,u,θ).
 \end{aligned}                                                \tag{2}
$$
Expansion of the variance of $h+\sum_j q_{t_j}/4$, the pairwise dilogarithms and the square in (1) yields the exact identity
$$
 W(b)=\operatorname{Var}h+\sum_{j=1}^3P(t_j,t_{j+1},α+δ_j),
 \qquad t_4=t_1.
$$
Let $F(t)=F_s(-t)$ be the variance on the equilateral parallel of ordinate $t$ with the north pole. Then $F(t)=\operatorname{Var}h+3P(t,t,α)$. The checker brackets a zero $t_\circ$ of $F'$ by opposite signs. At this point $P_t=P_u=0$ by symmetry. Put $P_0=P(t_\circ,t_\circ,α)$ and $L=P_θ(t_\circ,t_\circ,α)$.

**Lemma (computer-assisted pair inequality).** For $|x|,|y|≤ d$, $|a|≤ e$, set $r=\max(|x|/d,|y|/d,|a|/e)$. Then
$$
 \begin{aligned}
 &P(t_\circ+x,t_\circ+y,α+a)-P_0-La\\
 &\hspace{8mm}≥ \frac{3}{40}\left(\frac{x^2+y^2}{4}+xy\right)
                       +10^{-5}r^2.                         \tag{3}
 \end{aligned}
$$

There are two proofs. The first bounds a power series. Section 3.7 gives a second proof using only second derivatives, with the squared Euclidean length in normalized coordinates in place of $r^2$.

**Proof.** Subtract the displayed quadratic with coefficient $3/40$, the constant and the linear term. Call the resulting function $R$. For each ordering of the ordinates, its expansion starts in degree two. In particular the quadratic subtracted from one pair may have either sign. The choice is useful because its cyclic sum is a positive multiple of a square.

Choose $x≤ y$ by symmetry. Section 3.4 gives the analytic continuation from this ordering, including the moving endpoints of the integrals. On a ray $(x,y,a)=r(dX,dY,eZ)$, $\max(|X|,|Y|,|Z|)=1$, the continued higher-order terms come from a function bounded by 1000 for complex $|r|≤9/4$. Cauchy's estimate therefore bounds the tail starting at degree 31, after division by $r^2$ for real $0<r≤1$, by
$$
 \frac{1000}{(9/4)^{30}(9/4-1)}<2.18\times10^{-8}.
$$
The program encloses the coefficients through degree 30 in ball arithmetic. The sum of absolute normalized coefficients in degrees 7 through 30 is below $2.13\times10^{-6}$. For degrees 2 through 6, divide by $r^2$ and restrict to each of the six faces of the direction cube. The resulting polynomials depend on $r$ and the two free face coordinates. Their Bernstein coefficients on 34 closed boxes bound them below, after both tail allowances, by more than $8.60\times10^{-5}$. The proof needs only $10^{-5}$. These faces cover the ordered directions as well as the diagonal. At $r=0$ the asserted inequality is equality. Sections 3.1 to 3.6 give the coefficient formulas, arithmetic and subdivisions. ∎

**Equality and global identification.**

Let $R_j$ be the radius in (3) for $(x_j,x_{j+1},δ_j)$, with cyclic indices. The three linear terms cancel. The quadratic terms add according to
$$
 \sum_{j=1}^3\left(\frac{x_j^2+x_{j+1}^2}{4}+x_jx_{j+1}\right)
       =\frac{1}{2}(x_1+x_2+x_3)^2 .
$$
Consequently throughout $H$,
$$
 \mathcal{V}_s(b,\mathsf{Z})\ ≥\ W(b)\ ≥\
 F(t_\circ)+\frac{3}{80}(x_1+x_2+x_3)^2+10^{-5}\sum_{j=1}^3 R_j^2.       \tag{4}
$$
Equality with $F(t_\circ)$ forces every $x_j$ and $δ_j$ to vanish and then forces $\mathsf{Z}=0$ by (1). Conversely these conditions attain equality. This proves uniqueness of the minimizer on $H$ modulo the symmetries. It also proves uniqueness of the zero of $F^\prime$ in the bracket. Indeed, the proof works with any zero in the bracket, so two distinct zeros there would each give a strictly smaller value than the other.

**Proof of the theorem.** The stationary parallel gives $F(t_\circ)<0.0270943=E_{\mathrm{ref}}$ by the verified enclosure in §3.2. Mercator exceeds this reference already by the first term of its series, $\frac{1}{2}(s/(1+\sqrt{1-s^2}))^4$. By compactness and the classification in `classification.md` §4, a minimizer must therefore be a p2 configuration with at most one point in each cap. Statements 2 and 3 of the theorem of §2 exclude four and two points in the closed band. Statement 4 excludes every remaining configuration outside $H$ after reflection and relabelling. Equation (4) identifies every minimizer inside it. Reflection gives the south-pole convention of the theorem. Since the resulting configurations are in the family and are p2 configurations, the global minimum equals both $\min_{\mathcal{C}_\triangle}\mathcal{V}_s$ and $\min_{\mathcal{C}_4}\mathcal{V}_s$. ∎

### 2.2 Bounds for two classes on a specified interval

Set $D=2^{30}$ and $I_{920}=[18399/20000,18401/20000]$. The covers of `four-band-exclusion.md` §1 and `three-band-exterior.md` §1 give the following lower bounds, with $H$ kept fixed in phases and longitudes.

| class and quantity | $s=23/25$ | all $s\in I_{920}$ |
|---|---:|---:|
| Four band points, $\mathcal{V}_s^{(4)}$ | $31451597/D$ | $30503258/D$ |
| Three band points outside $H$, $\mathcal{L}^{\mathrm{P}}_{s,3,40}$ | $29174399/D$ | $29174242/D$ |

The middle column gives statements 2 and 4 at $23/25$. The right column records additional bounds from the same programs. Using this route on all of $I_{920}$ would also require uniform comparisons for two band points with one point in each cap and for configurations inside $H$, with a suitable reference value.

### 2.3 Persistence of the global minimum

**Theorem.** There is an open interval $J_\triangle\subset(0,1)$ containing $23/25$ and a smooth function $t_\triangle$ on it, with
$$
 t_\triangle(23/25)=t_\ast,\qquad
 0<t_\triangle(s)<\operatorname{artanh}s ,
$$
such that for every $s\in J_\triangle$ all minimizers over $\overline{\mathcal{C}}_4$ are the images of $\triangle(t_\triangle(s))$ by axial rotations, reflection in the equator and permutations. The Hessian is positive definite modulo rotation. In particular
$$
 \min_{\overline{\mathcal{C}}_4}\mathcal{V}_s
 =\min_{\mathcal{C}_4}\mathcal{V}_s
 =\min_{\mathcal{C}_\triangle}\mathcal{V}_s
 =F_s(t_\triangle(s))
$$
is smooth there. One may take $J_\triangle$ maximal for these properties. Its width is not estimated.

*Proof.* **Quadratic growth at $23/25$.** Work first with the north pole as in §2.1. Before completing the square in (1), the coefficient of $|\mathsf{Z}|^2$ exceeds $0.1183$. Retain the surplus over $1/9$. Then
$$
 8\big(\mathcal{V}_s(b,\mathsf{Z})-W(b)\big)
 \ ≥\ \frac{1}{9}|\mathsf{Z}+9a_1(b)|^2+
          \left(0.1183-\frac{1}{9}\right)|\mathsf{Z}|^2 .
$$
Fix the longitude of the first labelled band point at zero. The proof of (4) allows the phases in any order once the longitudes are in cyclic order near $0,2π/3,4π/3$. Thus it holds on a full neighbourhood in this slice, even though the three phases agree at the minimum. With $d,e,R_j$ as in §2.1,
$$
 \begin{aligned}
 \mathcal{V}_s(b,\mathsf{Z})-F(t_\circ)
 &≥ \frac{0.1183-1/9}{8}|\mathsf{Z}|^2
       +\frac{10^{-5}}{3}\sum_{j=1}^3
         \left(\frac{2x_j^2}{d^2}+\frac{δ_j^2}{e^2}\right).
 \end{aligned}                                                     \tag{4a}
$$
Indeed each $R_j^2$ dominates the mean of the three squared normalized displacements defining it. The three gap errors sum to zero. In particular $δ_1=λ_2-2π/3$ and $δ_3=4π/3-λ_3$ determine both free longitude displacements. The real and imaginary parts of $\mathsf{Z}$ are smooth coordinates at the north pole. Thus the right side is positive definite in the seven free coordinates. Smoothness follows from `configuration-variations.md` §2 since the four points are distinct and off the turning latitudes. Taylor's formula on each line now gives a positive definite Hessian on the slice. Reflection gives the same result in the south-pole convention. Together with §2.1 this supplies the two hypotheses of the continuation argument below. Neither the small Hessian box of statement 5 nor the interval column of §2.2 is needed.

**Continuation at a regular minimum.** Suppose at some $σ\in(0,1)$ that the full set of minimizers is the symmetry orbit of $\triangle(τ)$ and that its Hessian is positive definite modulo rotation. By `pole-triangle-family.md` §4, $0<τ<\operatorname{artanh}σ$. Keep the labels fixed and use the south-pole convention. Fix $λ_1=0$ at the first point on the parallel. The other coordinates are the three ordinates, the other two longitudes and the real and imaginary parts of $e^{t_c+\mathrm{i}λ_c}$ at the south pole, extended by zero there. Every nearby ordered configuration has a unique rotation into this slice. The action of rotation is free here because the first labelled point is off the axis. The variance is jointly smooth in $s$ and these coordinates by `configuration-variations.md` §2.

The curve $t\mapsto\triangle(t)$ lies in the slice and has nonzero velocity. Consequently $F_σ'(τ)=0$ and $F_σ''(τ)>0$. The implicit function theorem applied to $F_s'(t)=0$ gives a smooth ordinate near $τ$. By `pole-triangle-family.md` §3 the resulting member is stationary in all directions. By continuity of the Hessian, choose a convex coordinate ball about the original member and an interval about $σ$ on which the slice Hessian stays positive definite throughout the ball. Shrink the interval again so the continued member stays inside the ball. Strict convexity makes it the only stationary point there.

**Exclusion of distant competitors.** Let $N$ be the union of the images of that open ball under the stated symmetries. It is open in $\overline{\mathcal{C}}_4$ because the missing rotation coordinate is restored by taking all rotations. It contains the whole minimizing orbit at $σ$. Its complement is compact and, by uniqueness at $σ$, has a positive minimum gap above $F_σ(τ)$. By joint continuity on the compact configuration space (`closure.md` §2), the variance converges uniformly to $\mathcal{V}_σ$ as $s\to σ$. The continued member also has value tending to $F_σ(τ)$. Hence every global minimizer for sufficiently close $s$ lies in $N$. Existence follows from compactness. Move any such minimizer into the ball, where it must be the stationary member just found. All its symmetry images attain the same value.

The set of parameters in $(0,1)$ with a unique global minimizing orbit represented by a pole–triangle and a positive definite slice Hessian is therefore open. Take its connected component containing $23/25$. The local ordinates agree on overlaps because the south-pole representative of an orbit has only one parallel latitude. They give $t_\triangle$ on this component, and the formula for the minimum proves its smoothness. ∎

**What can end the interval?** At either endpoint $σ$ of $J_\triangle$ lying in $(0,1)$ a pole–triangle configuration still minimizes globally. At least one of the following occurs.

- There is a second minimizing orbit.
- The Hessian at a limiting pole–triangle minimum has a zero direction in addition to rotation.

Indeed, take $s$ tending to $σ$ within the interval. The ordinates lie between zero and $\operatorname{artanh}s$, so a subsequence has a finite limit. Joint continuity passes the minimizing inequality against every fixed generalized configuration to the limit. By `pole-triangle-family.md` §4 the limiting parallel is strictly inside the band and above the equator. If its orbit were unique and its slice Hessian nonsingular, the latter would be positive definite at a minimum. The continuation argument would then extend the component past its endpoint. By `pole-triangle-family.md` §5 every member has larger variance than Mercator for $0<s≤391/500$. Thus the left endpoint is at least $391/500$. Equality would give a minimizing member there by the limit argument, so the inequality is strict. This alternative does not locate a transition or identify a competing family.

## 3. Evaluation

The programs of this section are in `formalization/minimizer-identity-920/`. The commands are in `formalization/README.md`. The interior comparison has separate replay instructions in §3.1 and §3.7.

- **Statement 1,** `identity_reference_920.py`: Arb at 128 bits with its rigorous integrator on the two pieces of the phase. For three band points on one parallel, 120° apart, and the fourth at a pole, $\mathcal{V} = \operatorname{Var} f + \frac{1}{8}\,\mathbb{E}\,\mathrm{Li_2}(r^6)$ with $f = \frac{3}{4} \lvert T - t \rvert + \frac{1}{4} T - \ln\cosh T$ and $r = e^{-\lvert T - t \rvert}$: the nine ordered pairs of band points give $3\,[\mathrm{Li_2}(r^2) + \mathrm{Li_2}(r^2 e^{2π\mathrm{i}/3}) + \mathrm{Li_2}(r^2 e^{-2π\mathrm{i}/3})] = \mathrm{Li_2}(r^6)$.
- **The neighbours for statement 5,** `identity_reference_neighbours_920.py`: the same evaluation at $ξ$ = 0.3660 and 0.3694, from the text of the program for statement 1 with two replacements, and the comparison of the three enclosures.
- **Evaluations by drivers, for statements 2, 3 and 4.** These are drivers on the programs of `formalization/attainment-gap/` for `mercator-limit.md` §6, §4 and §5, at the one anchor $s = \frac{23}{25}$ with the slab width 0, so that no bound in $s$ enters, and with $E_{\mathrm{ref}}$ in the place of $\mathcal{V}_s(A_{\mathrm{M}})$ in the table of the anchor. `identity_four_band_920.py` runs `crosscheck_four_band_077.py` and `.cpp` unchanged, whose tables are closed forms and integrals enclosed by Arb. `identity_two_cap_920.py` runs `check_two_cap_077.py` on a copy of `two_cap_077_cover.cpp` with one replacement, and `identity_three_band_920.py` runs `check_three_band_077.py` on a copy of `three_band_077_cover.cpp` with eight: 40 modes, the margin $2^{-14}$, the loss 119 in a band phase, the factor 1.28 below, and the hole. Each replacement is required to occur a stated number of times.
- **The constants of the second derivatives,** by the steps of the lemmas of `mercator-limit.md` §4 to §6 with $\mathsf{a} = \frac{1}{2\sqrt{1 - s^2}} < 1.27578$ and the bound $\frac{s}{1 - s^2} < 5.98959$ of §2 for $\mathsf{b}$, enclosed by the drivers: 30.3442 for four band points, used as 30.4; 115.493 for two band points and 40 modes, below the 120 of the program; 118.518 for three band points and 40 modes, used as 119.
- **The error terms of the tables at this $s$.** The integral of $e^{-2n(t_i - T)}$ over a cell of the phase is taken by Simpson's rule on the linear interpolant of $T$. On the interpolant the integrand is $e^{c (U - U_i)}$ with $\lvert c \rvert ≤ 2n\mathsf{a}$, so the error of the rule is at most $\frac{(2 n δ \mathsf{a})^4}{2880}$ of the measure of the cell; the programs of `formalization/attainment-gap/` have $\mathsf{a} ≤ 1$ in this term, and the replacement puts 1.28. For the interpolation, $\lvert T - T_{\mathrm{lin}} \rvert ≤ \frac{δ^2}{8} \sup \lvert \partial_U^2 T \rvert$, both integrands are at most 1, and $\lvert e^x - e^y \rvert ≤ \lvert x - y \rvert$ for $x, y ≤ 0$, so the change is at most $\frac{n δ^2}{4} \sup \lvert \partial_U^2 T \rvert ≤ 2 n δ^2$ once the supremum is below 8; no bound of the first derivative enters. For the zonal part, $\lvert \operatorname{Var} f - \operatorname{Var} f_{\mathrm{lin}} \rvert ≤ \lVert f - f_{\mathrm{lin}} \rVert_∞ (\operatorname{sd} f + \operatorname{sd} f_{\mathrm{lin}}) ≤ \frac{F_2 δ^2}{8}\,L$ with $\lvert f'' \rvert ≤ F_2$ on a smooth piece and $L$ the length of the range of $f$: with $F_2 = (1 + s)\,\frac{s}{1 - s^2} + \mathsf{a}^2 < 13.13$ and $L = 2β + \ln\cosh β < 4.12$ for three band points this is below $6.8\,δ^2$, and for two band points it is smaller; the tables deduct $16 δ^2$.
- **Geometry of the scan of `identity_three_band_920.py`.** Its exact phase limits are nodes 660 and 897 of 2048. Its open angular rectangles use nodes $(39,46)\times(82,89)$ of 128 and the transpose. These limits are printed to four decimals. The upper limit $46π/64>2.2580$ and lower limit $82π/64<4.0252$ extend beyond the decimal rectangle of statement 4. This restricted scan also sorts vertex indices, which can change the reference point at a corner. Its run is kept as a comparison. The proof of statement 4 uses the labelled scan in `three-band-exterior.md` §3, whose smaller exception lies strictly inside the stated one.
- **Statement 5,** `identity_local_920.py` with `identity_hessian3.py`: Arb at 88 bits, 4096 panels of the phase. `hessian3` follows `hessian()` of `formalization/attainment-gap/check.py` for three band points and a point at the pole: the same terms of a band point and of a pair; no cap term, the point at the pole having $r = 0$; and the zonal function $f = \frac{1}{4} \sum_j \lvert T - t_j \rvert - \frac{1}{4} T - \ln\cosh T$, whose linear term enters the second variation only through the mean of $f$ and its value at a band point, the first variation $-\frac{1}{4} \operatorname{sgn}(T - t_j)$ being unchanged. For the cap coefficient $\mathsf{Z} = x + \mathrm{i} y$, $\mathcal{V}(b, \mathsf{Z}) = \mathcal{V}(b, 0) + \sum_n [2 \operatorname{Re}(\bar{\mathsf{Z}}^n a_n) + g_n \lvert \mathsf{Z} \rvert^{2n}] / (8 n^2)$ with $a_n = \sum_j e^{\mathrm{i} n λ_j} c_n(t_j)$, $c_n(t) = \mathbb{E}[e^{-n \lvert T - t \rvert} e^{-n(β - T)}]$ and $g_n = \mathbb{E}\,e^{-2n(β - T)}$; the program keeps $a_n$ for $n ≤ 10$ and $g_1$, leaves out the convex terms $g_n \lvert \mathsf{Z} \rvert^{2n}$, $n ≥ 2$, and adds the radius $\frac{9}{4} ρ^{11} / (1 - ρ)$ to every entry, $ρ = e^{-(β - t_{\max})}$. The lemma after this list gives the bounds of $c_n$, $c_n'$, $c_n''$ behind that radius; the program requires $p < \frac{1}{2}$ on every box. Positivity: with $H_c$ the matrix of the midpoints and $ϱ$ the largest row sum of the radii, every symmetric matrix of the enclosure is $H_c + E$ with $\lVert E \rVert ≤ ϱ$; $Q^{\mathsf{T}} (H_c - ϱ) Q$, with $Q$ the binary64 eigenvectors of $H_c$, is strictly diagonally dominant with a positive diagonal in ball arithmetic, so $H_c - ϱ$ is positive definite.

The formulas of the lemma on the tail of the cap coefficient (`mode-bounds.md` §7) are those by which the program evaluates $c_n$, $c_n'$, $c_n''$ for $n ≤ 10$. The mode $n$ contributes $\frac{1}{4 n^2} \operatorname{Re}(\bar{\mathsf{Z}}^n a_n)$ to the variance. With $\lvert \mathsf{Z} \rvert ≤ 1$, three band points, $p ≤ \frac{1}{2}$ and $ρ$ taken at the largest ordinate of the box, the moduli of its second derivatives are at most:

| entry | modulus at most | at most |
|---|---|---|
| $t_j t_j$ | $\frac{1}{4 n^2} \lvert c_n'' \rvert$ | $\frac{n^2 + n}{4 n^2} ρ^n ≤ \frac{1}{2} ρ^n$ |
| $t_j λ_j$ | $\frac{1}{4 n^2}\,n \lvert c_n' \rvert$ | $\frac{1}{4} ρ^n$ |
| $λ_j λ_j$ | $\frac{1}{4 n^2}\,n^2 c_n$ | $\frac{1}{4} ρ^n$ |
| $t_j$ with $x$ or $y$ | $\frac{1}{4 n^2}\,n \lvert c_n' \rvert$ | $\frac{1}{4} ρ^n$ |
| $λ_j$ with $x$ or $y$ | $\frac{1}{4 n^2}\,n^2 c_n$ | $\frac{1}{4} ρ^n$ |
| $xx$, $yy$, $xy$ | $\frac{1}{4 n^2}\,n(n - 1) \sum_j c_n(t_j)$ | $\frac{3}{4} ρ^n$ |

Entries that couple two different band points vanish. Every entry is at most $\frac{3}{4} ρ^n$, a third of the $\frac{9}{4} ρ^n$ of the program, and $\sum_{n > 10} ρ^n = \frac{ρ^{11}}{1 - ρ}$; the bounds are summable, so the series of the modes is differentiated twice term by term. On the box of §2, $t_{\max} = t_0 + 0.002$ gives $ρ < 0.144$ and the radius $1.4 \times 10^{-9}$.

For the table of the smallest values, `numerics/minimizer_identity/anchor/anchor_bounds.py` minimizes the bounds of `mode-bounds.md` §4 to §6, in the forms of `numerics/conformal/checks/occupancy_gap_two_band_check.py`, `occupancy_gap_three_band_check.py` and `occupancy_gap_four_band_check.py`, by 14 Nelder–Mead descents each.

**A second check of statement 4.** The driver `labelled_three_band_920.py` uses the phase mesh and tables of `identity_three_band_920.py` with a final angular mesh of 256 nodes. It retains the three labels at each restricted vertex, sorting only the two indices of a symmetric pair lookup. The unrestricted bound can still sort all three indices, since it minimizes over the whole angular torus. Use phase nodes 660 through 897 of 2048 and the open rectangles $(79,91)\times(165,177)$ in units of $2π/256$ and the transpose. The driver checks strict containment in the decimal limits. As in `three-band-exterior.md` §3 the diagonal of constant angle difference charges one interpolation loss per pair in the restricted scan. The full scan retains its larger loss.

For this check the value 119 is justified directly for the projected sum. Use the notation of `three-band-exterior.md` §2, with $v=1.28$, $b=6$ and $W=4.2$ (`mode-bounds.md` §9). The slope vanishes at $π/2$. Within $(12n)^{-1/2}$ of that endpoint, Taylor's inequality gives $β-T≤ 1/(4n)$. Hence
$$
 g≥\frac{e^{-1/2}}{π\sqrt{12n}},\qquad
 k_l≤ g^{-1/2}≤4.3n^{1/4}.
$$
The second inequality uses Cauchy–Schwarz and $\|r_l\|_2≤1$. Thus at the corner $|Π r_l(u)|≤\max(1,k_l)≤4.3n^{1/4}$. In the regular terms of the second derivative use $\|S\|_2≤3$ and $\|Π r_j\|_2,\|Π(σ r_j)\|_2≤1$. The squared first derivative of the column costs $v^2/4$, and the regular second derivative paired with the sum costs $3v^2/4+3b/(4n)$. Pairing its delta with $S$ gives the last term below. The upper bound including the zonal term is
$$
 \frac{v^2}{8}+\frac{Wb}{4}+\frac{Wv}{π}
 +\sum_{n=1}^{40}\left(v^2+\frac{3b}{4n}
     +\frac{3v\cdot4.3n^{1/4}}{2π n}\right)<110.481<119 .
$$
This bound does not require the local $k_l$ tables of the other proof.

### 3.1 Replay of the interior comparison

The program encloses the parallel and proves (1) and (3) for the full widths used in §2.1. It runs independently of the exterior covers.

From the root of the archive, with assertions enabled, run

```sh
cd formalization/minimizer-identity-920/interior
sha256sum -c SHA256SUMS.txt
uv run --locked python check_pole_triangle_920.py
OPENBLAS_NUM_THREADS=1 uv run --locked python diagnostic_pole_triangle_920.py
```

The recorded runs of `interior/` used Python 3.13.18 and FLINT 3.6.0 on Linux x86-64, in the archive’s locked environment, which the commands use. Each program must exit with status zero and print PASS. The corresponding .log files contain the results. Platform strings, times and last digits may vary. The proof uses Arb and Acb at 144 bits, with series capacity 34. All rational constants used in the proof are constructed by integer arithmetic with balls or by decimal parsing. The floating tolerances requested of the quadrature routine regulate its effort. The returned balls supply the enclosures.

### 3.2 Locating the stationary parallel

Use the northern pole convention throughout. For an interior ordinate $t$ put
$$
 X=s\sin U,\quad y=\tanh t,\quad ω=\arcsin(y/s),\quad
 ε=\operatorname{sgn}(t-T),\quad m(t)=\mathbb{E}q_t .
$$
Write $\mathbb{E}[g\,;\,B]=\mathbb{E}(g\mathbf{1}_B)$. The density of $T$ and derivatives of $m$ are
$$
 D(t)=s^2-(1-s^2)\sinh^2 t,\quad
 p(t)=\frac{1}{π\cosh t\sqrt{D(t)}},\qquad
 m'=\frac{2ω}{π},\quad m''=2p.
$$
Indeed $ω'=π p$. Write $p_<=(1+m')/2$ and $p_>=(1-m')/2$. Splitting at $U=ω$ in **moment** gives
$$
 \begin{aligned}
 m&=tm'-2\mathbb{E}[T\,;\,T<t],\\
 \operatorname{Cov}(h,ε)&=2\mathbb{E}[h\,;\,T<t]-(1+m')\mathbb{E}h,\\
 c&=c_<+c_>,\qquad c_<=\mathbb{E}[e^{2T-β-t}\,;\,T<t],\qquad
 c_>=e^{t-β}p_>,\\
 c'&=c_>-c_<,\qquad c''=c-2p e^{t-β}.
 \end{aligned}
$$
Here and below $h$ under the expectation means $h(T)$. In **integrate**, acb.integral integrates in $U$ and the result is divided by $π$. Logarithms respect its analytic flag. The two logarithms in **track** give $T$ without choosing a branch of a quotient.

For the parallel only modes divisible by three remain. With $J_k=\mathbb{E}[ε\ln(1-e^{-2kq_t})]$,
$$
 \begin{aligned}
 F(t)&=\operatorname{Var}(h+3q_t/4)+\frac{1}{8}\mathbb{E}\operatorname{Li}_2(e^{-6q_t}),\\
 F'(t)&=\frac{9}{8}(t-mm')+\frac{3}{2}\operatorname{Cov}(h,ε)+\frac{3}{4}J_3 .
 \end{aligned}
$$
The derivative uses $\mathbb{E}q_t^2=\mathbb{E}T^2+t^2$ and the locally integrable logarithmic derivative of the dilogarithm. On an interior compact interval, the singular part within distance $η$ of $t$ has integral $O(η(1+|\ln η|))$ uniformly. Integrating the derivative first in $t$ and then using continuity justifies the formula.

**parallel_derivative** avoids integrating the singular logarithm. Since $1-e^{-2q_t}=2|X-y|/((1+ε y)(1-ε X))$,
$$
 \begin{aligned}
 J_1={}&m'\ln s+\frac{4}{π}\int_0^ω\ln(2\cos u)\,du
       -p_<\ln(1+y)+p_>\ln(1-y)\\
     &-\mathbb{E}[\ln(1-X)\,;\,T<t]+\mathbb{E}[\ln(1+X)\,;\,T>t],\\
 J_3={}&J_1+\mathbb{E}[ε\ln(1+e^{-2q_t}+e^{-4q_t})].
 \end{aligned}
$$
For the first line set $v=π/2-U$, $θ=π/2-ω$. The cosine series of $\ln(2|\cos v-\cos θ|)$ in `kernel-diagonal.md` §7 integrates against the sign to $2\sum_{n≥1}\sin(2nθ)/(π n^2)$. Its derivative in $ω$ is $4\ln(2\cos ω)/π$ and it vanishes at zero. This also gives the formula for negative $ω$.

**analytic_data** evaluates $F'$ at $t_b\pm η$, where $t_b=-352178477751431/10^{15}$ and $η=10^{-15}$. At the lower endpoint the result is $(-1.16129463\pm0.00000000327)10^{-15}$ and at the upper endpoint $(4.5507241\pm0.0000000297)10^{-16}$. Choose any zero $t_\circ$ strictly between the endpoints. The program carries the whole bracket as a ball. Every comparison that follows holds for such a zero. The program also checks the phase and angular inclusions, the Mercator first term $>0.0954$, and the cap coefficient in (1) before completion of the square, $>0.1183$.

**parallel_value** evaluates $F(t_b)$ directly. On each side of the split write $q=6ε(t_b-T)$. For analytic integration it requires $\operatorname{Re}q>0$, so that $e^{-q}$ is in the open unit disk. Failure of this test returns a nonfinite ball to request subdivision or a real bound. On real subintervals $q≥0$ by the split. Monotonicity in $q$ gives an enclosure including the endpoint value $\operatorname{Li}_2(1)=π^2/6$.

The program adds $[-10η,10η]$ for the shift to $t_\circ$. Indeed $|t|<0.36$, $β<1.6$, $m<2$, $|m'|≤1$, $|h|<2$ and $|\operatorname{Cov}(h,ε)|≤2$ by Cauchy–Schwarz. For $q_t<0.1$ the density is below $0.6$ and $1-e^{-6q_t}≥ q_t$, bounding this contribution to $|J_3|$ by $1.2\int_0^{0.1}-\ln v\,dv<0.4$. The remainder is below $0.8$. Thus $|F'|<10$. The recorded enclosure for $F(t_\circ)$ is $0.0270942915685\pm3.36\times10^{-14}$.

### 3.3 The one-point terms and the zonal pair

All series coefficients are ordinary power coefficients, including the factorial divisor. Differentiating the regular formula for $J_1$, the moving limits and the probability derivatives contribute $-2p\ln(1-y^2)$ in total. Using $\cos^2ω=(s^2-y^2)/s^2$ gives
$$
 J_1'=2p\ln(4D/s)-1+ym'.
$$
For $A$ in (2), **single_series** uses
$$
 \left(A+\frac{9}{8}c^2\right)''
 =\frac{1-(m')^2-2mp}{8}+p(h(t)-\mathbb{E}h)+\frac{J_1'}{4}.
$$
The three terms follow from the second moment of $q_t$, the density at its moving corner and the diagonal dilogarithm, respectively. Compute $p$ at $t_\circ+u$ by series arithmetic, integrate $m''=2p$ twice and solve for $c$ by
$$
 (n+1)(n+2)c_{n+2}^{\mathrm{jet}}=c_n^{\mathrm{jet}}-[u^n]\,2p(t_\circ+u)e^{t_\circ+u-β}.
$$
Here the superscript distinguishes Taylor coefficients from Fourier modes. At the origin use $m,m',c,c'$ at $t_b$ widened by $η,η,η,2η$ respectively. This follows from $2p<1$ on the bracket, $|m'|≤1$, $|c'|≤ c≤1$ and $|c''|<2$. Double integration of the displayed second derivative omits an affine polynomial. Subtract $9c^2/8$ and take half of the result for each point.

In **pair_polynomial** put $u=T-t_\circ$ and suppose $x≤ y$, where $y$ now denotes the second displacement. Then
$$
 \mathbb{E}q_{t_\circ+x}q_{t_\circ+y}
 =\mathbb{E}[(u-x)(u-y)]-2\int_x^y (u-x)(u-y)p(t_\circ+u)\,du.
$$
Only the middle interval changes sign. The first term contributes $xy$ in degrees at least two. Integrating each monomial in the second gives the loop with denominators $m+3,m+2,m+1$. Subtract the product of the two means and divide by eight. Add the product $-9c(t_\circ+x)c(t_\circ+y)\cos(α+a)/4$ and subtract $3((x^2+y^2)/4+xy)/40$. The remaining contribution is the angular kernel below. The final polynomial discards degrees zero and one because the constant and angular slope have been subtracted in (3) and both ordinate derivatives vanish at the exact stationary parallel.

### 3.4 The angular kernel with moving endpoints

Let $f(z)=\operatorname{Li}_2(e^{-z+\mathrm{i}α})$, continued from real $z≥0$, and $Q(u)=\int_0^u p(t_\circ+v)\,dv$. Before taking the real part and dividing by four, the angular term in $B$ is
$$
 \begin{aligned}
 &\mathbb{E}[f(-2u+x+y-\mathrm{i}a)\,;\,u<0]
  +\mathbb{E}[f(2u-x-y-\mathrm{i}a)\,;\,u>0]\\
 &\quad+2\int_0^x Q(u) f'(x+y-2u-\mathrm{i}a)\,du
       +2\int_0^y Q(u) f'(2u-x-y-\mathrm{i}a)\,du. \tag{5}
 \end{aligned}
$$
Indeed, on the left, middle and right of the split at $x,y$ the integrands are respectively the first kernel $K_L$, the constant $M=f(y-x-\mathrm{i}a)$ and the second kernel $K_R$. Correct the two fixed expectations by
$$
 \int_0^x(K_L-M)\,dQ+\int_0^y(M-K_R)\,dQ.
$$
These are oriented integrals, also when one or both displacements are negative. The terms at the moving endpoints vanish on integrating by parts, giving (5). This is a continuation from one ordering. For $x>y$ interchange the two displacements using the symmetry of $P$ in its first two arguments. The diagonal belongs to both orderings. Only the continuation from $x≤ y$ is required, even though the program tests that continuation on all directions.

**outer_coefficients** integrates $f^{(n)}(2|u|)/n!$ over each fixed side for $2≤ n≤30$. With $z=e^{-2|u|+\mathrm{i}α}$ and $v=z/(1-z)$, the numerator begins with $f''=v$. The recurrence for the next derivative is $-v(1+v)\,d/dv$. The code uses $e^{2T}=(1+X)/(1-X)$, so the integrands are meromorphic expressions evaluated by ball operations. The two coefficient tables multiply $(x+y-\mathrm{i}a)^n$ and $(-x-y-\mathrm{i}a)^n$.

For the transfer of these integrals from $t_b$ to $t_\circ$, consider the disk of radius $1.9$ about any real $q≥0$. The argument $α-\operatorname{Im}z$ in $e^{-z+\mathrm{i}α}$ lies between $0.194$ and $4$. Hence $1-e^{-z+\mathrm{i}α}$ avoids the nonpositive real axis and has modulus between $0.19$ and $8$ by distance to the ray and the triangle inequality. Thus $|f'(z)|=|\ln(1-e^{-z+\mathrm{i}α})|<5$. Cauchy's inequality gives
$$
 \frac{|f^{(n)}(q)|}{n!}≤\frac{5}{n(1.9)^{n-1}}.
$$
Differentiation in the reference ordinate contributes an endpoint term at most $5p/(n(1.9)^{n-1})$ and an interior term at most $10/(1.9)^n$. The code widens each component by $30η/(1.9)^{n-1}$.

For the last two integrals in (5), write $p_m=[u^m]p(t_\circ+u)$, so $Q(u)=\sum_{m≥1}p_{m-1}u^m/m$. Set $u=xv$ and $u=yv$, respectively. The arguments of $f'$ are then $y-\mathrm{i}a+x(1-2v)$ and $-x-\mathrm{i}a-y(1-2v)$. The series **fp** is $\ln(1-e^{\mathrm{i}α-z})$ at zero. In its term of degree $n$, selecting $j$ factors containing $1-2v$ gives the moment
$$
 \int_0^1 v^m(1-2v)^j\,dv
 =\sum_{h=0}^j\binom{j}{h}\frac{(-2)^h}{m+h+1}.
$$
For $k$ factors of $-\mathrm{i}a$ among the others, the two monomials have exponents $(m+1+j,n-j-k,k)$ and $(n-j-k,m+1+j,k)$, the latter with the additional sign $(-1)^{n-k}$. Their common coefficient before the binomial factors and moment is $p_{m-1}\operatorname{Re}([z^n]f'(z)(-\mathrm{i})^k)/(2m)$. The loops cover $m+1+n≤30$. Real parts are taken coefficientwise. Finally multiply each coefficient of $x^iy^ja^k$ by $d^{i+j}e^k$ with the widths $d,e$ of §2.1.

### 3.5 Analytic bound for degrees above 30

Fix a real direction $(X,Y,Z)$ in $[-1,1]^3$. Here $X$ denotes a direction coordinate. Put $(x,y,a)=r(dX,dY,eZ)$ for complex $|r|≤9/4$. For each kernel whose real part is used, take the half sum of its continuation $K(r)$ and $\overline{K(\bar{r})}$. This is holomorphic and real on the real axis. The bound is for an analytic function with the required coefficients from degree two onwards, so its affine terms may be chosen for convenience.

* For $|u|≤0.417$, $|t_\circ+u|<0.77$. At such arguments $|\sinh t|<0.85$, $|\cosh t-1|<0.32$ by the power series, and $|D-s^2|<0.112$. The square root and logarithms extend on this disk. Thus $|p|<0.6$, $|h(t)|<1$, $|\tanh t|<1.3$ and $|\ln(4D/s)|<3$. For example, bound $\ln\cosh t$ by $-\ln(1-0.32)$ in modulus and expand $\ln(D/s^2)$ about one.
* From $m''=2p$ along straight segments, $|m'|<2$ and $|m|<4$. Also $|c|<3$ by the formula
$$
 c(t_\circ+u)=c(t_\circ)\cosh u+c'(t_\circ)\sinh u
 -2\int_0^u\sinh(u-v)p(t_\circ+v)e^{t_\circ+v-β}\,dv .
$$
  Hence $|J_1'|<8$ and $|(A+9c^2/8)''|<6$. The primitive with zero affine part is bounded by $3(0.417)^2$. Including the cap square, each single contribution before halving is bounded by 12.
* Use $xy$ for the first zonal moment modulo affine terms. In the middle integral the length and both linear factors have modulus below $0.834$. Including the product of means and division by eight gives a bound of 3. The pair cap term is bounded by 61 since $|\cos(α+a)|<3$. The quadratic subtracted in (3) is bounded by 1.
* All shifts in (5) are bounded by $(2d+e)9/4<1.645$, using $|1-2v|≤1$ on the moving pieces. Thus the fixed-side kernels have modulus below $π^2/6+5(1.645)<11$ by §3.4. This uniform estimate also justifies integrating the continuations against the fixed finite measure. On each moving piece $|Q|<0.26$ and $|f'|<5$. Together the angular terms after division by four have modulus below 4.

These bounds give ample room for a common bound of 1000 on the entire disk. For real $0<r≤1$ the tail after division by $r^2$ therefore has modulus at most
$$
 \sum_{n=31}^\infty \frac{1000r^{n-2}}{(9/4)^n}
 ≤ \frac{1000}{(9/4)^{30}(9/4-1)}<2.18\times10^{-8}.
$$
No smoothness across the ordering boundary is assumed in this estimate.

### 3.6 Finite enclosure and coverage

For a nonzero displacement the normalized direction has maximum absolute coordinate one. On each of the six faces fix one coordinate to $+1$ or $-1$. Divide by $r^2$ and take degrees 2 through 6. Each monomial of total degree $n$ acquires radial power $n-2$. The two remaining direction variables lie in $[-1,1]$ and the radius lies in $[0,1]$. The sum of absolute normalized coefficients of degrees 7 to 30 is at most $2.1280\times10^{-6}$ by the recorded run. It bounds their entire contribution after division.

**bernstein** uses the tensor product of the degree-six Bernstein bases. The coefficient at index $i$ of $v^j$ on $[0,1]$ is $\binom{i}{j}/\binom{6}{j}$, with zero numerator for $i<j$. For a free direction component expand $(2v-1)^j$ first. The basis is nonnegative and sums to one. A lower bound is the smallest lower endpoint of the coefficient balls. Subtract both tail bounds. If this fails to exceed $10^{-5}$, **split** bisects by de Casteljau averaging, cycling through the radius and the two free coordinates. Both closed halves are retained. The depth limit raises an error if reached with an undecided box.

| Fixed coordinate | Leaves | Lower bound after both tails, rounded down |
|---|---:|---:|
| $X=-1$ | 8 | 0.00011428 |
| $X=1$ | 8 | 0.00008610 |
| $Y=-1$ | 8 | 0.00011428 |
| $Y=1$ | 8 | 0.00008610 |
| $Z=-1$ | 1 | 0.00091867 |
| $Z=1$ | 1 | 0.00111571 |

All 34 leaves passed. The smallest bound was above $8.6102\times10^{-5}$. This bounds the normalized pair residual. The corresponding gap in the variance vanishes at the minimizer. Multiplication by $r^2$ proves (3) away from zero. At zero (3) follows by substitution.

### 3.7 A second proof of (3) by integration of the Hessian

The order of the displacements matters for this proof. Move the two ordinates together at the reference angle, then change the angle at the final ordinates. Only the last step needs a pointwise lower curvature bound in the direction of motion. In the first step the curvature can be averaged before its sign is tested.

**Tangent form.** Take any $b_\circ$ in the closed bracket of §3.2. Write $v=(X,Y)$ and $w=(X,Y,Z)$, with each coordinate in $[-1,1]$. Define
$$
 G(w)=1000\left[P(b_\circ+dX,b_\circ+dY,α+eZ)
 -\frac{3d^2}{40}\left(\frac{X^2+Y^2}{4}+XY\right)\right].
$$
The inequality to prove is
$$
 G(w)-G(0)-\nabla G(0)\cdot w\ ≥\ \frac{1}{100}\|w\|_2^2.       \tag{6}
$$
At $b_\circ=t_\circ$ the first two slopes vanish and the third is $1000eL$. Division by 1000 gives (3) since $\|w\|_2^2≥ r^2$. There is no division by the radius. Equality at the centre holds by substitution.

**The two integrations.** Write
$$
 A_v=2\int_0^1(1-ρ)G_{vv}(ρ v,0)\,dρ,\qquad
 U_v=\int_0^1 G_{vZ}(ρ v,0)\,dρ .
$$
The first integral gives twice the quadratic remainder in the ordinates after contraction with $v$. The second gives $G_Z(v,0)-G_Z(0,0)=v^\top U_v$. If $G_{ZZ}≥13/5$ on the cube, Taylor's formula in $Z$ now bounds the left side of (6) below by
$$
 \frac{1}{2} w^\top
 \begin{pmatrix} A_v&U_v\\ U_v^\top&13/5\end{pmatrix}w.
$$
It thus suffices to subtract $I_3/50$ from the matrix and prove positivity. This matrix combines two different weights along the path. Positivity of the full Hessian at every point would be a stronger requirement.

**Derivatives at the moving cuts.** Use the moments of §3.2, with $ε_t=\operatorname{sgn}(t-T)$. For $f=e^{-q_t-q_u}$ and $C=\cos θ$ put
$$
 K=\frac{1-f^2}{1-2fC+f^2},\qquad
 S=\frac{2f\sin θ}{1-2fC+f^2},\qquad
 D_{tu}=\ln(2(\cosh(t-u)-C)).
$$
For $B^\ast=B+9c(t)c(u)C/4$ the entries are
$$
 \begin{aligned}
 8B^\ast_{tt}&=2p(t)(D_{tu}-m(u))+\mathbb{E} K-1,\\
 8B^\ast_{tu}&=\mathbb{E}(ε_tε_u K)-m'(t)m'(u),\\
 8B^\ast_{tθ}&=\mathbb{E}(ε_t S),\qquad
 8B^\ast_{θθ}=1-\mathbb{E} K .
 \end{aligned}
$$
Interchange $t,u$ for the other entries. Indeed the integrand before subtracting $m(t)m(u)$ is $q_t q_u+g(q_t+q_u,θ)$, where $g(z,θ)=2\operatorname{Re}\operatorname{Li}_2(e^{-z+\mathrm{i}θ})$. Its angular part satisfies
$$
 g_z=\ln(1-2fC+f^2),\quad g_{zz}=K-1,\quad
 g_{zθ}=S,\quad g_{θθ}=1-K .
$$
For the pure $t$ derivative split at $T=t$. The first derivative of the integrand is $ε_t(q_u+g_z)$. Its jump as $t$ increases through $T$ contributes $2p(t)(|t-u|+g_z(|t-u|,θ))=2p(t)D_{tu}$. For the mixed derivative the sign $ε_t$ is fixed as $u$ moves, and the product $q_t q_u$ supplies the missing $1$ in $K-1$. These formulas hold also at $t=u$. The angular derivatives are bounded up to $f=1$ because the angles stay in a compact subinterval of $(π/2,π)$. The signs converge almost everywhere as the cuts move. Dominated convergence on the pieces and continuity of the jump term give continuous second derivatives across the tie.

For the one-point term take the displayed formula for $(A+9c^2/8)''$ in §3.3 and subtract $9((c')^2+cc'')/4$. In `single` the variables $r,l,k$ are $m',c',c''$, using $c'=(1-m')e^{t-β}-c$. In `hessian` take $C=-1/2$. The averages $H,I,Y,Z$ in the code are those of $K,ε_tε_u K,ε_t S,ε_u S$. Restore the term $-9c(t)c(u)C/4$ in $B$, include half of $A''$ on each ordinate diagonal and subtract $3/80$ on those diagonals and $3/40$ off diagonal. The factors $1000d^2$ and $1000de$ give the entries of $G_{vv}$ and $G_{vZ}$. For `angle` the remaining entry is
$$
 G_{ZZ}=1000e^2\left(\frac{\mathbb{E}(1-K)}{8}+\frac{9}{4} c(t)c(u)C\right).
$$

**Finite enclosures.** Use Arb at 96 bits. Each expectation is bounded by an equal-weight sum of ranges on $J=1024$ closed cells in $λ=U/π+1/2$, using $T=-\operatorname{artanh}(s\cos(πλ))$. The ball for the centre covers the whole bracket. Where a sign is uncertain use $[-1,1]$, independently even for coincident cuts. This rule bounds the integral directly and needs no quadrature error estimate.

1. For $G_{ZZ}$ use $M=24$ equal intervals on each axis, with interchange of the ordinates. On each track cell bound $1-K=2f(f-C)/(1+f^2-2fC)$ below using the lower endpoint of $f$ and the upper endpoint of $C$. The expression increases with $f$ and decreases with $C$ for $0<f≤1$, $C<0$, by differentiation. The code verifies positive lower endpoints for $f$ and negative upper endpoints for $C$. The minimum lower endpoint over 7200 boxes exceeds $2.64292$, so $13/5$ suffices. The upper endpoint for the angular diagnostic uses the upper endpoint of $f$ capped at one and the lower endpoint of $C$. Both evaluations include the full cap interval. The proof uses the lower endpoint.
2. For $A_v,U_v$ divide $[-1,1]$ into $2N$ cells $[i,i+1]/N$ and $[0,1]$ into $N$ cells $[k,k+1]/N$, with $N=128$. To cover $ρ X$, multiply the two midpoints and round to the nearest multiple of $1/N$. Its integer index is
   $$
    \left\lfloor\frac{(2i+1)(2k+1)+2N}{4N}\right\rfloor .
   $$
   The product varies from the midpoint product by at most $1/N$ since the factors have modulus at most one. Rounding adds at most $1/(2N)$. Thus `column` uses radius $3/(2N)$ in the normalized variable. Do the same for $Y$. The weights in `certify` are the exact integrals $(2N-2k-1)/N^2$ and $1/N$ on the radial cell. Caching the resulting Hessian enclosures uses 32640 distinct cells.
3. For a fixed matrix one may negate the test vector so that its last coordinate is nonnegative. For each pair of signs $p,q=\pm1$, conjugate by $\operatorname{diag}(p,q,1)$ and take the lower endpoint of each entry before subtracting $I_3/50$. This bounds the quadratic form below on nonnegative vectors because every product of their coordinates is nonnegative. The resulting real matrix is tested on all vectors. Its last pivot is $h=13/5-1/50$. If $U,V$ are the signed lower endpoints in the last column above $h$, subtract $(U,V)^\top(U,V)/h$ from the leading block. The resulting Schur complement has entries $x,z,z,y$ in the program.

Over $256\cdot257/2$ unordered endpoint cells and four sign choices, the lower endpoints of both diagonals exceed $0.04615$ and those of $xy-z^2$ exceed $0.0087945$. Thus each of the 131584 matrices is positive definite. This proves (6), hence (3). ∎

**Replay.** From the archive root run

```sh
cd formalization/minimizer-identity-920/pair-curvature
sha256sum -c SHA256SUMS.txt
uv run --locked python certify_curvature.py
OPENBLAS_NUM_THREADS=1 uv run --locked python diagnostic_curvature.py
```

The first program writes the results recorded in `curvature.log`. It uses the one-point identities of §3.2 and §3.3 and the same ball arithmetic library as the first proof. It reads no other program or table and uses no series truncation, analytic continuation in the displacement or Bernstein coefficients. Only the specialization of (6) to (3) needs the existence of a stationary centre in the bracket. The enclosures locating that centre, evaluating the reference variance and eliminating the cap remain those of §3.2. The second program is a numerical diagnostic described in §4.1.

## 4. Validation

Runs of 2026-12-11 with Python 3.13.18, python-flint 0.9.0, NumPy 2.5.3, GCC 13.3.0 on two cores, in `formalization/minimizer-identity-920/`.

| program | result | time |
|---|---|---|
| `identity_reference_920.py` | $\operatorname{Var} f = 0.0107887669380…$, $\mathbb{E}\,\mathrm{Li_2}(r^6) = 0.1304441990596…$, $\mathcal{V} = 0.0270942918204876497234 \pm 8.8 \times 10^{-23}$; `PASS` | 2 s |
| `identity_reference_neighbours_920.py` | $ξ$ = 0.3660, 0.3694: $0.027095586862906… \pm 2.6 \times 10^{-22}$ and $0.027095517612146… \pm 3.0 \times 10^{-22}$; $t - t_0 = -0.0017651$ and $+0.0017672$; `PASS` | 5 s |
| `identity_four_band_920.py` | constant 30.344208, used as 30.4; 2613313 boxes, 1236216 accepted, none unresolved; smallest value after the losses 0.003906 against the entry $E_{\mathrm{ref}} + 2^{-12} - \frac{1}{256}$ of the table; error of the table below $2.2 \times 10^{-16}$ | 398 s |
| `identity_two_cap_920.py` | constant 115.49301; 5062 leaves, none unresolved; smallest margin $135995/2^{34}$ | 3 s |
| `identity_three_band_920.py` | constant 118.51770; 1140763 leaves, 35702 skipped in the hole, none unresolved; smallest margin $65537/2^{30}$ | 21 s |
| `identity_local_920.py` | eigenvalues of the midpoint 0.0147, 0.0163, 0.0366, 0.0520, 0.0720, 0.1374, 0.2698; largest radius of an entry 0.00706; tail $1.4 \times 10^{-9}$; smallest row margin 0.00282; `PASS` | under 1 s |
| `identity_hessian3.py` | against difference quotients of `numerics/minimizer_identity/anchor/variance.py` at three points: within $4.1 \times 10^{-5}$, with radii below $5.8 \times 10^{-4}$ | 2 s |

Each output of a program other than `identity_reference_neighbours_920.py` is identical to the log beside it apart from the line of the runtime. The controls of `controls/` end as their logs do: with $E_{\mathrm{ref}}$ at 0.0327, above the variance 0.032676 of the configuration with two cone points at the poles and two on the equator, the cover for two band points fails, and at 0.0310 and 0.0300 it passes; with $\mathsf{a} < 1.27$ required, or with a replacement that matches nothing, the driver stops; with $ξ$ = 0.30 or with $E_{\mathrm{ref}}$ = 0.0270942 statement 1 fails; with the constant 30.3 the driver for four band points stops, and with $E_{\mathrm{ref}}$ = 0.0345 its cover fails; without a hole the cover for three band points fails at a box of phases at the minimum, and so it does with the phase cells 680 to 877 or with the nodes 40 to 45 and 83 to 88.

`numerics/conformal/checks/occupancy_identity_920_check.py`, written separately and in floating point, with the general evaluation of `occupancy_collision_check.py`:

| quantity | the programs above | separately |
|---|---|---|
| the variance at $ξ$ = 0.3660, 0.3677, 0.3694 | 0.0270955869, 0.0270942918, 0.0270955176 | the same ten decimals |
| four cone points in the band | above $E_{\mathrm{ref}} + 2^{-12}$ | smallest after 1500 random configurations and 6 descents: 0.037202, the minimum of the two-ring family, $E_{\mathrm{ref}} + 0.0101$ |
| two in the band, one in each cap | above $E_{\mathrm{ref}} + 2^{-17}$ | 0.032676, two at the poles and two on the equator, $E_{\mathrm{ref}} + 0.0056$ |
| three in the band, outside $H$ | the bound above $E_{\mathrm{ref}} + 2^{-14}$ | 0.027749, $E_{\mathrm{ref}} + 0.00066$ |
| eigenvalues of the Hessian at the minimum, in the coordinates of statement 5 | 0.0147, 0.0163, 0.0366, 0.0520, 0.0720, 0.1374, 0.2698 | by central differences: 0.0148, 0.0163, 0.0366, 0.0521, 0.0721, 0.1374, 0.2694 |

The last column reports numerical searches for the four comparison rows. None supplies a proof or a counterexample.

The table of §3 for the second derivatives of a mode was read against the entries of `hessian7` in `identity_local_920.py`. `numerics/conformal/checks/occupancy_cap_coefficient_tail_check.py`, whose checks of the lemma on the tail are in `mode-bounds.md` §11, finds that the largest entry of a mode is $0.582\,ρ^n$, and on the box $ρ = 0.143822$ with the radius $1.431 \times 10^{-9}$.

The runs of `anchor_bounds.py` behind the table of the smallest values are among those of `local-minima-survey.md` §4.

### 4.1 Checks on the interior comparison

**diagnostic_pole_triangle_920.py** splits the phase interval at every band ordinate and uses Gauss–Legendre quadrature after a sine change of variable on each piece. The direct energy uses the zonal variance and the full matrix of pair dilogarithms via SciPy spence. It does not use the expansion to integrate. It imports the proof program to obtain the polynomial for comparison.

* At quadrature orders 64, 128 and 256 the reference variances were 0.027094291568436, 0.027094291568523 and 0.027094291568523.
* At 27 grid points and 64 pseudorandom points the order-128 integral, with angular slope estimated by a centred difference of step $10^{-5}$, differed from the degree-30 midpoint polynomial by at most $9.581\times10^{-14}$ as printed. The acceptance threshold is $10^{-10}$.
* For 100 configurations with random phases, longitudes and cap coefficients in the disk, the direct variance exceeded or matched $W$ to tolerance $10^{-12}$. The smallest sampled slack in the lower bound for $W$ in (4) was 0.0001516187. The seed is 920.

These diagnostics test signs, factors, moving endpoints and normalization. The proof uses none of the sampled values.

**Numerical checks of §3.7.** The program `diagnostic_curvature.py` evaluates (2) by order-96 Gauss–Legendre quadrature with a sine substitution between successive cuts. It uses SciPy `spence` for the dilogarithms. On the five-by-five ordinate grid of spacing $1/2$ at the reference angle, the five finite differences for $G_{vv},G_{vZ}$ at step $0.002$ lie in the corresponding checker balls. At 25 ordinate pairs and five angular displacements, all 125 second differences in the angle lie inside the corresponding computed intervals. The maximum change for the six Hessian entries on halving the step from $0.004$ is $3.83\times10^{-7}$. At $(-1,-1,-1)$ the estimated $G_{XX}$ is $-0.393223$, illustrating the difficulty with pointwise convexity. On the 124 nonzero points of the corresponding cube grid, the smallest tangent remainder divided by $1000\|w\|_2^2$ was about $0.00014311725$. The slopes were estimated at the bracket midpoint by centred differences at step $0.0001$. These figures are recorded in `diagnostic.log` and supply no rigorous bounds.

### 4.2 Checks on the exterior comparisons

The second scan, `labelled_three_band_920.py`, reports 1,015,482 leaves and no unresolved box. Its minimum margin over $E_{\mathrm{ref}}$ is $65541/2^{30}$, exceeding $2^{-14}$ by $5/2^{30}$. The restricted scan of `identity_three_band_920.py` in the table of §4 is kept as a comparison and carries no part of the proof.

The three-band and four-band covers enclose the quantities in §2.2. For the counts, the charges and the separate floating-point evaluations see `three-band-exterior.md` §10 and §11 and `four-band-exclusion.md` §10 and §11. Both integer searches finish with no unresolved box. The two-cap cover `identity_two_cap_920.py` gives $135995/2^{34}>2^{-17}$ above $E_{\mathrm{ref}}$ at the anchor. This last comparison is used only at $23/25$.

The second proof of statement 3 in `two-cap-projection.md` §2 to §4 projects out both caps and bounds a quartic in the cosine of the longitude difference. It covers the cells by interpolation in the two ordinates. Its checker builds its own moment integrals and uses no relation between modes. At equatorial antipodes the corresponding projected expression through mode three falls below the target, so four is the least order for this projection test. The separate numerical checks are in `two-cap-projection.md` §5.

## 5. Scope

The proof at $s=23/25$ uses classification, the two-cap comparison in statement 3, the two exterior estimates, and the pair inequality with the bracket of the stationary member. Section 2.1 proves the analytic implications at this parameter. The finite inequalities are computer-assisted. Statements 2, 3 and 4 each have two checks. The interior pair inequality (3) has two enclosures, by the expansion of §3.3 to §3.6 and by the integrated Hessian of §3.7. Both use the one-point identities and the stationary bracket of §3.2 and §3.3. The Hessian test of statement 5 gives a separate proof of nondegeneracy modulo rotation. The descents in §2 and the numerical checks of §4 do not enter the proof.

The persistence proof in §2.3 is analytic given the certified inequalities at $23/25$. The bounds on $I_{920}$ in §2.2 neither determine the endpoints of $J_\triangle$ nor prove that $I_{920}\subset J_\triangle$. Explicit ranges and independent checks are discussed in `open-questions.md` §2.
