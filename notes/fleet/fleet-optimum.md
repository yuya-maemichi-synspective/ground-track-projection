# p2 configurations for a fleet: local theorems for one fleet

A companion note to `report.md` §7.2 and `equatorial-pair-family.md`. For a fleet of orbits it studies the two objectives of `report.md` §3.3, the mean and the maximum over the orbits of the standard deviation of $\ln k$ under each orbit's occupancy measure, on the configurations with two cone points on one meridian and two on the equator: the variance of such a configuration when the meridian points lie inside the band of the track, the second variations of the variance of any p2 configuration, and, for the twelve orbits of `numerics/conformal/fleet_2026-12-07.json`, for each of the two objectives a configuration at which it has a strict local minimum within that family, and the standing of these two configurations among all p2 configurations.

## Result

Let the fleet have the orbits $j = 1, \ldots, n$ with $s_j = \sin ι_j$, let $\mathcal{V}_j = \mathcal{V}_{s_j}$, and

$$F_{\mathrm{mean}}(A) = \frac{1}{n} \sum_{j} \sqrt{\mathcal{V}_j(A)}, \qquad F_{\max}(A) = \max_j \sqrt{\mathcal{V}_j(A)}.$$

$M(α, β)$ is the configuration with cone points at latitudes $\pm α$ on one meridian and on the equator at longitudes $\pm β$ from the opposite meridian.

- The variance of $M(α, β)$ is given by one formula in two cases, the meridian points outside or inside the band of the orbit (§2).
- The second variations of $\mathcal{V}_s$ at a p2 configuration are those of `configuration-variations.md` §4; the family $M(α, β)$ is one case of them (§3).
- A member of $M$ is a stationary point among all p2 configurations of any function of the $\mathcal{V}_j$ as soon as its two derivatives within $M$ vanish (§4).
- For the twelve orbits of 2026-12-07, $F_{\mathrm{mean}}$ has a stationary point in $M$ at $α = 58.46544°$, $β = 57.60720°$, with the value 0.17236352, and it is a strict local minimum of $F_{\mathrm{mean}}$ among all p2 configurations, modulo rotation (§5).
- For the same orbits, $F_{\max}$ restricted to $M$ has a strict local minimum at $α = 54.61413°$, $β = 52.31149°$, with the value 0.19383360, attained by two orbits, at 50.28° and 97.68°. Among all p2 configurations it is not a local minimum: along an explicit curve that leaves $M$ the maximum decreases (§6).
- Numerically the minimum of $F_{\mathrm{mean}}$ in $M$ is 17.7% below the value at Peirce's square and below the best members of the two-ring family and of the pole–triangle family, and local descents of $F_{\max}$ over all p2 configurations end outside $M$ at 0.193659, below its minimum in $M$ (§7).

§2 to §4 are proved. The statements of §5 and §6 on the twelve orbits are computer-assisted, by one program in ball arithmetic; the inclinations of the file are taken as exact decimal numbers. §7 is numerical (§9). All statements on the twelve orbits are local: the global minimizers of $F_{\mathrm{mean}}$ and $F_{\max}$ are open.

## 1. Prerequisites

- `report.md` §3.3, §7.2: the two objectives, the family $M(α, β)$ and its member M\*.
- `occupancy-covariance-kernel.md` §3–§5: the Fourier decomposition in longitude, the Mercator ordinate $T = \operatorname{artanh}(s \sin U)$ with $U$ uniform on $[-\frac{π}{2}, \frac{π}{2}]$, and the variance of a configuration of four cone points of weight $\frac{1}{2}$ with ordinates $t_j$ and longitudes $λ_j$,

$$\mathcal{V}_s = \operatorname{Var} f + \tfrac{1}{8} \sum_j \mathbb{E}\,\mathrm{Li_2}(r_j^2) + \tfrac{1}{4} \sum_{j < l} \mathbb{E} \operatorname{Re} \mathrm{Li_2}(z_{jl}), \qquad f = \tfrac{1}{4} \sum_j \lvert T - t_j \rvert - \ln\cosh T,$$

with $r_j = e^{-\lvert T - t_j \rvert}$ and $z_{jl} = r_j r_l e^{\mathrm{i}(λ_j - λ_l)}$.
- `equatorial-pair-family.md` §2: the equatorial-pair family.
- `configuration-variations.md` §2 to §5: the smoothness of $\mathcal{V}_s$ near a p2 configuration with its cone points off the edge of the band; the first variations, with $ε_j = \operatorname{sgn}(t_j - T)$, and the identity (1) for $\ln(1 - r_j^2)$ at a cone point inside the band, with the phase $U_j = \arcsin \frac{\tanh t_j}{s}$; the second variations along two displacements $\mathbf{p}$, $\tilde{\mathbf{p}}$; the lemma on a configuration fixed by a group of symmetries.
- `kernel-diagonal.md` §4: the density $h_i$ of $T$, which at an ordinate $t$ inside the band is $h_i(t) = \frac{1 - \tanh^2 t}{π\,s \cos U_t}$ with $U_t = \arcsin \frac{\tanh t}{s}$.

Throughout, $β$ is the equatorial angle of $M(α, β)$; the half-width $\operatorname{artanh} s$ of the band in the ordinate is written out.

## 2. The family and its variance

Take the meridian of the two equatorial points' midpoint as longitude 0. The cone points of $M(α, β)$ have the ordinates and longitudes

$$\mathbf{q} = (t_1, t_2, t_3, t_4;\ λ_1, λ_2, λ_3, λ_4) = (0, 0, t_c, -t_c;\ β, -β, π, π), \qquad t_c = \operatorname{artanh} \sin α.$$

This is the member of the equatorial-pair family with $θ = β$ and cap ordinate $t_c$ (`equatorial-pair-family.md` §2), without the condition that the meridian points lie outside the band.

*Claim (variance of the family).* Let $r_0 = e^{-\lvert T \rvert}$, $r_\pm = e^{-\lvert T \mp t_c \rvert}$ and $D(r, γ) = \operatorname{Re} \mathrm{Li_2}(r e^{\mathrm{i}γ})$. Then

$$\mathcal{V}_s\big(M(α, β)\big) = \operatorname{Var} f + \tfrac{1}{8}\,\mathbb{E}\big[2\,\mathrm{Li_2}(r_0^2) + \mathrm{Li_2}(r_+^2) + \mathrm{Li_2}(r_-^2)\big] + \tfrac{1}{4}\,\mathbb{E}\big[D(r_0^2, 2β) + \mathrm{Li_2}(r_+ r_-) + 2 D(r_0 r_+, π - β) + 2 D(r_0 r_-, π - β)\big],$$

with $f = \frac{1}{2} \lvert T \rvert + \frac{1}{4} \lvert T - t_c \rvert + \frac{1}{4} \lvert T + t_c \rvert - \ln\cosh T$ and $r_+ r_- = e^{-2 \max(t_c, \lvert T \rvert)}$. If $t_c > \operatorname{artanh} s$, the two meridian points contribute the constant $\frac{1}{2} t_c$ to $f$ and $r_+ r_- = e^{-2 t_c}$. If $0 < t_c < \operatorname{artanh} s$, the integrands are smooth on the four pieces of the phase cut at $0$ and $\pm U_{t_c}$.

*Proof.* Substitution of $\mathbf{q}$ into the variance of §1. The pair of the equatorial points has $z = r_0^2 e^{2\mathrm{i}β}$, the pair of the meridian points $z = r_+ r_-$, and each of the four mixed pairs $z = r_0 r_\pm e^{\pm\mathrm{i}(β - π)}$, with the real part $D(r_0 r_\pm, π - β)$. For $\lvert T \rvert ≤ t_c$, $\lvert T - t_c \rvert + \lvert T + t_c \rvert = 2 t_c$, and for $\lvert T \rvert > t_c$ it is $2 \lvert T \rvert$. $\blacksquare$

For the fleet of §5 the meridian points of the two configurations found there are outside the band of the nine orbits up to 50.28° and inside the band of the three sun-synchronous orbits.

## 3. The second variations of the variance

The second derivative of $\mathcal{V}_s$ along two displacements $\mathbf{p} = (u_1, \ldots, u_4; v_1, \ldots, v_4)$ and $\tilde{\mathbf{p}} = (\tilde{u}; \tilde{v})$ of the ordinates and the longitudes is given by the claim of `configuration-variations.md` §4, at every p2 configuration with distinct cone points off the edge of the band: a term from $\operatorname{Var} f$, a term from each pair of cone points, and a diagonal term for each cone point, which for a cone point inside the band contains the motion of the phase $U_j$ at which the track meets its ordinate. The family $M$ is one case. Its two equatorial points have the same ordinate, which causes no singularity, because their longitudes differ.

## 4. Stationarity within the family and among all configurations

Let $σ$ be the reflection in the equator and $τ$ the reflection in the plane of the meridian of the two meridian points. Both preserve the occupancy measure of every orbit, so every $\mathcal{V}_j$ is invariant under both, and both map each $M(α, β)$ to itself: $σ$ exchanges the two meridian points and $τ$ the two equatorial points.

*Claim (stationarity).* Let $Φ$ be a differentiable function of $(\mathcal{V}_1, \ldots, \mathcal{V}_n)$, as $F_{\mathrm{mean}}$ where all $\mathcal{V}_j > 0$, or a linear combination of the $\mathcal{V}_j$. If the derivatives of $Φ$ in $α$ and $β$ vanish at $M(α, β)$, then $M(α, β)$ is a stationary point of $Φ$ among all p2 configurations.

*Proof.* In the coordinates of §2, $σ$ acts on a displacement by $u_1 \mapsto -u_1$, $u_2 \mapsto -u_2$, $(u_3, u_4) \mapsto (-u_4, -u_3)$, $(v_3, v_4) \mapsto (v_4, v_3)$, and $τ$ by $(u_1, u_2) \mapsto (u_2, u_1)$, $(v_1, v_2) \mapsto (-v_2, -v_1)$, $v_3 \mapsto -v_3$, $v_4 \mapsto -v_4$. The displacements fixed by both are $u = (0, 0, c, -c)$, $v = (b, -b, 0, 0)$: the directions of $t_c$ and of $β$. The differential of $Φ$ at $M(α, β)$ is invariant under the group generated by $σ$ and $τ$, so its value on a displacement equals its value on the average of the displacement over the group, which is a fixed displacement. $\blacksquare$

This is the lemma of `configuration-variations.md` §5 for the group generated by $σ$ and $τ$; it uses the reflections only, so it holds with the meridian points inside the band and for several orbits at once.

## 5. The mean over the fleet

The fleet is that of `numerics/conformal/fleet_2026-12-07.json`: twelve orbits with the inclinations 37.8667°, 38.0175°, 38.0495°, 38.1574°, 41.9280°, 41.9900°, 43.0173°, 44.9085°, 50.2842°, 97.4284°, 97.6519°, 97.6808°, taken as exact, with $s_j$ the sine.

*Theorem (the mean).* $F_{\mathrm{mean}}$ has exactly one stationary point within $M$ in the box

$$58.46543° < α < 58.46545°, \qquad 57.60719° < β < 57.60721°.$$

There $0.17236351 < F_{\mathrm{mean}} < 0.17236353$, and the configuration is a strict local minimum of $F_{\mathrm{mean}}$ among all p2 configurations modulo rotation about the axis: the Hessian of $F_{\mathrm{mean}}$ in the seven coordinates that remain when one longitude is held fixed is positive definite.

*Proof.* With the gradient $g_j$ and the Hessian $H_j$ of $\mathcal{V}_j$ in the eight coordinates, the gradient of $F_{\mathrm{mean}}$ is the mean of $g_j / (2 \sqrt{\mathcal{V}_j})$ and its Hessian the mean of

$$\frac{H_j}{2 \sqrt{\mathcal{V}_j}} - \frac{g_j g_j^{\mathsf{T}}}{4\,\mathcal{V}_j^{3/2}}.$$

All $\mathcal{V}_j$ are positive on the box. The program of §8 evaluates $g_j$ and $H_j$ by §3 in ball arithmetic and verifies a contraction for the two equations $\partial_{t_c} F_{\mathrm{mean}} = \partial_β F_{\mathrm{mean}} = 0$ on a box of radius $2 \times 10^{-8}$ in $(t_c, β)$, which gives existence and uniqueness of the zero there; the box of the statement contains it. By the claim of §4 the zero is a stationary point among all p2 configurations. The symmetric elimination of the Hessian on the slice, with enclosures over the box, has seven positive pivots, the smallest above 0.01299; so the Hessian is positive definite at the zero, and the rotation is the only direction left out. $\blacksquare$

At the minimum the standard deviations are 0.1609 to 0.1635 for the eight orbits from 37.87° to 44.91°, 0.1764 at 50.28°, and 0.1994 to 0.1996 for the three sun-synchronous orbits.

## 6. The maximum over the fleet

*Theorem (the maximum within the family).* There is a member of $M$ in the box

$$54.61412° < α < 54.61414°, \qquad 52.31148° < β < 52.31150°$$

at which the orbits at 50.2842° and at 97.6808° have the same variance, every other orbit has a smaller one, and $F_{\max}$ restricted to $M$ has a strict local minimum, with $0.19383359 < F_{\max} < 0.19383361$.

*Proof.* Let $\mathcal{V}_{\mathrm{a}}$ and $\mathcal{V}_{\mathrm{b}}$ be the variances of the orbits at 50.2842° and 97.6808°. The program of §8 verifies a contraction for the three equations

$$\mathcal{V}_{\mathrm{a}} - \mathcal{V}_{\mathrm{b}} = 0, \qquad \partial_{t_c} \mathcal{W} = \partial_β \mathcal{W} = 0, \qquad \mathcal{W} = ω\,\mathcal{V}_{\mathrm{a}} + (1 - ω)\,\mathcal{V}_{\mathrm{b}},$$

in $(t_c, β, ω)$, with the zero at $0.1108621 < ω < 0.1108624$, and encloses the ten other variances below $\mathcal{V}_{\mathrm{a}}$ on the box; the nearest, of the orbit at 97.6519°, has the standard deviation 0.19381312. The Hessian of $\mathcal{W}$ within $M$ at the zero has two positive pivots, above 0.163 and 0.210, so $\mathcal{W}$ has a strict local minimum within $M$ there. Near the zero $\max_j \mathcal{V}_j = \max(\mathcal{V}_{\mathrm{a}}, \mathcal{V}_{\mathrm{b}}) ≥ \mathcal{W}$, with equality at the zero, so the maximum has a strict local minimum within $M$ too, and so has its square root. $\blacksquare$

By the claim of §4 applied to $\mathcal{W}$, the weighted sum is stationary among all p2 configurations at this member, so no displacement lowers both variances to first order. The second order decides, against the member.

*Theorem (a curve along which the maximum decreases).* Let $\mathbf{q}_\ast$ be the member of the preceding theorem in the coordinates of §2, and

$$\mathbf{q}(a) = \mathbf{q}_\ast + a\,\mathbf{v} + \tfrac{1}{2} a^2\,\mathbf{d}, \qquad \mathbf{v} = (\tfrac{3}{5}, -\tfrac{3}{5}, 0, 0;\ 0, 0, 1, -1), \qquad \mathbf{d} = (0, 0, \tfrac{1}{5}, -\tfrac{1}{5};\ 0, 0, 0, 0).$$

Then $F_{\max}(\mathbf{q}(a)) < F_{\max}(\mathbf{q}_\ast)$ for every $a ≠ 0$ small enough. The configurations $\mathbf{q}(a)$ with $a ≠ 0$ are outside $M$ and are not rotations of $\mathbf{q}_\ast$.

*Proof.* The displacement $\mathbf{v}$ moves the two equatorial points to opposite sides of the equator and the two meridian points to opposite sides of their meridian. By the action of §4, $σ \mathbf{v} = -\mathbf{v}$, so the first derivative of every $\mathcal{V}_j$ along $\mathbf{v}$ vanishes at $\mathbf{q}_\ast$. The second derivative of $\mathcal{V}_j(\mathbf{q}(a))$ at $a = 0$ is therefore $\mathbf{v}^{\mathsf{T}} H_j \mathbf{v} + g_j^{\mathsf{T}} \mathbf{d}$. The program of §8 encloses it in $(-0.006845, -0.006842)$ for the orbit at 50.2842° and in $(-0.004201, -0.004197)$ for the orbit at 97.6808°. Both variances decrease to second order along the curve, and the other ten stay below by continuity. $\blacksquare$

The term $g_j^{\mathsf{T}} \mathbf{d}$ is needed: on the straight line $\mathbf{q}_\ast + a \mathbf{v}$ the second derivative of the variance of the orbit at 50.2842° is 0.0078269, positive, and that of the orbit at 97.6808° is −0.006028. The displacement $\mathbf{d}$ lies in $M$, raises $t_c$, and changes the first variance at the rate −0.0733538 per unit of $t_c$ and the second at 0.009146.

The decrease is small. In floating point $F_{\max}$ falls by $5.4 \times 10^{-7}$ at $a = \pm 0.01$ and by $2.2 \times 10^{-6}$ at $a = \pm 0.02$, while the minimum within $M$ is 0.0355 below the value at Peirce's square. The orbit at 97.6519° is within $2.1 \times 10^{-5}$ of the maximum at $\mathbf{q}_\ast$, so the neighbourhood in which only two orbits count is small as well.

## 7. Numerical observations

Values in this section are numerical and enter no proof (§9). `numerics/conformal/checks/occupancy_fleet_family_check.py` evaluates the variance of any configuration in binary64 and minimizes with Nelder–Mead. For the twelve orbits:

| configuration | parameters | $F_{\mathrm{mean}}$ | $F_{\max}$ |
|---|---|---|---|
| Peirce's square | | 0.20942 | 0.22933 |
| Lee vertex-up: a pole and three points at −19.47° | | 0.20159 | 0.22282 |
| M\* of `report.md` §7.2 | $α$ 58.6°, $β$ 56.6° | 0.17254 | 0.19926 |
| regular tetrahedron in $M$ | $α = β$ = 54.74° | 0.17481 | 0.19451 |
| minimum of $F_{\mathrm{mean}}$ in $M$ | $α$ 58.47°, $β$ 57.61° | 0.17236 | 0.19958 |
| minimum of $F_{\mathrm{mean}}$ in the two-ring family | rings at ±59.73° | 0.17294 | 0.30333 |
| minimum of $F_{\mathrm{mean}}$ in the pole–triangle family | parallel at −14.98° | 0.19552 | 0.24254 |
| minimum of $F_{\max}$ in $M$ | $α$ 54.61°, $β$ 52.31° | 0.17608 | 0.19383 |
| minimum of $F_{\max}$ in the two-ring family | rings at ±16.56° | 0.21060 | 0.21290 |
| minimum of $F_{\max}$ in the pole–triangle family | parallel at −21.79° | 0.20908 | 0.21723 |

- **Against Peirce's square.** The minimum of $F_{\mathrm{mean}}$ in $M$ is 17.7% below the square, and the minimum of $F_{\max}$ in $M$ 15.5%.
- **The two-ring family** comes within 0.0006 of the minimum of $F_{\mathrm{mean}}$, with its rings outside the band of the nine lower orbits, at $F_{\max}$ = 0.303 on the sun-synchronous ones.
- **Descent in all eight coordinates.** Four descents of $F_{\mathrm{mean}}$, two of them from random starts, end at three points: twice at the minimum in $M$, once at the minimum in the pole–triangle family, and once at a configuration with latitudes +65.1°, −3.2°, −19.4°, −19.4° and $F_{\mathrm{mean}}$ = 0.19406.
- **Descent of $F_{\max}$ outside the family.** `numerics/conformal/checks/occupancy_fleet_maximum_descent_check.py` minimizes $t$ subject to $\sqrt{\mathcal{V}_j} ≤ t$ for the twelve orbits, by sequential quadratic programming in the seven coordinates that remain when one longitude is held fixed, from 22 starts: two points of the curve of §6, the best four end points of the search for $F_{\max}$ of `report.md` §7.2, eight displacements of the member of §6 by random amounts and eight random configurations. Of the 22 descents, 13 end at one configuration up to rotation and reflections, with the cone points (54.76°, 0°), (8.12°, 141.46°), (−8.12°, −112.89°) and (−54.76°, 28.57°) in (latitude, longitude), $F_{\max}$ = 0.193659 and $F_{\mathrm{mean}}$ = 0.177721; the orbits at 50.2842° and 97.6808° attain the maximum. The value is 0.000175 below the minimum in $M$, and a midpoint rule on 1440 by 2880 nodes agrees with it within $2 \times 10^{-5}$. It is an upper bound of the minimum of $F_{\max}$ and proves no minimum; the other descents end at higher values.
- **The eleven orbits of 2026-10-15**, without the one at 38.0175°: the minimum of $F_{\mathrm{mean}}$ in $M$ is 0.17333 at $α$ 58.57°, $β$ 57.52°, and the minimum of $F_{\max}$ in $M$ is the same as for twelve.
- **A reference from single orbits.** The smallest known value of $\sqrt{\mathcal{V}_j}$ for each orbit is the Mercator limit for the nine lower orbits, 0.0833 to 0.1567, and the minimum of the two-ring family for the three others, 0.1850; the mean is 0.12400. It is a lower bound of $F_{\mathrm{mean}}$ as far as the single values are lower bounds, which is proved for the nine orbits below 51.15° (`identification.md`). No one configuration attains it.

## 8. Evaluation

`formalization/fleet-optimum/` holds the programs. `orbits.py` evaluates $\mathcal{V}_s$, its gradient and its Hessian in the eight coordinates at a member of $M$, by §2 and §3, in ball arithmetic at 104 bits (Arb, through python-flint), for a point or for a box of $(t_c, β)$; the phase is cut at the ordinates of the cone points, each piece is integrated by a Gauss–Legendre rule with 28 nodes on panels, and the error of the rule is bounded through a bound of the integrand on a complex disk around the panel, with bisection until the bound holds. `check_fleet.py` reads the inclinations as decimal strings, verifies the two contractions with a preconditioner from the midpoint Jacobian, encloses the variances at the zero by the mean-value theorem, and checks the pivots, the gaps to the other orbits and the two second derivatives along the curve.

## 9. Validation

Runs of 2026-12-07 with Python 3.13.18, python-flint 0.9.0, NumPy 2.5.3, SciPy 1.18.1.

- **Replay.** `check_fleet.py` ends with `PASS` in 8 s, with output identical to `certificate.log` apart from the version and time lines; `floating.py` reproduces `floating.log`.
- **By hand.** The variance of §2, the terms of §3, the action of the reflections and the fixed displacements of §4, the Hessian of $F_{\mathrm{mean}}$, the argument for the maximum within $M$, and the second derivative along the curve of §6.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_fleet_optimum_check.py` uses the general evaluation of the variance of `numerics/conformal/checks/occupancy_collision_check.py`, which takes nothing from the programs of the replay, and central differences. It computes no enclosure.

| quantity | ball arithmetic | binary64, central differences |
|---|---|---|
| $F_{\mathrm{mean}}$ at the minimum | 0.17236352 ± 6.1e-9 | 0.17236352 |
| gradient of $F_{\mathrm{mean}}$ in eight coordinates | zero in $M$ by the contraction | below 5e-7 in each coordinate |
| Hessian of $F_{\mathrm{mean}}$ on the slice | seven positive pivots, smallest 0.01300 | eigenvalues 0.00827, 0.0908, 0.1233, 0.2014, 0.2678, 0.5626, 0.6477; `floating.py` gives the same seven |
| the same in eight coordinates | | one eigenvalue $10^{-6}$, the rotation, and seven from 0.0237 to 0.6477 |
| the four largest standard deviations at the member of §6 | 0.19383360, 0.19383360, 0.19381312, 0.19365734 | the same to 8 digits |
| $ω$ | 0.1108622 ± 6.8e-8 | 0.1108624 and 0.1108628 from the two components of the gradient |
| second derivatives on the line, 50.2842° and 97.6808° | 0.0078269, −0.006028 | 0.007827, −0.006028 |
| second derivatives on the curve | −0.0068438, −0.004199 | −0.006844, −0.004199 |
| Hessian of $\mathcal{W}$ in eight coordinates | | one negative eigenvalue, −0.00167 |
| change of $F_{\max}$ at $a$ = 0.02, ±0.01, 0.005 | | −2.16e-6, −5.41e-7, −1.35e-7 |

The enclosures of §5 and §6 rest on the one program in ball arithmetic.

## 10. Scope and open items

All statements of §5 and §6 concern the twelve inclinations of the file, four cone points of weight $\frac{1}{2}$ and the occupancy measures. They hold for those numbers; another fleet needs another run.

- **Proved:** the variance of the family in both cases; the stationarity claim; the reduction of the two theorems of §6 to the enclosures.
- **Resting on one program, in ball arithmetic:** the zero of §5, its uniqueness in the box and the pivots; the zero of §6, the gaps, the pivots and the two second derivatives.
- **Numerical:** §7 and the right column of the table of §9.

Not addressed:

- The global minimizers of $F_{\mathrm{mean}}$ and of $F_{\max}$ over p2 configurations. The descents of §7 are few, and no lower bound for a fleet is proved beyond the one from single orbits.
- Whether $F_{\max}$ has a local minimum among all p2 configurations at the end point of the descents of §7, which lies off the family $M$, and the exact amount by which it improves on 0.19383360; the value 0.193659 is numerical.
- A second enclosure of §5 and §6 by a separately written program.
- The dependence of the two configurations on the fleet, and the track measure in place of the occupancy measure, for which `report.md` §7.2 compares the two searches for $F_{\mathrm{mean}}$.
