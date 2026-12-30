# Occupancy-weighted covariance kernel: reduction to one dimension

Companion note to `report.md`, 2026-12-03. It extends `area-covariance-kernel.md` from the area measure to the occupancy measure of an orbit, the long-run fraction of time its ground track spends in each region (an occupation measure, in the terminology of probability), and more generally to any probability measure on the sphere that is symmetric about the Earth's axis. The covariance kernel of the Green's function is reduced from a two-dimensional integral to one-dimensional integrals of elementary functions and a dilogarithm, and the result is checked against the numerical pipeline of the report. Sections 1 to 8 are these foundations, and §9 treats one pair term. Companion notes continue from here, and `index.md` lists all of them in its table of dependence. The four nearest are these: `kernel-diagonal.md`, on the diagonal of the kernel as a function of latitude, depends on §1 to §5 and §8 of this note; `configuration-theory.md`, on arrangements of cone points, depends on this note and on the diagonal note; `two-ring-family.md`, on the two-ring family of p2 configurations, continues the latter; and `closure.md`, on configurations with coincident cone points, uses §3 to §5, §8 and §9 of this note. None of them identifies a globally optimal configuration for an orbit or a fleet.

## Result

Let $z$ be the Earth's axis. For a point $p$ write $x = p·z$ and $λ$ for its longitude; for a cone point $a$ write $y_a = a·z$ and $λ_a$. Let $μ$ be a probability measure of the form $dμ = dρ(x)\,\frac{dλ}{2π}$, and $G(p, a) = \frac{1}{4π} \ln(2 - 2\,p·a)$. With

$$C_a(x) = 1 - x y_a + \lvert x - y_a \rvert, \qquad r_a(x) = \frac{\sqrt{(1 - x^2)(1 - y_a^2)}}{C_a(x)},$$

the kernel $K_μ(a, b) = 16π^2 \operatorname{Cov}\nolimits_μ[G(\cdot, a), G(\cdot, b)]$ is

$$K_μ(a, b) = \operatorname{Cov}\nolimits_ρ[\ln C_a, \ln C_b] + 2 \int \operatorname{Re} \mathrm{Li_2}\!\big(r_a r_b\,e^{\mathrm{i}(λ_a - λ_b)}\big)\,dρ(x).$$

The first term, the zonal term, is the covariance of the means around each parallel, which are functions of latitude alone. The second, the azimuthal term, is the mean over latitude of the covariances around each parallel, where azimuth is the angle about the Earth's axis, that is, longitude. For a configuration $A$ with $α_j = 1 - 1/e_j$,

$$σ_μ(k_A)^2 = \frac{1}{4} \sum_{j,l} α_j α_l\,K_μ(A_j, A_l).$$

For the occupancy measure $μ_i$ of a circular orbit of inclination $i$, $x = \sin i\,\sin u$ with $u$ uniform. For an equatorial orbit the kernel is closed:

$$K_{μ_0}(a, b) = 2 \operatorname{Re} \mathrm{Li_2}\!\big(e^{-\lvert η_a \rvert - \lvert η_b \rvert + \mathrm{i}(λ_a - λ_b)}\big), \qquad η_a = \operatorname{artanh} y_a.$$

For cone points at the poles it is closed at every inclination. With $ι = \min(i, 180° - i)$ and $q = \tan(ι/2)$,

$$K_{μ_i}(z, z) = 2\,\mathrm{Li_2}(q^2), \qquad K_{μ_i}(z, -z) = 2\,\mathrm{Li_2}(-q^2), \qquad σ_{μ_i}(k_{\mathrm{Mercator}}) = \sqrt{\tfrac{1}{2}\,\mathrm{Li_2}(q^4)},$$

derived in §8. `kernel-diagonal.md` classifies the diagonal $K_{μ_i}(a, a)$ as a function of latitude: its stationary latitudes, the two inclinations $ι_\ast ≈ 21.79°$ and $ι_{\mathrm{g}} ≈ 62.61°$ at which its shape and the place of its minimum change, and its extremes.

A pair term $K_μ(a, b)$ of two cone points at fixed latitudes off the poles is, for an axisymmetric $μ$ without atoms at the poles, strictly decreasing in the longitude difference on $(0, π)$ and strictly convex in its cosine. Its mixed derivative in the two latitudes is $\mathbb{E}[ε_a ε_b\,\mathcal{P}_R] - m_a m_b$ (§9). What follows for arrangements of cone points, the optimal longitudes on one parallel and the local stability of Peirce's square, is in `configuration-theory.md`.

The reduction and these closed forms are proved. For general inclination and general points the kernel is evaluated by one-dimensional quadrature; it reproduces the occupancy values of `report.md` §7.2.

## 1. Setting

- Unit sphere, normalized area measure, $Δ_g = \operatorname{div} \operatorname{grad}$, Green's function $G(p, a) = \frac{1}{4π} \ln(2 - 2\,p·a)$, as in `area-covariance-kernel.md`.
- Cone points $A_j$ of orders $e_j$, $α_j = 1 - 1/e_j$, $w_j = 2π α_j$, $\sum_j w_j = 4π$, and $\ln k_A = -\sum_j w_j\,G(\cdot, A_j) + C$.
- For a probability measure $μ$ with $G(\cdot, a) ∈ L^2(μ)$ for the cone points concerned, $H_μ(a, b) = \operatorname{Cov}\nolimits_μ[G(\cdot, a), G(\cdot, b)]$ and $σ_μ(k_A)^2 = \sum_{j,l} w_j w_l\,H_μ(A_j, A_l)$. This note works with $K_μ = 16π^2 H_μ$ and $L_a = 4π\,G(\cdot, a) = \ln(2 - 2\,p·a)$.
- $\mathrm{Li_2}(w) = \sum_{n ≥ 1} w^n / n^2$, absolutely convergent on the closed unit disk, boundary included.

## 2. The occupancy measure

Under the ideal circular-orbit model the argument of latitude $u$ and the longitude $λ$ are independent and uniform, and $x = s \sin u$ with $s = \sin i$. Hence

$$dμ_i = dρ_i(x)\,\frac{dλ}{2π}, \qquad dρ_i(x) = \frac{\mathbf{1}_{\lvert x \rvert < s}}{π \sqrt{s^2 - x^2}}\,dx,$$

and $ρ_0 = δ_0$ for an equatorial orbit: the law of $x$ collapses to a point, while $μ_0$ itself is the uniform measure on the equator. The area measure has $dρ_{\mathrm{area}} = dx / 2$ on $[-1, 1]$. Even a polar orbit, $s = 1$, has the arcsine density and is not the area measure.

$μ_i$ is the image of the uniform measure on the torus of phases (argument of latitude, longitude of the node in the Earth-fixed frame) under the ground-track map. The orbit moves on this torus at constant rates, the nodal rate being the difference of the RAAN drift and the Earth's rotation. When the two rates are incommensurate the flow is uniquely ergodic, and time averages of continuous functions converge to their $μ_i$-average for every initial phase. $\ln k$ is not continuous, but it belongs to $L^2(μ_i)$ (§4), so $\ln k$ and $(\ln k)^2$ are both integrable. Birkhoff's theorem applied to the two gives convergence of the time mean and the time mean square, and hence of the variance and standard deviation along the track, to their values under $μ_i$ for almost every initial phase. Convergence for every initial phase and the error of a finite window are not established. With commensurate rates the track closes and its time average depends on the phase. A finite SGP4 track is an empirical measure and only approximates $μ_i$.

## 3. Fourier decomposition in longitude

$p·a = x y_a + \sqrt{(1 - x^2)(1 - y_a^2)}\,\cos(λ - λ_a)$, so

$$L_a = \ln\big[2\,\big(A_a - B_a \cos(λ - λ_a)\big)\big], \qquad A_a = 1 - x y_a, \quad B_a = \sqrt{(1 - x^2)(1 - y_a^2)}.$$

Since $A_a^2 - B_a^2 = (x - y_a)^2$, put $C_a = A_a + \lvert x - y_a \rvert$ and $r_a = B_a / C_a ∈ [0, 1]$. Then $C_a^2 + B_a^2 = 2 A_a C_a$, which gives, for every angle $θ$,

$$2\,(A_a - B_a \cos θ) = C_a\,\lvert 1 - r_a e^{\mathrm{i}θ} \rvert^2,$$

and with $\ln \lvert 1 - r e^{\mathrm{i}θ} \rvert = -\sum_{n ≥ 1} r^n \cos(nθ) / n$,

$$L_a = \ln C_a - 2 \sum_{n=1}^{\infty} \frac{r_a^n}{n} \cos\big(n\,(λ - λ_a)\big).$$

For $r_a < 1$ the series converges absolutely. $r_a = 1$ happens only on the parallel of the cone point, $x = y_a$ with $\lvert y_a \rvert < 1$; there $C_a = 1 - y_a^2$, the sum of the cosine terms converges in $L^2$ in longitude to $\ln\big(2 - 2 \cos(λ - λ_a)\big)$, whose singularity is logarithmic, and $L_a = \ln(1 - y_a^2) + \ln\big(2 - 2 \cos(λ - λ_a)\big)$. A polar cone point has $B_a = 0$, so $r_a = 0$ and $L_a = \ln C_a = \ln\big(2\,(1 - x y_a)\big)$ does not depend on longitude.

## 4. The kernel

By the series, the mean of $L_a$ around a parallel is $\mathbb{E}_λ[L_a \mid x] = \ln C_a(x)$. Orthogonality of the cosines,

$$\mathbb{E}_λ\big[\cos m(λ - λ_a)\,\cos n(λ - λ_b)\big] = \tfrac{1}{2}\,δ_{mn} \cos\big(m\,(λ_a - λ_b)\big),$$

gives the covariance around a parallel:

$$\operatorname{Cov}\nolimits_λ[L_a, L_b \mid x] = 2 \sum_{n=1}^{\infty} \frac{(r_a r_b)^n}{n^2} \cos\big(n\,(λ_a - λ_b)\big) = 2 \operatorname{Re} \mathrm{Li_2}\!\big(r_a r_b\,e^{\mathrm{i}(λ_a - λ_b)}\big).$$

The law of total covariance, $\operatorname{Cov}\nolimits_μ = \operatorname{Cov}\nolimits_ρ$ of the conditional means plus $\mathbb{E}_ρ$ of the conditional covariances, gives the kernel stated in the Result section, with its zonal and azimuthal terms. It holds for every measure $dρ(x)\,\frac{dλ}{2π}$ under which $\ln C_a$ and $\ln C_b$ have finite second moments; the dilogarithm term is bounded by $π^2/3$. For $μ_i$ and for the area measure this condition holds for all cone points: $\ln C_a$ is bounded unless $a$ is a pole, and for a polar cone point $\ln C_a = \ln\big(2\,(1 \mp x)\big)$ has a logarithmic singularity at the pole, square-integrable against both densities. A measure with an atom at a pole needs separate treatment when a cone point sits there.

For a whole configuration the double sum can be taken inside the integral. With the zonal mean $m_A(x) = -\sum_j \frac{α_j}{2} \ln C_{A_j}(x)$ and the variance around the parallel $v_A(x) = \frac{1}{2} \sum_{j,l} α_j α_l \operatorname{Re} \mathrm{Li_2}\big(r_{A_j} r_{A_l} e^{\mathrm{i}(λ_j - λ_l)}\big)$,

$$σ_μ(k_A)^2 = \operatorname{Var}\nolimits_ρ[m_A] + \mathbb{E}_ρ[v_A].$$

## 5. Mercator coordinate

For non-polar points put $η = \operatorname{artanh} x$ and $η_a = \operatorname{artanh} y_a$, the Mercator ordinates. Then

$$C_a = \big(1 + \max(x, y_a)\big)\big(1 - \min(x, y_a)\big), \qquad r_a = e^{-\lvert η - η_a \rvert}, \qquad \ln C_a = \lvert η - η_a \rvert - \ln\cosh η - \ln\cosh η_a.$$

The argument of the dilogarithm is $\exp\big(-\lvert η - η_a \rvert - \lvert η - η_b \rvert + \mathrm{i}(λ_a - λ_b)\big)$. Its modulus equals $e^{-\lvert η_a - η_b \rvert}$ for $η$ between the two cone-point latitudes and decays exponentially outside. A pair of cone points therefore interacts through its longitude difference most strongly on the parallels between them, and the occupancy density decides how much those parallels count.

Under $μ_i$ for a non-equatorial and non-polar orbit, write $ι = \min(i, 180° - i)$ for the effective inclination, $s = \sin ι$, and $β = \operatorname{artanh} s$ for the ordinate of the turning latitude, the highest latitude the track reaches, $\lvert φ \rvert = ι$. The ordinate $T$ of the orbit then has the density

$$h_i(T) = \frac{\operatorname{sech}^2 T}{π \sqrt{s^2 - \tanh^2 T}}, \qquad \lvert T \rvert < β.$$

For a cone point of ordinate $t$ put $f_t(T) = \lvert T - t \rvert - \ln\cosh T$, so that $\ln C_a = f_t(T) - \ln\cosh t$ and the zonal term of the kernel is $\operatorname{Cov}[f_{t_a}, f_{t_b}]$.

## 6. Special cases

**Area measure.** With $dρ = dx/2$ the kernel is the same covariance as in `area-covariance-kernel.md`, so $K_{\mathrm{area}}(a, b) = \mathrm{Li_2}\big(\frac{1 + a·b}{2}\big) + 1 - \frac{π^2}{6}$. The two expressions look different, one a function of $a·b$ alone and the other an integral over $x$; their numerical agreement (§11) checks the algebra and the implementation.

**Equatorial orbit.** $ρ_0 = δ_0$, so the zonal term vanishes and $r_a(0) = \sqrt{(1 - \lvert y_a \rvert)/(1 + \lvert y_a \rvert)} = e^{-\lvert η_a \rvert}$, with $r_a = 0$ for a polar cone point. This gives the closed form of the Result section. For Peirce's four points on the equator, $r = 1$ and the longitude differences are multiples of 90°. With $\mathrm{Li_2}(1) = \frac{π^2}{6}$, $\operatorname{Re} \mathrm{Li_2}(\mathrm{i}) = -\frac{π^2}{48}$ and $\mathrm{Li_2}(-1) = -\frac{π^2}{12}$,

$$σ_{μ_0}(k_{\mathrm{Peirce}})^2 = \frac{1}{16} \cdot 2\left(4 \cdot \frac{π^2}{6} - 8 \cdot \frac{π^2}{48} - 4 \cdot \frac{π^2}{12}\right) = \frac{π^2}{48},$$

that is $σ = π / (4\sqrt{3})$, the value obtained directly in `report.md` §3.3.

## 7. Properties

- **Invariants.** $K_μ(a, b)$ depends on $y_a$, $y_b$ and $λ_a - λ_b$, equivalently on $a·z$, $b·z$ and $a·b$. It is invariant under rotation about the axis, under $λ \mapsto -λ$, under exchange of $a$ and $b$, and, when $ρ$ is symmetric in $x$, under reflection in the equator.
- **Positive semidefinite.** $K_μ(x_j, x_l)$ is a covariance matrix. Each of the two terms can be negative for a pair: under the area measure both are negative for an antipodal pair, and for the pair (20°, 10°), (−30°, 80°) under $μ_{45°}$ the zonal term is −0.140 and the azimuthal term +0.165.
- **The diagonal depends on latitude.** Under the area measure $K(a, a) = 1$ everywhere. Under an occupancy measure it varies with the latitude of the cone point:

| latitude of a | 0° | 30° | 45° | 60° | 90° |
|---|---|---|---|---|---|
| K(a, a) under μ_45° | 1.037 | 1.174 | 1.169 | 0.642 | 0.359 |
| K(a, a) under μ_82.6° | 0.719 | 0.854 | 1.046 | 1.367 | 2.039 |

Self-terms and pair terms therefore both depend on how a configuration is oriented, which the area theory never sees. The entries at 90° are $2\,\mathrm{Li_2}(\tan^2(ι/2))$ (§8); the dependence on latitude is worked out in `kernel-diagonal.md`.

## 8. Poles: the antipodal pair and Mercator

Let $s = \sin i$, $ι = \min(i, 180° - i)$ the effective inclination, and $q = \tan\frac{ι}{2} = \frac{s}{1 + \sqrt{1 - s^2}}$. For a cone point at the north pole, $L_z = \ln 2 + \ln(1 - x)$ with $x = s \sin u$; shifting the uniform phase, $K_{μ_i}(z, z) = \operatorname{Var}\nolimits_u[\ln(1 - s \cos u)]$. From $1 + q^2 = 2 / (1 + \sqrt{1 - s^2})$ and $2q / (1 + q^2) = s$,

$$1 - s \cos u = \frac{1 + \sqrt{1 - s^2}}{2}\,\lvert 1 - q e^{\mathrm{i}u} \rvert^2, \qquad \ln(1 - s \cos u) = c_i - 2 \sum_{m=1}^{\infty} \frac{q^m}{m} \cos(mu),$$

with a constant $c_i$ and convergence in $L^2$ in $u$ also at $q = 1$. Parseval's identity gives

$$K_{μ_i}(z, z) = K_{μ_i}(-z, -z) = 2\,\mathrm{Li_2}(q^2).$$

For the south pole $L_{-z} = \ln 2 + \ln(1 + x)$, the phase shifted by $π$, whose coefficients carry the factor $(-1)^m$:

$$K_{μ_i}(z, -z) = 2\,\mathrm{Li_2}(-q^2).$$

For $ι > 0$ this covariance is negative. The correlation of $L_z$ and $L_{-z}$ is $\mathrm{Li_2}(-q^2) / \mathrm{Li_2}(q^2)$; it tends to −1 as $ι \to 0$ and equals $-\frac{1}{2}$ on a polar orbit. At $ι = 0$ both variances vanish and the correlation is undefined.

**Mercator.** Mercator's $\ln k = -\frac{1}{2} \ln(1 - x^2) = \ln 2 - \frac{1}{2} (L_z + L_{-z})$ is the quadratic form with weight $α = 1$ at each pole. These are the cylindrical ends of `report.md` §3.1, outside the four signatures of finite order. With the duplication identity $\mathrm{Li_2}(w) + \mathrm{Li_2}(-w) = \frac{1}{2} \mathrm{Li_2}(w^2)$,

$$σ_{μ_i}(k_{\mathrm{Mercator}})^2 = \tfrac{1}{4}\big(2 K_{μ_i}(z, z) + 2 K_{μ_i}(z, -z)\big) = \mathrm{Li_2}(q^2) + \mathrm{Li_2}(-q^2) = \tfrac{1}{2}\,\mathrm{Li_2}(q^4), \qquad σ_{μ_i}(k_{\mathrm{Mercator}}) = \sqrt{\tfrac{1}{2}\,\mathrm{Li_2}\big(\tan^4\tfrac{ι}{2}\big)}.$$

It is $π / (2\sqrt{3})$ on a polar orbit and $ι^2 / (4\sqrt{2})$ to leading order near the equator. The formula concerns the scale factor under $μ_i$; the dispersion measured on a finite track differs by the ground-speed term and the sampling.

| ι [°] | 0 | 15 | 30 | 45 | 60 | 75 | 82.6 | 87 | 90 |
|---|---|---|---|---|---|---|---|---|---|
| K(z, z) | 0 | 0.034816 | 0.146257 | 0.359109 | 0.732426 | 1.421137 | 2.038942 | 2.602163 | 3.289868 |
| K(z, −z) | 0 | −0.034516 | −0.141095 | −0.329452 | −0.618066 | −1.038620 | −1.317945 | −1.505088 | −1.644934 |
| σ of Mercator | 0 | 0.012256 | 0.050801 | 0.121772 | 0.239124 | 0.437332 | 0.600415 | 0.740633 | 0.906900 |

Each self-term is of second order in $ι$, the negative pair term cancels that order, and the variance of the configuration is of fourth order. A configuration cannot be judged from its diagonal entries.

## 9. Pair terms

The diagonal of the kernel is the subject of `kernel-diagonal.md`. This section treats one pair term $K_μ(a, b)$, mainly as a function of the longitude difference at fixed latitudes, for any axisymmetric $μ$ without atoms at the poles and with the moment condition of §4; its last part gives the mixed derivative in the two latitudes under $μ_i$. Both cone points are off the poles, with Mercator ordinates $t_a$, $t_b$; $λ_{ab} = λ_a - λ_b$; and $R = r_a r_b = e^{-\lvert T - t_a \rvert - \lvert T - t_b \rvert}$ (§5), so $0 < R ≤ e^{-\lvert t_a - t_b \rvert} ≤ 1$. By §4,

$$K_μ(a, b) = \operatorname{Cov}\nolimits_ρ[\ln C_a, \ln C_b] + \mathbb{E}\,Φ_R(λ_{ab}), \qquad Φ_R(θ) = 2 \operatorname{Re} \mathrm{Li_2}(R e^{\mathrm{i}θ}) = 2 \sum_{n ≥ 1} \frac{R^n \cos(nθ)}{n^2}.$$

The zonal term and the diagonal entries do not depend on longitude. A cone point at a pole has $R = 0$ in all its pairs, and its longitude is immaterial.

**Derivatives in the angle.** For $0 < R < 1$, with $N = 1 - 2R \cos θ + R^2$,

$$Φ_R' = -2 \arctan\frac{R \sin θ}{1 - R \cos θ}, \qquad Φ_R'' = \frac{2R\,(R - \cos θ)}{N}, \qquad Φ_R''' = \frac{2R\,(1 - R^2) \sin θ}{N^2},$$

from the series, $\sum_n R^n e^{\mathrm{i}nθ}/n = -\ln(1 - R e^{\mathrm{i}θ})$. On $0 < θ < π$ the first is negative, with minimum $-2 \arcsin R$, the third is positive, and the second changes sign once, at $θ = \arccos R$. For $R = 1$, $Φ_1 = \frac{π^2}{3} - πθ + \frac{θ^2}{2}$ on $[0, π]$. On compact subsets of $(0, π)$ all three are bounded uniformly in $R ∈ [0, 1]$, so they may be averaged.

*Claim.* On $0 < λ_{ab} < π$: $\partial_{λ_{ab}} K_μ < 0$, and $\partial_{λ_{ab}}^3 K_μ > 0$ if $R < 1$ with positive probability. If $t_a ≠ t_b$,

$$\partial_{λ_{ab}}^2 K_μ\big\rvert_{λ_{ab} = 0} = -2\,\mathbb{E}\frac{R}{1 - R} < 0, \qquad \partial_{λ_{ab}}^2 K_μ\big\rvert_{λ_{ab} = π/2} = 2\,\mathbb{E}\frac{R^2}{1 + R^2} > 0, \qquad \partial_{λ_{ab}}^2 K_μ\big\rvert_{λ_{ab} = π} = 2\,\mathbb{E}\frac{R}{1 + R} > 0,$$

and the curvature in $λ_{ab}$ has exactly one zero $λ_\ast$, with $\arccos(e^{-\lvert t_a - t_b \rvert}) ≤ λ_\ast < \frac{π}{2}$.

*Proof.* Signs under the expectation. For $t_a ≠ t_b$, $R$ is bounded away from 1, the formulas extend to $λ_{ab} = 0$, and the curvature is strictly increasing in $λ_{ab}$, negative at 0 and positive at $\frac{π}{2}$. For $λ_{ab} < \arccos(\sup R)$ every $Φ_R''(λ_{ab})$ is negative. ∎

A pair term is smallest when the two cone points are on opposite meridians, and it is concave in $λ_{ab}$ for nearby longitudes and convex beyond $λ_\ast$. It is not convex in the angle.

**Convexity in the cosine.** Put $c = \cos θ$ and $\mathcal{F}_R(c) = Φ_R(\arccos c)$. Integrating $\frac{d}{dr}\,2 \operatorname{Re} \mathrm{Li_2}(r e^{\mathrm{i}θ}) = -\frac{1}{r} \ln\lvert 1 - r e^{\mathrm{i}θ} \rvert^2$,

$$\mathcal{F}_R(c) = -\int_0^{R} \frac{\ln(1 - 2rc + r^2)}{r}\,dr, \qquad \mathcal{F}_R^{(n)}(c) = 2^n (n - 1)! \int_0^{R} \frac{r^{n-1}}{(1 - 2rc + r^2)^n}\,dr \quad (n ≥ 1,\ -1 < c < 1).$$

Every derivative of positive order is positive, and the same holds for $\mathcal{F}(c) = \mathbb{E}\,\mathcal{F}_R(c)$, which is continuous on $[-1, 1]$. The derivatives are finite at $c = -1$ and may diverge at $c = 1$. So a pair term is strictly increasing and strictly convex in the cosine of the longitude difference, that is, in the inner product of the unit vectors $\mathbf{u}_a = (\cos λ_a, \sin λ_a)$, $\mathbf{u}_b$ in the plane.

**Two cone points on one parallel.** Take $μ_i$ for a non-equatorial and non-polar orbit and $t_a = t_b = t$ with $\lvert t \rvert < β$. Then $R = e^{-2\lvert T - t \rvert}$ reaches 1 on the parallel itself, and with $1 - \frac{1 - R^2}{N} = Φ_R''$,

$$\partial_{λ_{ab}}^2 K_{μ_i} = 1 - \int \frac{1 - R^2}{(1 - R)^2 + 2R\,(1 - \cos λ_{ab})}\,h_i(T)\,dT.$$

*Claim.* As $λ_{ab} \downarrow 0$,

$$\partial_{λ_{ab}}^2 K_{μ_i} = -2 h_i(t) \ln\frac{1}{λ_{ab}} + O(1), \qquad \partial_{λ_{ab}} K_{μ_i} = -2 h_i(t)\,λ_{ab} \ln\frac{1}{λ_{ab}} + O(λ_{ab}), \qquad K_{μ_i}(λ_{ab}) - K_{μ_i}(0) = -h_i(t)\,λ_{ab}^2 \ln\frac{1}{λ_{ab}} + O(λ_{ab}^2).$$

*Proof.* Put $u = T - t$. On a fixed interval $\lvert u \rvert < η$ inside the band the integrand is $\frac{4\lvert u \rvert}{4u^2 + λ_{ab}^2}\,(1 + O(\lvert u \rvert + λ_{ab}^2))$, and the correction integrates to $O(1)$ uniformly in small $λ_{ab}$; replacing $h_i(T)$ by $h_i(t)$ changes the integral by $O(1)$, $h_i$ being Lipschitz there; outside the interval the denominator is bounded below. And $\int_{-η}^{η} \frac{4\lvert u \rvert}{4u^2 + λ_{ab}^2}\,du = \ln\frac{4η^2 + λ_{ab}^2}{λ_{ab}^2} = 2 \ln\frac{1}{λ_{ab}} + O(1)$. The first derivative tends to 0 with $λ_{ab}$ by dominated convergence, and the other two statements follow by integration. ∎

As a function of the longitude difference the pair term is continuously differentiable at coincidence and has no second derivative there. The curvature tends to $-\infty$ at 0, is positive at $\frac{π}{2}$ and is increasing, so it again has exactly one zero. On a parallel outside the closed band $R$ is bounded away from 1 and the first claim of this section applies with $λ_\ast > 0$. A parallel at the turning latitude is not covered here; it is treated in `closure.md`. For an equatorial orbit and the equator, $R = 1$ and $K = \frac{π^2}{3} - πλ_{ab} + \frac{λ_{ab}^2}{2}$, convex throughout with a corner at 0.

**Mixed derivative in the latitudes.** Take $μ_i$ for a non-equatorial and non-polar orbit and write the kernel as $K(t_a, t_b, λ_{ab})$. Let $ε_a = \operatorname{sgn}(t_a - T)$, $m_a = \mathbb{E}\,ε_a$, and

$$\mathcal{P}_R(θ) = \frac{1 - R^2}{1 - 2R \cos θ + R^2} = 1 - Φ_R''(θ).$$

*Claim.* For two cone points that do not coincide,

$$\partial_{t_a} \partial_{t_b} K = \mathbb{E}\big[ε_a ε_b\,\mathcal{P}_R(λ_{ab})\big] - m_a m_b.$$

*Proof.* $\partial_t f_t = \operatorname{sgn}(t - T)$ gives $\partial_{t_a} \partial_{t_b} \operatorname{Cov}[f_{t_a}, f_{t_b}] = \operatorname{Cov}[ε_a, ε_b] = \mathbb{E}[ε_a ε_b] - m_a m_b$. For the azimuthal term, $\partial_{t_a} R = -ε_a R$, so $\partial_{t_a} Φ_R = 2 ε_a \operatorname{Re} \ln(1 - R e^{\mathrm{i}λ_{ab}})$ and $\partial_{t_b} \partial_{t_a} Φ_R = 2 ε_a ε_b \operatorname{Re} \frac{R e^{\mathrm{i}λ_{ab}}}{1 - R e^{\mathrm{i}λ_{ab}}} = ε_a ε_b\,(\mathcal{P}_R - 1)$. For points that do not coincide $1 - R e^{\mathrm{i}λ_{ab}}$ is bounded away from 0 locally, and the law of $T$ has no atom, so the differentiations pass under the expectation. ∎

With $\bar{t} = \frac{1}{2} (t_a + t_b)$ and $d = \frac{1}{2} \lvert t_a - t_b \rvert$, $R = e^{-2 \max(\lvert T - \bar{t} \rvert,\,d)}$ and $ε_a ε_b = -1$ exactly for $T$ between the two ordinates: the mixed derivative is the mean of $\mathcal{P}_R$ outside that interval, minus $\mathbb{P}(\lvert T - \bar{t} \rvert < d)\,\mathcal{P}_{e^{-2d}}(λ_{ab})$, minus $m_a m_b$. The three parts have different signs and no sign holds in general. The pure second derivatives $\partial_{t_a}^2 K$ carry in addition the terms from the moving sign change; they are not needed in this note.

*Claim.* For a pair at opposite ordinates on opposite meridians, $t_a = -d$, $t_b = d > 0$, $λ_{ab} = π$, with $p = \mathbb{P}(\lvert T \rvert < d)$,

$$\partial_{t_a} \partial_{t_b} K = \mathbb{E}\big[\tanh \lvert T \rvert;\ \lvert T \rvert > d\big] - p \tanh d + p^2 ≥ (p - \tanh d)^2 + \tanh d\,(1 - \tanh d) > 0.$$

*Proof.* $\mathcal{P}_R(π) = \frac{1 - R}{1 + R} = \tanh\max(\lvert T \rvert, d)$, $m_a = -p$ and $m_b = p$. On $\lvert T \rvert > d$, $\tanh \lvert T \rvert ≥ \tanh d$. ∎

## 10. Evaluation

`numerics/conformal/checks/occupancy_kernel.py` evaluates the kernel and $σ_μ(k_A)$.

- The integration variable is $u$ with $x = s \sin u$, $u ∈ [-\frac{π}{2}, \frac{π}{2}]$, weight $du/π$ for occupancy. This removes the arcsine singularity of $ρ_i$ at the turning latitude. The area measure uses $s = 1$ with weight $\cos u\,du/2$.
- The interval is split where $x$ crosses a cone-point latitude, since $\lvert x - y_a \rvert$ and $r_a$ have kinks there.
- Each half of the interval is integrated in the distance $v$ from its end, with $1 \mp x$ formed as $(1 - s) + 2 s \sin^2(v/2)$. Points arbitrarily close to a pole then stay distinct from a polar cone point, where $\ln C_a$ is singular; no floor is applied to the argument of a logarithm.
- $\mathrm{Li_2}(w)$ is `scipy.special.spence(1 - w)` for complex $w$, checked against the series and against $\operatorname{Re} \mathrm{Li_2}(e^{\mathrm{i}θ}) = \frac{π^2}{6} - \frac{π θ}{2} + \frac{θ^2}{4}$ on the boundary.
- Adaptive Gauss–Kronrod quadrature (`quad_vec`) with absolute and relative tolerance 1e-12.

## 11. Validation

`numerics/conformal/checks/occupancy_kernel_check.py` writes `occupancy_kernel_check.log`. Points are recorded there as (latitude, longitude).

| check | result |
|---|---|
| complex dilogarithm against 20000 terms of the series at three points; boundary formula at six angles | within 2.6e-15; 8.9e-16 |
| identity $2(A - B\cos θ) = C\lvert 1 - r e^{\mathrm{i}θ} \rvert^2$ and the Fourier series, 2000 random $(x, y, θ)$ | 2.2e-15; 2.1e-13 |
| area measure against the closed form, seven pairs with $a·b$ from −1 to 1, including a polar cone point, a diagonal entry and a pair 0.01° apart | within 6.7e-16 |
| equatorial orbit against quadrature in longitude, six pairs including diagonal, antipodal and polar cases | within 2.8e-13 |
| Peirce under $μ_0$ against $π/(4\sqrt{3})$ | 12 decimals |
| general inclination against a two-dimensional midpoint rule with 1440 × 2880 nodes: generic pairs | within 6.6e-8 |
| same: pair 0.01° apart; cone point on the turning latitude; diagonal entry inside the band | 4.0e-6; 2.3e-7; 4.3e-6 |
| same: diagonal entry on the turning latitude; polar orbit with a polar cone point | 9.5e-5; 2.0e-4 |
| same: both cone points outside the occupancy band | 2.5e-16 |
| polar closed forms $2\,\mathrm{Li_2}(\pm q^2)$ of §8 and Mercator $\sqrt{\mathrm{Li_2}(q^4)/2}$ against the kernel quadrature at 14 inclinations from 0° to 135°, including 0.001°, 89.9°, 89.999° and 90° | within 2.7e-11, largest at 89.999°; within 8.0e-14 elsewhere |
| invariance under axial rotation, reflection, mirror and exchange, 40 random cases | within 5.6e-16 |
| smallest eigenvalue of the kernel matrix of 8 random points at 0°, 45°, 82.6°, 90° | positive in all four |

In the two rows with the largest differences the two-dimensional rule is the inaccurate side: its difference from the kernel roughly halves when the grid is refined from 720 × 1440 to 1440 × 2880, as expected of a midpoint rule at a logarithmic singularity on a density that is itself singular.

**Pair terms.** `numerics/conformal/checks/occupancy_pair_check.py` writes `occupancy_pair_check.log` for §9; its checks of optimal longitudes are reported in `configuration-theory.md`.

| check | result |
|---|---|
| $Φ_R$ and its three derivatives against 4000 terms of the series, 200 random $(R, θ)$ | within 1.1e-15, 8.9e-16, 3.2e-14, 9.3e-13 |
| radial integrals for $\mathcal{F}_R^{(n)}$, $n = 1, 2, 3$, against central differences, 100 random $(R, c)$ | relative 1.4e-4 |
| $\partial_{λ_{ab}} K$, $\partial_{λ_{ab}}^2 K$ against differences of the kernel quadrature, and $\partial_{λ_{ab}}^3 K$ against differences of $\partial_{λ_{ab}}^2 K$; 7 pairs of distinct latitudes at 30°, 45°, 82.6°, 3 angles each | within 1.1e-6, 2.8e-7, 7.5e-6 with step 2e-3 |
| the same 7 pairs on $λ_{ab}$ = 2°, …, 178° | $\partial_{λ_{ab}} K < 0$ and $\partial_{λ_{ab}}^3 K > 0$ throughout; one sign change of the curvature |
| curvature at 0 and $π$ against $-2\,\mathbb{E}\frac{R}{1 - R}$ and $2\,\mathbb{E}\frac{R}{1 + R}$ | six decimals |
| inflection angle against its lower bound | 70.07° ≥ 66.15°, 62.86° ≥ 56.24°, 68.76° ≥ 62.35°, 66.43° ≥ 58.63°, 76.06° ≥ 70.94°, 88.37° ≥ 88.25°, 82.85° ≥ 61.02° |
| one parallel inside the band, 5 cases: $\partial_{λ_{ab}}^2 K + 2 h_i(t) \ln\frac{1}{λ_{ab}}$ at $λ_{ab} = 10^{-1}, \ldots, 10^{-5}$ | settles to a constant in each case, to six decimals from $10^{-4}$ on |

The ratios $\partial_{λ_{ab}} K / (λ_{ab} \ln\frac{1}{λ_{ab}})$ and $(K(λ_{ab}) - K(0)) / (λ_{ab}^2 \ln\frac{1}{λ_{ab}})$ approach $-2 h_i(t)$ and $-h_i(t)$ only at the rate $1 / \ln\frac{1}{λ_{ab}}$: for $ι = 45°$ and latitude 20°, where $-2 h_i = -0.908$, the first is −1.089 at $λ_{ab} = 10^{-2}$ and −0.981 at $10^{-5}$.

**Mixed derivative.** `numerics/conformal/checks/occupancy_square_check.py` writes `occupancy_square_check.log`; its first section checks the mixed derivative of §9.

| check | result |
|---|---|
| $\partial_{t_a} \partial_{t_b} K$ against mixed differences of the kernel quadrature, 8 cases, step 2e-3 | within 2.0e-6 |
| opposite ordinates on opposite meridians, 3 inclinations × 6 latitudes | mixed derivative positive, smallest 0.0006; never below the bound, and equal to it when the pair is outside the band |

**Occupancy values of the report.** For Peirce, Lee edge-up, Lee vertex-up, the oblique regular configuration and M* of `report.md` §7.2:

| configuration | fleet mean, kernel | fleet mean, 720 × 1440 quadrature | fleet max, kernel | fleet max, quadrature |
|---|---|---|---|---|
| Peirce | 0.20942 | 0.2094 | 0.22933 | 0.2293 |
| Lee edge-up | 0.23962 | 0.2396 | 0.26892 | 0.2689 |
| Lee vertex-up | 0.20158 | 0.2016 | 0.22282 | 0.2228 |
| M* | 0.17254 | 0.1725 | 0.19926 | 0.1992 |
| M regular (oblique Lee) | 0.17481 | 0.1748 | 0.19451 | 0.1945 |

Mean and maximum are taken over the twelve satellites of the per-satellite dispersion; no pooled variance is involved. The table of dispersion by inclination (twelve inclinations, five configurations) agrees with the quadrature values, which are recorded to three decimals, within 0.0005, with one exception: Lee vertex-up at 90°, where the kernel gives 0.3222 and the 720 × 2880 quadrature 0.318. That case is a polar orbit through a vertex at the pole, the configuration in which the grid converges slowest; the track measurement of `report.md` §6.3 gives 0.32.

## 12. Scope and open items

Proved: the Fourier decomposition, the kernel formula for axisymmetric measures with the stated moment condition, the equatorial closed form, and the polar and antipodal closed forms with the Mercator dispersion. For pair terms: monotonicity in the longitude difference, convexity in its cosine, the single inflection in the angle, the logarithmic singularity of the curvature for two cone points on one parallel inside the band, and the mixed derivative in the two latitudes with its positivity for opposite ordinates on opposite meridians. Numerical: every other value at a general inclination, to the quadrature tolerance. The results on the diagonal are listed in the scope section of `kernel-diagonal.md`, and those on configurations in the scope sections of `configuration-theory.md` and `two-ring-family.md`.

Not addressed:

- Optimal configurations under an occupancy measure or for a fleet. The area theorem does not transfer, and the oblique optimum of `report.md` §7.2 is a strict local minimum modulo rotation about the axis, computer-assisted (`fleet-optimum.md`), whose global optimality is open; the constrained and local results are in `configuration-theory.md`.
- Pair terms as functions of the two latitudes beyond the mixed derivative of §9: pure second derivatives away from the equator, signs, and the slices on one meridian and at equal latitudes. Also open: two cone points on the turning latitude, and the joint regularity of the kernel in all three variables. The Mercator case of §8 shows pair terms cancelling the leading order of the diagonal, so the diagonal alone will not explain the optimum of `report.md` §7.2.
- A bound on the difference between a finite track and $μ_i$.
- Eccentric orbits, for which $u$ is not uniform in time.
