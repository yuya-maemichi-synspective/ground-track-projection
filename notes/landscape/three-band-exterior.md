# Three band points at $s=23/25$ and on a surrounding interval

Supplement to `report.md` §5. The projection of `mode-bounds.md` §5 excludes three band points outside a neighbourhood of the pole–triangle minimum. The proof uses local bounds for the phase curvature and triangular interpolation in the longitudes. The comparison inside that neighbourhood is in `minimizers-at-23-25.md`.

## 1. Result and scope

Let $U$ be uniform on $[-π/2,π/2]$, $T=T_s(U)=\operatorname{artanh}(s\sin U)$ and $β=\operatorname{artanh}s$. For three points in the closed band choose phases $U_1≤ U_2≤ U_3$, with ordinates $t_j=T_s(U_j)$ and longitudes $0,θ,ψ$ modulo $2π$ after rotation. The fourth point is in the northern cap, including the pole. Ties in the ordering may be resolved arbitrarily.

Write $I=[-0.5584,-0.1948]$, $J=(1.9144,2.2580)$, $K=(4.0252,4.3688)$. The exception $H$ requires all three phases in $I$ and $(θ,ψ)$ in $(J\times K)\cup(K\times J)$.

**Theorem (computer-assisted).** Put $D=2^{30}$. Outside $H$ the projection bound of `mode-bounds.md` §5 satisfies
$$
 \mathcal{L}^{\mathrm{P}}_{s,3,40}\ ≥\
 \begin{cases}
  29174399/D & s=23/25,\\
  29174242/D & 18399/20000≤ s≤18401/20000 .
 \end{cases}
$$
The ceiling of $D(0.0270943+2^{-14})$ is $29157820$. Thus the first inequality proves statement 4 of `minimizers-at-23-25.md` with an additional margin of at least $16579/D$. The second gives an additional margin of at least $16422/D$ uniformly over the interval.

The interval conclusion concerns only the three-band exterior. Identification of the global minimum on that interval also requires the other classes and an interior comparison. At the single inclination $s=23/25$ the interior result of `minimizers-at-23-25.md` applies directly.

## 2. Projection and its curvature in a phase

Put $q_j=|T-t_j|$, $h=-\ln\cosh T-T/4$ and $f=h+\sum_j q_j/4$. For a fixed mode $n$ write
$$
 r_j=e^{-nq_j},\quad E=e^{n(T-β)},\quad
 g=\mathbb{E}[E^2],\quad c_j=\mathbb{E}[r_j E],\quad k_j=c_j/g,\quad
 Π r_j=r_j-k_j E .
$$
Throughout this proof $r_j$ includes $n$. The quantities
$$
 G_{jl}=\mathbb{E}[r_j r_l]-c_j k_l,\qquad
 S=\sum_{j=1}^3 e^{\mathrm{i} nλ_j}Π r_j
$$
depend on $n$. The projection bound is
$$
 \mathcal{L}^{\mathrm{P}}_{s,3,40}=\operatorname{Var} f+\sum_{n=1}^{40}\frac{\|S\|_2^2}{8n^2}.
$$
Indeed the cap contributes a multiple of $E$ to each mode, removed by the orthogonal projection, and a constant and $-T/4$ to the zonal function. Discarding the squared norms in the removed directions and the higher modes gives $\mathcal{V}_s≥ \mathcal{L}^{\mathrm{P}}_{s,3,40}$.

**Positivity.** Under the probability measure with density $E^2/g$ relative to the phase law, $G_{jl}/g$ is the covariance of $r_j/E$ and $r_l/E$. Both are nonincreasing in $T$, constant up to their ordinate and decreasing thereafter. The product of their differences at two independent samples is nonnegative and its expectation is twice this covariance. Hence
$$
 0≤ G_{jl}≤\mathbb{E}[r_jr_l]≤\mathbb{E} r_j,\qquad
 c_j k_l≤\mathbb{E}[r_jr_l].
 \tag{1}
$$

**Phase curvature bound.** Vary $u=U_j$ on one cell and let $v,b$ bound $|T_s'(u)|,|T_s''(u)|$. Let $W=2β+\ln\cosh β$ bound the range length of $f$ in the track variable. At the anchors the checker establishes $0≤ k_l≤2$ for every phase and mode. Choose $J_n≥\mathbb{E} r_j$ and $Δ_n≥\max(1,2e^{n(t_j-β)})$ throughout the cell. Then
$$
 \partial_u^2 \mathcal{L}^{\mathrm{P}}_{s,3,40}≤
 \frac{v^2}{8}+\frac{Wb}{4}+\frac{Wv}{π}
 +\sum_{n=1}^{40}\left(
 v^2J_n+\frac{3bJ_n}{2n}+\frac{3vΔ_n}{2π n}\right).
 \tag{2}
$$

*Proof.* Write $V=T_s'(u)$, $V'=T_s''(u)$ and $σ=\operatorname{sgn}(T-t_j)$. Differentiation with respect to $u$ gives
$$
 f_u=-Vσ/4,\quad f_{uu}=-V'σ/4+(V/2)δ(U-u),
$$
where integration of the delta against the phase law contributes $1/π$. In the second derivative of the variance, $2\operatorname{Var} f_u≤ v^2/8$. For the regular part of $2\operatorname{Cov}(f,f_{uu})$ use $\operatorname{sd}f≤ W/2$. At the corner use $|f(u)-\mathbb{E} f|≤ W$, where $f(u)$ means the value at $U=u$.

For the mode,
$$
 (r_j)_u=nVσ r_j,\quad
 (r_j)_{uu}=n^2V^2r_j+nV'σ r_j-2nVδ(U-u).
$$
The second derivative of its contribution is $(\|S_u\|^2+\operatorname{Re}\langle S,S_{uu}\rangle)/(4n^2)$.
Projection contracts the first term. In the second, move the projection onto $S$, which already lies in its range. The first term together with the $n^2V^2$ term contributes at most $v^2J_n$ after division by $4n^2$, using $\mathbb{E} r_j^2≤ J_n$ and the three bounds (1). For the next term,
$$
 |\mathbb{E}[σ r_jΠ r_l]|
 ≤\mathbb{E}[r_jr_l]+c_jk_l≤2J_n .
$$
At the corner $|Π r_l(u)|≤\max(1,2E(u))≤Δ_n$. Summation proves (2). The formulas follow by splitting the track integral at the moving phase. Equivalently they hold distributionally, with continuous kernels multiplying the delta. The first derivatives after integration are continuous, including when two phases coincide, by dominated convergence away from a track set of measure zero. Endpoint bounds follow by continuity. ∎

## 3. The cover

If a function has second derivative at most $C$ on an interval of length $\ell$, it lies above its endpoint chord less $C\ell^2/8$, by concavity after subtracting $Cx^2/2$. This applies successively in each phase, with the longitudes fixed. For each side of a phase cube use the largest curvature bound (2) over its constituent cells. The resulting loss is the sum of the three side losses. The vertex test uses all eight labelled vertices, including any outside the ordered simplex.

For the angles use a periodic square mesh of step $η=2π/216$. Each square is split along its diagonal of constant $θ-ψ$. On either triangle, each of $θ,ψ,θ-ψ$ takes only two successive mesh values at the vertices. For the edge $jl$ the angle-dependent part is
$$
 L_{jl}(x)=\sum_{n=1}^{40}G_{jl}^{(n)}\cos(nx)/(4n^2).
$$
By (1) its second derivative is at most $\sum_n G_{jl}^{(n)}/4$. Its chord at an interior point equals the barycentric average of its three vertex values. Thus for the sum one may take the minimum at triangle vertices and deduct
$$
 \frac{η^2}{32}\sum_{j<l}\sum_{n=1}^{40}G_{jl}^{(n)} .
 \tag{3}
$$
In particular the difference angle costs only one step. This reasoning also applies across the periodic seam by lifting each square to the plane.

Use phase nodes $u_i=(i-512)π/1024$ for $0≤ i≤1024$. The following smaller exception is sufficient for the cover.

* All three phase intervals of the cube must be contained in $[u_{331},u_{448}]\subset I$.
* In longitude mesh units take the open rectangles $(66,77)\times(139,150)$ and its transpose. Even their closures, in radians, lie strictly inside the two rectangles defining $H$.

For cubes meeting the first condition, the restricted scan omits only nodes strictly interior to these angular rectangles. All other cubes use the full scan. The rectangle boundaries are grid lines. Every angle point outside the smaller open rectangles belongs to a closed exterior mesh square, all of whose vertices are retained. In particular the boundaries are covered. Simultaneous negation of both angles preserves the projected function and exchanges the rectangles, so the scan may take $0≤θ/η≤108$ with $ψ$ on the whole circle. No exchange of the two phase labels is used in this reduction.

The search starts with the entire phase cube. An unsuccessful cube is divided into eight equal children. Only cubes with nondecreasing lower cell indices are needed. Indeed, assigning each phase to the cell on its right at a grid line, with the last cell used at the top endpoint, gives a monotone index function at every depth. Tied phases receive the same index. Retained cubes are evaluated on their closures. Consequently the proof covers every admissible labelling at ties, both band endpoints and every exterior boundary. Sorting a pair when computing its symmetric kernel never changes the reference longitude of the triple.

## 4. Inclination interpolation

For $0.91≤ s≤0.93$ one has $\partial_s^2 \mathcal{L}^{\mathrm{P}}_{s,3,40}≤150000$ at fixed phases and angles. Here the projection varies with $s$. To prove the bound, fix a reference $s_0$ and for each mode freeze the scalar $a$ minimizing
$$
 \left\|\sum_j e^{\mathrm{i} nλ_j}r_j+aE\right\|^2
$$
at $s_0$. The function with frozen scalars majorizes $\mathcal{L}^{\mathrm{P}}_{s,3,40}$ and agrees at $s_0$, hence its second derivative there bounds that of $\mathcal{L}^{\mathrm{P}}_{s,3,40}$ from above. All terms are smooth in $s$ since the ordering of $T$ and $t_j$ is independent of $s$ and $g>0$.

At $s_0$, the norm of $aE$ is at most 3 by projection, as is the norm of the residual. The first two $s$ derivatives of $T,t_j,β$ are bounded by 8 and 110 respectively. Thus each distance has derivatives bounded by 16 and 220. For the frozen residual the derivative norms are at most $96n$ and $6(256n^2+220n)$. After division by $4n^2$, its contribution to the upper bound is at most $3456+990/n$. Also $|f_s|≤22$, $|f_{ss}|≤370$, and the range length of $f$ is below $4.5$. The zonal contribution is at most $2(22)^2+2(4.5)(370)$. Adding the forty mode bounds gives less than $150000$.

The exceptional set is fixed in phase and angle coordinates. Deducting $150000(\bar{s}-\underline{s})^2/8$ at each endpoint of a slab $[\underline{s},\bar{s}]$ suffices, even when the endpoint subdivisions differ. The verification in §6 to §11 gives the resulting integer lower bounds, proving the theorem. ∎

## 5. Interface with the interior theorem

At $23/25$ keep the first label and order the other two by longitude. Write $θ'<ψ'$ for the two resulting angles. Over the full closure of $H$, the interval checks give
$$
 \max_j|t_j-t_\circ|<0.180524,\qquad
 \max_{x\in\{θ',ψ'-θ',2π-ψ'\}}|x-2π/3|<0.360005
$$
for the entire bracket $t_\circ=-0.352178477751431\pm10^{-15}$. This fits the interior pair widths $0.185,0.361$. The three signed gap errors sum to zero. The exterior certification and the interior theorem therefore leave no gap between their domains. This interface check uses the previous bracket and does not assume a continuation of the stationary parallel to other inclinations.

## 6. Replay

The recorded runs used Python 3.13.18, python-flint 0.9.0, FLINT 3.6.0 and g++ 13.3.0 on Linux x86-64. The C++17 compiler must support signed 128-bit integers. From the root of the archive, use the locked Python 3.13 environment with assertions enabled.

```sh
cd formalization/minimizer-identity-920/three-band
sha256sum -c SHA256SUMS.txt
uv run --locked python certify.py
uv run --locked python certify.py --lo 0.91995 --hi 0.92005
OPENBLAS_NUM_THREADS=1 uv run --locked python diagnostic.py
```

The proof runs produce the results in **anchor.log** and **interval.log**. The last command produces **diagnostic.log** and is optional for the proof. Each command must exit successfully and end in PASS. Timings depend on the machine. The Python driver compiles **cover.cpp** in a temporary directory and regenerates every table. Decimal and fractional endpoints are parsed as exact rational numbers. One endpoint alone selects a single anchor. The driver admits intervals in $[0.91,0.93]$ and fails if any enclosure, precision check or acceptance test fails. Only the listed runs are claimed here.

## 7. Arb tables and integration error

Use $M=1024$, $δ=π/M$, $P_i=i/M$, $u_i=-π/2+iδ$, $t_i=T_s(u_i)$ for grid indices in this calculation. The notation $\langle X\rangle_i$ means $\mathbb{E}[X\mathbf{1}_{U≤ u_i}]$. **moments** accumulates the prefixes of $T,T^2,h,hT,h^2$. For each $n=1,\ldots,40$ it also computes
$$
 L_{in}=\langle e^{2n(T-t_i)}\rangle_i,\qquad
 R_{in}=\mathbb{E}[e^{2n(t_i-T)}\mathbf{1}_{U≥ u_i}].
$$
For the next left prefix multiply the old one by $e^{2n(t_i-t_{i+1})}$ and add the integral on the new cell anchored at $t_{i+1}$. For the right suffix use the same factor backwards and anchor the new integral at $t_i$. This avoids large intermediate exponentials.

Each normalized cell integral uses six-point Gauss–Legendre with nodes and weights enclosed by Arb at 128 bits. Here is the error bound used in **moments**. On the complex disk of radius $R=0.06$ about any cell midpoint, put $X=s\sin z$, $A=s^2\cosh(2R)<8/9$. Since $|X|^2+|s\cos z|^2≤ A$,
$$
 |T_s'(z)|≤\frac{\sqrt{A-|X|^2}}{1-|X|^2}
 ≤ \frac{1}{2\sqrt{1-A}}≤1.5 .
$$
The second inequality follows by squaring and completing the square. The power series defining $\operatorname{artanh}X$ and $\ln(1-X^2)$ are analytic there. At the real midpoint $|T|≤1.66$ and on the disk $|T|<1.76$. Also $h=-T/4+\ln(1-X^2)/2$ has modulus below 2. All five prefix integrands are bounded by 1600. For each exponential the real midpoint exponent is nonpositive and its variation has modulus at most $80(1.5)R$, so the same bound holds.

With $r=δ/(2R)$, the degree-11 Taylor remainder on the real cell is bounded by $1600r^{12}/(1-r)$. Both the exact cell average and the positive quadrature have norm one and agree through degree 11. Their difference is thus bounded by $3200r^{12}/(1-r)<3\times10^{-16}$. The code adds an error ball of this computed radius divided by $M$ for each cell integral. All subsequent prefix, suffix and single-point operations propagate balls.

## 8. Formula dictionary

Suppress the mode subscript when unambiguous. Put $z_i=e^{t_i-β}$, $H=\mathbb{E} h$, $m_i=\mathbb{E}|T-t_i|$. In **make_table**,
$$
 \begin{aligned}
 m_i&=(2P_i-1)t_i-2\langle T\rangle_i,\\
 hq_i&=\mathbb{E}[h|T-t_i|]=(2\langle h\rangle_i-H)t_i+
               \mathbb{E}[hT]-2\langle hT\rangle_i,\\
 g&=L_{Mn},\quad c_i=z_i^n(L_{in}+1-P_i),\quad k_i=c_i/g,\\
 A_i&=\operatorname{Var}(h)/3+
 \frac{\mathbb{E} T^2+t_i^2-m_i^2}{16}+\frac{hq_i-Hm_i}{2}
 +\sum_{n=1}^{40}\frac{L_{in}+R_{in}-c_i k_i}{8n^2}.
 \end{aligned}
$$
These follow by splitting at $u_i$ and using $\mathbb{E} T=0$. The row stores $z_i,t_i,\langle T\rangle_i,\langle T^2\rangle_i,m_i,A_i$ and the four entries $L_{in},R_{in},c_i,k_i$ per mode.

In **edge** sort just the two indices so $i≤ j$. Write $Δ X=\langle X\rangle_j-\langle X\rangle_i$, $p=P_j-P_i$. The middle interval reverses the sign of the product of the two signed distances. The zonal and angular pair terms are therefore
$$
 \begin{aligned}
 M_{ij}&=Δ(T^2)-(t_i+t_j)Δ T+t_i t_j p,\\
 Z_{ij}&=(\mathbb{E} T^2+t_i t_j-2M_{ij}-m_i m_j)/8,\\
 G_{ij}^{(n)}&=(z_i/z_j)^n(L_{in}+p+R_{jn})-c_i k_j,\\
 P_{ij}(x)&=Z_{ij}+\sum_{n=1}^{40}G_{ij}^{(n)}\cos(nx)/(4n^2).
 \end{aligned}
$$
In the unprojected product, removing $(z_i/z_j)^n$ leaves the left exponential, the constant one, and the right exponential on the three intervals. These identities include $i=j$ and both endpoints. The full vertex function is the sum of three $A_i$ and the three corresponding $P_{ij}$, with angles $θ,ψ,θ-ψ$.

For the charge in (2) use the cell enclosure of $x=s\sin u$ in
$$
 T_s'(u)=s\cos u/(1-x^2),\qquad
 T_s''(u)=x(2s^2-1-x^2)/(1-x^2)^2.
$$
With $d_n=e^{n(t_{i+1}-t_i)}$ the mode amplitude at any phase in the cell is no greater than $d_n$ times that at $u_i$, by the triangle inequality. Thus $k(u)≤ d_n k_i$, checked below 2, and $Δ_n=\max(1,2z_i^nd_n)$ suffices. Take $J_1=1$ and $J_n=d_n(L_{i,m}+R_{i,m})$ with $m=\lfloor n/2\rfloor$ for $n≥2$, since the amplitude of order $n$ is bounded by that of order $2m$. The check on $k$ concerns all positions of the other points as well. Set **cost** to the ceiling of the right side of (2) times $Dδ^2/8$ in each elementary cell.

## 9. Fixed-point error and integer ranges

Let $Q=2^{40}$ and $D=2^{30}$ (the C++ constant B). A unit at scale $Q$ means $1/Q$. **quant** checks directly that the chosen integer differs from the exact scaled input by less than two units. All row entries and $\mathbb{E} T^2$ use $Q$. Cosines use $D$. Charges use upper ceilings. C++ division truncates towards zero, so every truncation below costs at most one unit even for a negative result. The operator **mul** multiplies in signed 128 bits and divides by $Q$.

* **Ratios and Gram entries.** The input denominator $z_j$ after quantization exceeds $1/28$ in real units. The numerator is no larger than the denominator before quantization. Hence the quotient error in $Q$ units is below $4\cdot28+1<128$. Capping at 1 cannot enlarge it. Successive multiplications use factors in $[0,1]$ and cost at most $129n≤5160$ units. The exact sum $L_{in}+p+R_{jn}$ lies in $[0,1]$ and has error below 4 units, with $p$ exact. Multiplication costs at most $5160+4+1$. The $c_i k_j$ product costs below 8 units since $c_i≤1$ and $k_j≤2$. Thus **G** differs from $QG_{ij}^{(n)}$ by less than 6000. **sumG** adds 6000 per mode. By positivity this bounds the needed sum from above. **angular** is $\lceil Qη^2/32\rceil$. Rounding the product upwards after division by $Q$ gives **charge**, at least $Q$ times the loss (3) for this edge.
* **Zonal pair.** $|t_i|≤1.66$, $|Δ T|≤1.66$, $0≤ m_i≤3.32$. In $Q$ units the products $t_i t_j$ and $m_i m_j$ have errors below 8 and 15. The product of the sum of ordinates and the prefix difference has error below 22, since each factor has error at most 4. The middle integral thus costs at most $4+22+9=35$. Including division by eight, **base** has error below 64 units.
* **Cosine sum.** At scale $D$ coefficient $n$ has error at most $1+6000/(4096n^2)$ from the Gram entry and truncation. Cosines have error below $2/D$ in real units. Using $\sum n^{-2}<2$ and $G_{ij}^{(n)}≤1$, the total dot product after division by $D$ has error below 48 units of scale $D$, including the last truncation. For example, an upper estimate is $(40+12000/4096)(1+2/D)+1+1$. The conversion of **base** less **charge** to scale $D$ can overstate the desired lower bound by at most $1+64/1024$. Deducting 128 units per edge more than covers both errors. The three single terms together require at most $1+6/1024$ units, covered by the two units deducted in **vertex**.
* **Ranges.** Each multiplication of $Q$-scale quantities uses signed 128 bits. The largest charge product is below $42Q^2$, and the other wide products are below $32Q^2$. The cosine accumulator is signed 64-bit. Every partial sum in absolute value is at most $(D/2+44)(D+2)<2^{60}$, by the same absolute coefficient sum. Intermediate row sums and scaled pair terms stay below $128Q$ in modulus. Each unit cell cost is checked below $D$, so the largest three-side charge is below $3M^2D$, with the slab charge below $D$. The search uses 64-bit costs, counts and comparisons. The sentinel in the angular scan is replaced on its first iteration. Mesh indices and all products formed solely from ordinary integer indices fit signed 32 bits.

## 10. Coverage and decision rule

**vertex** first tries the sum of three separate edge minima with the single terms. This bound holds for all longitudes. If necessary it scans the half-torus described in the proof. For fixed first mesh index $a$, it uses $|a-b|$ for the third edge because of cosine symmetry. It skips a row only if even separate minima cannot improve the current minimum. In a restricted scan, precisely for $66<a<77$ it retains $0≤ b≤139$ and $150≤ b<216$. All other rows are complete. Early rejection by a single low value can only trigger subdivision or failure.

For a phase cube of side $w$ elementary cells, **visit** deducts $w^2$ times the largest **cost** on each of its three sides, plus the ceiling of $150000D(s_+-s_-)^2/8$. It accepts only if the smallest vertex bound after these charges strictly exceeds $29157820+16384$ in $D$ units. The extra $16384$ asks for $2^{-16}$ of headroom. The run halts on any unresolved unit cube. With $w$ elementary cells per side the number of ordered elementary triples represented by a leaf is $w^3$, $w^2(w+1)/2$ or $w(w+1)(w+2)/6$, according as the three lower indices are distinct, two coincide or all coincide. The sum is checked against $\binom{1026}{3}=179481600$ at every anchor. The proof of coverage is the monotone indexing and recursion in §3.

| $s$ | Slab charge in $D$ units | Full leaves | Restricted leaves | Unresolved | Lower bound in $D$ units |
|---|---:|---:|---:|---:|---:|
| 0.92000 | 0 | 25207 | 5712 | 0 | 29174399 |
| 0.91995 | 201327 | 28420 | 10679 | 0 | 29174242 |
| 0.92005 | 201327 | 28338 | 10176 | 0 | 29174390 |

These lower bounds include all charges. Use the smaller of the last two for the slab. The single-anchor run is independent of the slab run. The proof needs no floating-point optimization or assumption about where the least value occurs.

## 11. Diagnostics only

**diagnostic.py** uses binary64 Gauss–Legendre quadrature of order 128 split at the actual phases. It forms the projected residual vectors before taking their Gram matrix and scans both angular orders on the full torus. For 41 triples including tied, reversed and endpoint indices it compares both full and restricted minima after (3) with the integer vertex values. The diagnostic build disables the separate-minimum shortcut and requests a full minimum. All 82 differences, direct less integer, lay between $3.54\times10^{-7}$ and $3.65\times10^{-7}$, consistent with the rounding allowances. This tests the table and angle logic independently of the prefix formulas on the numerical side.

A negative control supplies the ordinary cover with angular limits 66 and 67, so no mesh node can be omitted. The required failure occurred at elementary indices $(375,383,383)$. This is a test of rejection, separate from the zero unresolved boxes in the proof runs. Neither control enters the theorem.
