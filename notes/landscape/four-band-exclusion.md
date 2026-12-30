# Four cone points in the closed band near $s=23/25$

Supplement to `report.md` §5. The truncation of `mode-bounds.md` §6 excludes four band points in `minimizers-at-23-25.md`. A uniform bound on the variation of the square root of the truncated variance gives the interval result from a cover at one inclination.

## 1. Theorem

Let $U$ be uniform on $[-π/2,π/2]$, $T=T_s(U)=\operatorname{artanh}(s\sin U)$, $β=\operatorname{artanh}s$. Write $u_j$ for the four band phases, $t_j=T_s(u_j)$ and $λ_j$ for the longitudes. All phases lie in the closed phase interval. Set
$$
 q_j=|T-t_j|,\qquad h=-\ln\cosh T,\qquad
 f=h+\frac{1}{4}\sum_{j=1}^4q_j,\qquad
 B_n=\sum_{j=1}^4 e^{-nq_j+\mathrm{i}nλ_j}.
$$
All expectations and norms use the phase law. Put
$$
 \mathcal{V}_s^{(4)}
 =\operatorname{Var}f+\sum_{n=1}^4\frac{\|B_n\|_2^2}{8n^2}.
$$

**Theorem (computer-assisted).** Put $D=2^{30}$ and $s_0=23/25$. For all four band points and all longitudes,
$$
 \mathcal{V}_{s_0}^{(4)}≥\frac{31451597}{D},\qquad
 \mathcal{V}_s^{(4)}≥\frac{30503258}{D}
 \quad\left(\frac{18399}{20000}≤ s≤\frac{18401}{20000}\right).
 \tag{1}
$$
In particular, for every p2 configuration of this class throughout this interval,
$$
 \mathcal{V}_s≥ \mathcal{V}_s^{(4)}>0.0270943+2^{-12}.
$$
Indeed the omitted modes are nonnegative and $D$ times the threshold rounds up to $29354428$. The certified surpluses over the threshold are at least $2097169/D$ at the anchor and $1148830/D$ on the interval. The estimates for $\mathcal{V}_s^{(4)}$ include even coincident points.

## 2. Transferring one cover to an interval

Use the Hilbert space direct sum of the centred zonal field $f-\mathbb{E}f$ and the four fields $B_n/(\sqrt{8}\,n)$. Its vector has norm $\sqrt{\mathcal{V}_s^{(4)}}$. Keep the four phases and longitudes fixed as $s$ varies. This parametrizes the entire closed band at every $s$ in the interval, including both turning latitudes.

On $0.91≤ s≤0.93$,
$$
 |\partial_s T_s(u)|≤\frac{1}{1-0.93^2}<8 .
$$
Thus the Lipschitz constants of $q_j$ and $h$ are at most 16 and 8. These bounds use the triangle inequality and $|\tanh T|≤1$. Centring contracts the $L^2$ norm, so the first component has Lipschitz constant at most 24. On the nonnegative half-line $x\mapsto e^{-nx}$ has Lipschitz constant $n$, giving $64n$ for $B_n$. The reverse triangle inequality now gives
$$
 |\sqrt{\mathcal{V}_s^{(4)}}-\sqrt{\mathcal{V}_{s_0}^{(4)}}|
 ≤ \sqrt{24^2+4\cdot64^2/8}\,|s-s_0|
 ≤ 52|s-s_0|.                                               \tag{2}
$$
The half-width is $1/20000$. Once the first bound of (1) holds, a positive lower bound for the norm is $\sqrt{31451597/D}-52/20000$. Squaring and rounding down in units of $1/D$ proves the second bound. This argument does not require a stationary configuration or its continuation.

## 3. A local upper bound for phase curvature

Fix $s=s_0$. Vary one phase $u=u_j$ on a cell and let $v,b$ bound $|T_s'(u)|,|T_s''(u)|$. Let $J_k$ bound $\mathbb{E} e^{-k|T-T_s(u)|}$ on that cell. The range length of $f$ as a function of the track variable $T$ is at most $W=2β$. In fact for $x≤ y$ in $[-β,β]$ the difference of the distance averages is bounded in modulus by $y-x$. The sum $y-x+|\ln\cosh y-\ln\cosh x|$ is the larger increment of the two increasing functions $t\pm\ln\cosh t$, each of total increment $2β$.

**Lemma.** Uniformly in the other three phases and all four longitudes,
$$
 \partial_u^2 \mathcal{V}_s^{(4)}≤ C=
 \frac{v^2}{8}+\frac{Wb}{4}+\frac{Wv}{π}
 +\sum_{n=1}^4\left[
 \frac{v^2}{4}(J_{2n}+4J_n)+\frac{bJ_n}{n}+\frac{v}{π n}\right].
 \tag{3}
$$

*Proof.* Put $V=T_s'(u)≥0$, $V'=T_s''(u)$ and $σ=\operatorname{sgn}(T-t_j)$. Differentiation across the moving phase yields
$$
 f_u=-Vσ/4,\qquad f_{uu}=-V'σ/4+(V/2)δ(U-u).
$$
In $2\operatorname{Var}f_u+2\operatorname{Cov}(f,f_{uu})$ the first term is bounded by $v^2/8$. The regular covariance uses $\operatorname{sd}f≤ W/2$ and costs at most $Wb/4$. For the delta use the density $1/π$ and the bound $W$ on the deviation from the mean.

Write $r=e^{-nq_j}$. Then
$$
 r_u=nVσ r,\qquad
 r_{uu}=n^2V^2r+nV'σ r-2nVδ(U-u).
$$
The second derivative of the contribution of mode $n$ is
$$
 \frac{\|(B_n)_u\|_2^2+
        \operatorname{Re}\langle B_n,(B_n)_{uu}\rangle}{4n^2}.
$$
The squared derivative is bounded by $n^2v^2J_{2n}$. For the regular inner product use $|B_n|≤4$ and $\mathbb{E} r≤ J_n$. At $U=u$ the component from point $j$ has amplitude one. Therefore
$$
 \operatorname{Re}(e^{-\mathrm{i}nλ_j}B_n(u))
 =1+\sum_{\ell ≠ j}e^{-n|t_j-t_\ell|}
            \cos(n(λ_\ell-λ_j))≥-2.
$$
Since the delta coefficient is nonpositive, the resulting upper bound after division is $v/(π n)$. This proves (3).

The formulas follow by splitting the phase integral at the moving phase, or distributionally on the open interval. The other fields multiplying the delta are continuous. First derivatives after integration are continuous by dominated convergence, also when two phases coincide. The chord estimates extend to the endpoints by continuity. ∎

For an interval of length $\ell$ with upper second derivative $C$, the function is bounded below by its endpoint chord less $C\ell^2/8$. This follows by subtracting the quadratic of curvature $C$ and using concavity. Apply the estimate in each coordinate with the other coordinates fixed. On a phase box the minimum of the 16 vertex lower bounds, less the sum of the four charges, is a lower bound throughout. A side crossing several cells uses their largest $C$.

## 4. One random shift for six longitude differences

Fix the phases. Rotate to $λ_1=0$. A pair contributes the angle-dependent term
$$
 L_{ij}(x)=\sum_{n=1}^4\frac{G_{ij,n}}{4n^2}\cos(nx),
 \qquad G_{ij,n}=\mathbb{E} e^{-n(q_i+q_j)}≥0 .
$$
In particular $L_{ij}''≤\sum_n G_{ij,n}/4$.

Take a periodic mesh of step $η=2π/48$. Choose a single auxiliary variable $a$ uniform on $[0,1)$ and put
$$
 \widehat{λ}_j=η\lfloor λ_j/η+a\rfloor .
$$
This fixes the first longitude. Each rounded difference divided by $η$ is the floor or ceiling of the original difference in mesh units, and its expectation equals that original difference in mesh units. Indeed the difference of the two floors differs from the original difference by strictly less than one, and $\mathbb{E}_a\lfloor x+a\rfloor=x$. Consequently the expected pair value is precisely its chord on one mesh interval. This holds simultaneously for all six pairs, even at ties and across the periodic seam, by working first with real lifts of the angles.

Taking expectations and using the chord bound gives
$$
 \mathcal{V}_s^{(4)}(u,λ)\ ≥\
 \min_{λ'\ \mathrm{on\ the\ mesh}} \mathcal{V}_s^{(4)}(u,λ')
 -\frac{η^2}{32}\sum_{i<j}\sum_{n=1}^4G_{ij,n}.             \tag{4}
$$
The auxiliary variable proves the deterministic inequality (4). The checker uses no sampling. The common shift keeps every difference within a single mesh interval.

## 5. Finite certificate

Divide the phase interval into 256 equal cells. Enclose all required one-point terms, pair terms including their shares of (4), and the cell bounds (3) using Arb. Round lower values down and charges up in units of $1/D$. The verification in §6 to §11 derives these tables and gives the integer search.

After ordering the four phases, the search accepts 213762 closed phase boxes. Together they account for all 183181376 nondecreasing elementary cell quadruples. All longitude triples are covered at the tested vertices, with common rotation, simultaneous reflection and relabelling as detailed in §6 to §11. No elementary box remains unresolved. The smallest lower numerator after all phase and longitude charges is 31451597. This proves the first inequality of (1), and §2 finishes the proof. ∎

This result concerns the four-band class only. It can be used alongside the separate three-band exterior certificate on the same interval.

## 6. Replay

The recorded run used Python 3.13.18, python-flint 0.9.0 with FLINT 3.6.0, and g++ 13.3.0 on Linux x86-64. Use a C++17 compiler available as g++ and enable assertions. From the root of the archive, use the locked Python 3.13 environment.

```sh
cd formalization/minimizer-identity-920/four-band
sha256sum -c SHA256SUMS.txt
uv run --locked python certify_four_band.py
OPENBLAS_NUM_THREADS=1 uv run --locked python check_four_band_numerically.py
```

The first program compiles **four_band.cpp** with g++ -std=c++17 -O3 -Wall -Wextra, generates its input, runs the cover and checks the interval transfer. Executables and tables are temporary. The last program runs optional floating-point checks and a deliberate rejection test. Both drivers should exit successfully and end in PASS. Compare with **four-band-anchor-and-interval.log** and **four-band-diagnostic.log**. Platform versions, time and last digits in the diagnostics may vary. Tokens reporting an unresolved box in the deliberate rejection test are expected only in the diagnostic log.

## 7. Enclosures of the track integrals

In this calculation $i,j$ are grid indices. Write $M=256$, $δ=π/M$, $u_i=(i-M/2)δ$, $P_i=i/M$ and $t_i=T_{s_0}(u_i)$. Let $[X]_i=\mathbb{E}[X\mathbf{1}_{U≤ u_i}]$. All real calculations in **certify_four_band.py** use Arb at 128 bits or integers. Function **panels** computes the five prefixes of $T,T^2,h,hT,h^2$ and, for $k=1,2,3,4,6,8$, the tables
$$
 L_{i,k}=[e^{k(T-t_i)}]_i,\qquad
 R_{i,k}=\mathbb{E}[e^{k(t_i-T)}\mathbf{1}_{U≥ u_i}].
$$
The left recurrence multiplies $L_{i,k}$ by $e^{k(t_i-t_{i+1})}$ and adds the integral on cell $i$ anchored at $t_{i+1}$. The right recurrence uses the same multiplier on $R_{i+1,k}$ and adds the integral on that cell anchored at $t_i$. Both start at zero on the empty side. The exponential integrands are at most one on the real cell.

For rigor of the eight-node Gauss–Legendre rule, take the complex disk of radius $R=0.06$ about the midpoint of each cell. For $X=s_0\sin z$,
$$
 |s_0\cos z|^2+|X|^2≤ A_0=s_0^2\cosh(2R)<8/9,\qquad
 |T_{s_0}'(z)|≤\frac{\sqrt{A_0-|X|^2}}{1-|X|^2}
 ≤\frac{1}{2\sqrt{1-A_0}}≤1.5 .
$$
The penultimate inequality follows from $(1-y)^2-4(1-A_0)(A_0-y)=(1-2A_0+y)^2$. The power series for $\operatorname{artanh}X$ and $h=\ln(1-X^2)/2$ are analytic there. Since $β<1.6$, $|T|<1.7$ by integrating from the centre, and $|h|≤-\ln(1-A_0)/2<1.1$. The exponential bound on the disk is $\exp(8\cdot1.5R)<3$ by comparison with the centre. A common modulus bound of 16 therefore suffices for every integrand.

Put $r=δ/(2R)$. The degree-15 Taylor tail on the cell has modulus at most $16r^{16}/(1-r)$ by Cauchy's inequality. The normalized integral and the normalized quadrature are positive linear functionals of mass one and agree through degree 15. Thus their difference is at most $32r^{16}/(1-r)<5.11\times10^{-15}$. **panels** obtains nodes and weights from Arb's Legendre root routine, scales weights by $1/(2M)$ and adds a ball of radius equal to this computed error divided by $M$ to every panel integral. The subsequent recurrences propagate the enclosures. The exact identities $\mathbb{E} T=\mathbb{E}[hT]=0$ follow by oddness, and their computed balls must contain zero.

## 8. Tables supplied to the integer program

For equation (3) of the proof **curvature** takes interval upper bounds of the absolute values of
$$
 T_s'(u)=\frac{s\cos u}{1-x^2},\qquad
 T_s''(u)=\frac{x(2s^2-1-x^2)}{(1-x^2)^2},\quad x=s\sin u .
$$
On cell $i$, $|T_s(u)-t_i|≤ t_{i+1}-t_i$, so take
$$
 J_k=(L_{i,k}+R_{i,k})e^{k(t_{i+1}-t_i)}.
$$
Every charge is $\lceil D Cδ^2/8\rceil$ using an upper endpoint. Here and below $D=2^{30}$. The cell charges range from 57459 to 162236 in units of $1/D$.

Write $H=\mathbb{E} h$, $T_2=\mathbb{E} T^2$. The arrays **means** and **singles** in **write_table** use
$$
 \begin{aligned}
 m_i&=\mathbb{E}|T-t_i|=(2P_i-1)t_i-2[T]_i,\\
 hq_i&=\mathbb{E}[h|T-t_i|]=t_i(2[h]_i-H)-2[hT]_i,\\
 A_i&=\frac{\operatorname{Var}h}{4}
 +\frac{T_2+t_i^2-m_i^2}{16}+\frac{hq_i-Hm_i}{2}
 +\sum_{n=1}^4\frac{L_{i,2n}+R_{i,2n}}{8n^2}.
 \end{aligned}
$$
Splitting at $u_i$ and using the odd moments gives the first two formulas. The third collects the four equal shares of the constant, the distance variance, the covariance with $h$ and the Fourier diagonal.

For $i≤ j$ put $Δ X=[X]_j-[X]_i$ and $p=P_j-P_i$. The sign of the product $(T-t_i)(T-t_j)$ reverses between the ordinates, giving
$$
 \begin{aligned}
 M_{ij}&=Δ(T^2)-(t_i+t_j)Δ T+t_i t_j p,\\
 Z_{ij}&=(T_2+t_i t_j-2M_{ij}-m_i m_j)/8,\\
 G_{ij,n}&=e^{n(t_i-t_j)}(L_{i,2n}+p+R_{j,2n}).
 \end{aligned}
$$
The final identity splits the product of the two amplitudes to the left, between and to the right of the two ordinates. The contribution between them is constant. The unrounded pair entry at mesh index $a$ is
$$
 Z_{ij}+\sum_{n=1}^4 G_{ij,n}
 \left(\frac{\cos(naη)}{4n^2}-\frac{η^2}{32}\right),
 \qquad η=2π/48.
$$
This includes exactly the share of (4) for that pair. The entries for $a=0,\ldots,24$ determine all 48 by periodicity and evenness. Each single and pair entry is multiplied by $D$ and rounded down from its lower endpoint. Thus all ten terms of each mesh value are rounded in the safe direction. The C++ code performs no floating-point operations on bounds.

## 9. Search and checks on coverage

The procedure **vertex** sorts the four indices for memoization. A permutation of points permutes the complete longitude mesh before a common mesh rotation brings the first longitude to zero. Hence the minimum is invariant. Repeated indices cause no ambiguity, even at a corner where phase labels change order. Every relabelling preserves the total pair charge.

First try the four single terms plus the six separate pair minima. This is a lower bound even if the minimizing angles are mutually incompatible. When this fails the requested threshold, **mesh** minimizes the joint sum. Simultaneous reflection reduces the free indices $(a,b,c)$ to $0≤ a≤24$, $0≤ b,c<48$. With the points numbered $0,1,2,3$ and $P_{jl}$ denoting integer pair entries, the six terms are
$$
 P_{01}(a)+P_{02}(b)+P_{12}(|a-b|)
 +P_{03}(c)+P_{13}(|a-c|)+P_{23}(|b-c|).
$$
For fixed $a$ cache the sum of the fourth and fifth terms as a function of $c$. For each $b$, omit a scan over $c$ only when the sum of the first three terms, the minimum of the cached function and the separate minimum of $P_{23}$ cannot improve the current best. Otherwise enumerate all $c$. This preserves the exact mesh minimum of the integer entries.

**visit** starts with the whole phase cube. A box of width $w$ cells uses a total charge of $w^2$ times the sum of the four largest cell charges, one maximum on each side. All 16 vertex lower bounds must exceed the sum of the total charge and the working cutoff
$$
 \lceil 0.0270943D\rceil+D/4096+D/512=31451580 .
$$
The last term requests extra room for the interval transfer. Failure at one vertex suffices to subdivide into 16 children. Failure at unit width terminates the run with an error.

At a given depth all cells are aligned and have the same width. Assign each phase to the cell on its right at an interior grid line and to the final cell at the upper band edge. This assignment is monotone, so ordered phases always have nondecreasing lower cell indices. Only boxes violating that necessary ordering are pruned. The retained boxes include their faces, so ties and both boundary phases are covered. If $k$ consecutive coordinates belong to one and the same coarse cell of width $w$, they represent $\binom{w+k-1}{k}$ nondecreasing elementary indices. **multiplicity** multiplies these counts over distinct coarse cells. Their sum over the leaves must be $\binom{259}{4}=183181376$.

Input values are checked to have modulus at most $D$, and charges to lie in $[0,D)$. Sums at one vertex use only ten terms. The sentinel is $100D$. Charges are accumulated in signed 64-bit integers and total less than $4\cdot256^2D=2^{48}$. Cache keys are base-257 encodings of four indices and are below $257^4$. Even the full tree has fewer than $2^{34}$ nodes. These bounds also cover the intermediate sums and counts. Index offsets, masks and angle differences fit ordinary 32-bit integers.

## 10. Certified results

The proof run visited 229315 ordered boxes, accepted 213762 leaves and skipped 19534 children by order. The leaves at depths 3 through 7 numbered 10, 1307, 23650, 166552 and 22243. No box was unresolved. The separate minima sufficed for 21504 vertex calls. There were 251968 distinct joint scans. The integer program reports the least accepted lower value after phase charges. **transfer** in Python checks positivity before squaring the lower bound from (2) and rounds down again with Arb.

| Domain | Lower numerator | Surplus over the rounded-up target |
|---|---:|---:|
| $s=23/25$ | 31451597 | 2097169 |
| $18399/20000≤ s≤18401/20000$ | 30503258 | 1148830 |

All entries are in units of $2^{-30}$. The second line follows from one uniform estimate on a continuous interval. The observed lower bound depends on the stopping threshold and is not an estimate of the actual minimum.

## 11. Independent floating-point evaluations and rejection test

**check_four_band_numerically.py** uses the certificate to generate the integer side of a comparison. Its separate evaluator integrates directly in $U$ with 96 Gauss–Legendre points per subinterval, splitting at the supplied phases. It forms the zonal variance and the four amplitude Gram matrices without prefix tables. For 48 quadruples including ties, reversed input and band endpoints it scans all $48^3=110592$ longitude triples without symmetry reductions, subtracting the same analytic loss (4). The executable built with TEST_VERTICES returns the integer minimum for each case. Direct minus integer values ranged from 2.809653 to 6.507413 units, consistent with flooring ten summands.

For 401 additional geometries the diagnostic evaluates the complex mode sums at the anchor and both endpoints. The largest sampled slope of the norm was 1.9610691 and the largest change under permutation, rotation and reflection was $2.220\times10^{-16}$. These samples provide a consistency check only.

Finally the diagnostic lowers every single entry by $\lceil D/200\rceil$ in a temporary input. The deliberately weakened table must fail. The ordinary cover rejected it at elementary indices $(111,119,123,126)$. This run has no role in the proof of (1).
