# Four projected modes for two band points and one point in each cap

Supplement to `report.md` §5. This gives a second proof of statement 3 in `minimizers-at-23-25.md`. Once both cap contributions are projected out, four modes suffice. Three fail already at two opposite points on the equator.

## 1. Statement and reduction

Fix $s=23/25$. Let $U$ be uniform on $[-π/2,π/2]$, $T=\operatorname{artanh}(s\sin U)$ and $β=\operatorname{artanh}s$. For $t_b,t_c\in[-β,β]$ put
$$
 q_j=|T-t_j|,\quad r_j=e^{-q_j},\quad H=-\ln\cosh T,\quad
 f_2=H+(q_b+q_c)/4,\quad λ_{bc}=λ_b-λ_c .
$$
In the notation of `mode-bounds.md` §3, $Π_n$ projects orthogonally onto the span of $e^{nT}$ and $e^{-nT}$ in the track $L^2$ space. Write $\hat{r}_{j,n}=(1-Π_n)r_j^n$. Denote the projected expression at a **fixed** angle by
$$
 P_N(t_b,t_c,λ_{bc})=\operatorname{Var}f_2+
 \sum_{n=1}^N\frac{\|e^{\mathrm{i}nλ_{bc}}\hat{r}_{b,n}+\hat{r}_{c,n}\|_2^2}{8n^2}.
$$
For one point in each open cap the two zonal slopes cancel. The two cap terms in mode $n$ are multiples of the two spanning functions, including zero for a pole. Orthogonal projection and omission of the remaining modes therefore give $\mathcal{V}_s(A)≥ P_N$.

**Theorem (computer-assisted).** For all band ordinates and all longitude differences,
$$
 P_4>0.029>0.0270943+2^{-17}.
$$
Four is the least truncation order for this uniform comparison using $P_N$ alone. The result concerns this one value of $s$.

The proof first encloses the bound at a finite set of ordinate pairs for the entire longitude circle (§2). Interpolation of the functions whose squared norms enter $P_4$ covers the intervening ordinates (§3). The certificate and the obstruction at order three are given in §4.

## 2. One polynomial for the whole longitude circle

Use $y=U/π+1/2$ so the track measure is $dy$ on $[0,1]$ and $T(y)=-\operatorname{artanh}(s\cos π y)$. Set $J=256$, $y_i=i/J$ and $t_i=T(y_i)$ for $0≤ i≤ J$. At a vertex $(t_i,t_j)$ one may assume $i≤ j$ by interchange, since the angular dependence is even.

**Zonal moments.** On the three pieces cut at $y_i,y_j$, the field is $H+aT+b_0$ with successive pairs
$$
 (a,b_0)=
 \left(-\frac{1}{2},\frac{t_i+t_j}{4}\right),\quad
 \left(0,\frac{t_j-t_i}{4}\right),\quad
 \left(\frac{1}{2},-\frac{t_i+t_j}{4}\right).
$$
Thus integrals from zero to each node of $1,T,H,T^2,TH,H^2$ give the first and second moments by subtraction and expansion. Subtract the square of the total first moment from the total second moment.

**Angular moments.** Fix $n\in\{1,2,3,4\}$ and put
$$
 p_i=e^{nt_i},\quad A_i=\int_0^{y_i} e^{2nT}\,dy,\qquad
 B_i=\int_{y_i}^1 e^{-2nT}\,dy=A_{J-i}.
$$
The last equality follows by reflection. For a column $r_i^n=e^{-n|T-t_i|}$ its inner products with $e^{nT},e^{-nT}$ are
$$
 l_i=A_i/p_i+(1-y_i)p_i,\qquad m_i=y_i/p_i+p_i B_i.
$$
Split the product of two columns at both nodes. On the middle piece it is constant, $p_i/p_j$. Subtract the components along $e^{nT}\pm e^{-nT}$, which are orthogonal with squared norms $2(A_J\pm1)$. The residual inner product is
$$
 G_{ij,n}=\frac{A_i}{p_i p_j}+(y_j-y_i)\frac{p_i}{p_j}
 +p_i p_j B_j
 -\frac{(l_i+m_i)(l_j+m_j)}{2(A_J+1)}
 -\frac{(l_i-m_i)(l_j-m_j)}{2(A_J-1)} .
$$
Here $A_J>1$ by strict convexity and the zero mean of $T$. These formulas allow coincident ordinates and the two turning latitudes.

**Angular test.** With $z=(1+\cos λ_{bc})/2$ the expression is a polynomial of degree at most four on $[0,1]$,
$$
 P_4=\operatorname{Var}f_2+
 \sum_{n=1}^4\frac{G_{ii,n}+G_{jj,n}+2G_{ij,n}C_n(z)}{8n^2},
 \qquad C_n(z)=\cos(n\arccos(2z-1)).
$$
The polynomials start at $C_0=1$, $C_1=2z-1$ and satisfy $C_{n+1}=2(2z-1)C_n-C_{n-1}$. For the degree-four Bernstein basis $\binom{4}{k} z^k(1-z)^{4-k}$, the coefficient of $z^r$ at index $k$ is $\binom{k}{r}/\binom{4}{r}$ by the binomial theorem, with zero numerator for $k<r$. In particular, if the power coefficients of $P_4$ are $c_0,\ldots,c_4$, its Bernstein coefficient at index $k$ is $\sum_{r=0}^k c_r\binom{k}{r}/\binom{4}{r}$. The five basis functions are nonnegative and sum to one. The finite check in §4 proves that every coefficient of $P_4$ exceeds $59/2000$. Thus at every grid vertex
$$
 P_4>0.0295\qquad\text{for every }λ_{bc}.                 \tag{1}
$$

## 3. Passing from the vertices to all ordinates

Keep the longitudes fixed. Write $Φ$ for the vector whose first entry is $f_2-\mathbb{E} f_2$ and whose next four entries are the projected sums in §1 divided by $\sqrt{8}\,n$. Its squared norm in the direct sum of the five spaces is $P_4$. The vector is a constant plus a function of each ordinate separately.

For a single ordinate $t$ in a grid cell $[a,b]$, choose a random endpoint $\tilde{t}$ with mean $t$, taking $b$ with probability $(t-a)/(b-a)$ and $a$ otherwise. If the ordinate is a node it may be left fixed. Use independent choices for the two points, writing $\widetilde{Φ}$ for the resulting vertex vector. The expectation $\mathbb{E}_*$ below averages over the endpoint choices only. The grid check gives $b-a<h=0.016$ in every cell.

**Error of the mean.** Averaging a function at these endpoints gives the value of its chord at $t$. For each track value $T$ the chord of $|T-t|$ is exact unless $T\in[a,b]$, and its error there is at most $h/2$. Indeed the largest gap occurs at the kink, where it is $2(T-a)(b-T)/(b-a)$. For the function $e^{-n|T-t|}$, adding $n|T-t|$ cancels the derivative jump, leaving a function with second derivative bounded in modulus by $n^2$ on both sides. By the linear interpolation remainder its chord error is at most $n^2(t-a)(b-t)/2≤ n^2 h^2/8$. Hence for the exponential alone the pointwise error is bounded by
$$
 n^2h^2/8+(nh/2)\mathbf{1}_{[a,b]}(T).
$$
The indicator has $L^2$ norm $1/\sqrt{J}$ because the increasing map $y\mapsto T(y)$ gives each cell track probability $1/J$. After division by $n$, the four errors in $L^2$ are at most $h^2/2+h/(2\sqrt{J})$, which also bounds the error for $|T-t|$. Centring and projection are contractions. The phase factors have modulus one. The squared weights sum to $1/16+4/8=9/16$, so the error per point is at most
$$
 ε=\frac{3}{4}\left(\frac{h^2}{2}+\frac{h}{2\sqrt{J}}\right)=0.000471.
$$

**Variance of the choices.** Both $|T-t|$ and $e^{-n|T-t|}/n$ are 1-Lipschitz in $t$. With the same weights the vector contribution of one point is $3/4$-Lipschitz. For endpoint probabilities $p,1-p$, its variance is $p(1-p)$ times the squared distance between the two endpoint vectors. The two centred contributions have zero expected cross term by independence. The mean vector differs from $Φ$ by at most $2ε$ by the triangle inequality. Adding the squared norm of the mean to the two variance bounds gives
$$
 \mathbb{E}_* \|\widetilde{Φ}\|^2
 ≤ (\|Φ\|+2ε)^2+\frac{9h^2}{32}.                  \tag{2}
$$
If $P_4≤0.029$, the right side is below $0.029394$, contradicting (1) at every possible vertex. The argument includes both orderings at neighbouring cells, ties and endpoints. Since each ordinate is rounded independently and all longitude differences were retained, the argument covers the entire closed band. ∎

## 4. Finite certificate and minimal order

In `certify_projection.py`, `prefix` integrates in $y$ separately on all 256 elementary intervals with Acb at 128 bits. The constant moment is exact. Reflection supplies the negative exponential tails, so there are nine numerical integrals per cell. For the other five zonal primitives, `zonal` uses $X=-s\cos π y$, so $T$ and $H$ are the half difference and half sum of $\ln(1+X),\ln(1-X)$. Both logs receive the analytic flag of `acb.integral`. For the four exponential primitives, `mode` uses the meromorphic function $((1+X)/(1-X))^n$. The real path avoids its poles. Every returned integral ball must be finite with imaginary part containing zero. The real enclosures, including their integration errors, enter all subsequent operations.

The routine `gram` evaluates $G_{ij,n}$. The routine `bernstein` converts the four power coefficient lists to degree four. The loop in `certify` tests each coefficient by strict ball comparison. The run covered $(J+1)(J+2)/2=33153$ unordered pairs with repetitions and 165765 coefficients. The minima by index, rounded down, were

| $k$ | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| lower bound | 0.02955482 | 0.03116816 | 0.04862885 | 0.04444909 | 0.06841775 |

The program checks each ordinate spacing and evaluates (2) at the target. The upper enclosure is $0.0293937210031341\pm4.67\times10^{-17}$. The resulting lower bound $0.029$ exceeds $0.0270943+2^{-17}$ by more than $0.001898$.

**Why order three fails.** At $i=j=128$ and $λ_{bc}=π$, odd modes cancel. Through order three the projected bound is just $\operatorname{Var}f_2+G_{ii,2}/8$. The checker encloses this in $0.0268843643940369\pm3.33\times10^{-17}$, strictly below the threshold. Every shorter initial sum is no larger. This example limits the projected bound alone. It gives no counterexample to the variance comparison for actual cap points.

## 5. Replay and numerical checks

From the archive root run

```sh
cd formalization/minimizer-identity-920/two-cap
sha256sum -c SHA256SUMS.txt
uv run --locked python certify_projection.py
OPENBLAS_NUM_THREADS=1 uv run --locked python diagnostic_projection.py
```

The first Python program prints the results recorded in `projection.log`. It uses only the standard library and python-flint, with no external tables, mode coupling or imports from the cover of `identity_two_cap_920.py`. The second prints the results recorded in `diagnostic.log`. Both should end in PASS. The run recorded in `projection.log` used Python 3.13.18 and python-flint 0.9.0, that recorded in `diagnostic.log` NumPy 2.5.3 and SciPy 1.18.1. Last digits of floating-point results can vary.

For a separate numerical evaluation, `direct` in the diagnostic splits the phase integral at both ordinates, applies 64-point Gauss–Legendre quadrature on each part and removes the two exponential columns by weighted QR. The diagnostic evaluates the same five Bernstein coefficients as the certificate and compares the values with independent quadrature and weighted QR. At 72 grid pairs and five angles per pair the largest discrepancy from the Bernstein evaluation was $1.610\times10^{-15}$. In 96 off-grid trials the smallest sampled slack in (2) was $0.0004441029$. These comparisons test implementation details. Only the interval calculation in §4 and the analytic arguments in §1 to §3 enter the proof.
