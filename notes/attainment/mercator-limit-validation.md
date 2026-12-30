# The Mercator limit: evaluation and validation

Companion to `mercator-limit.md`, whose sections it cites with the name of the file. The notation is that of `mercator-limit.md`, with $s = \sin ι$ for the effective inclination $ι$. The first two sections serve `mercator-limit.md` §2, with runs of 2026-12-05 and 2026-12-07; the last two serve `mercator-limit.md` §3 to §6. The checks of the lower bounds themselves are in `mode-bounds.md` §11.

## 1. Evaluation: up to 40.54°

For `mercator-limit.md` §2, `formalization/crossing/two_point_bound_check.py` encloses $\mathcal{L}_s(ξ_b, ξ_c)$ at $s = \frac{59}{100}$ on a grid of 256 cells per latitude, and `joint_variance_check.py` encloses $\mathcal{L}_{s,κ} - \mathcal{V}_s(A_{\mathrm{M}})$, with $A_{\mathrm{M}}$ Mercator as in `mercator-limit.md`, on boxes it bisects until the bound is positive; both work in binary64 interval arithmetic with outward steps on the functions of the programs of `classification.md` §5, with $B$ tabulated at the multiples of $\frac{1}{8192}$, $B_{\mathrm{pair}}$ at the multiples of $\frac{1}{1024}$ from enclosures of $1 + \cos nθ$ on 512 cells of $θ$, and the zonal variance as $\mathbb{E}[(f - c)^2] - (\mathbb{E}[f - c])^2$ with a fixed center $c$. `check_multi_point.py`, written separately, covers both statements in binary64 with explicit margins: each elementary result is widened by $10^{-13}$ relative to $1 + \lvert x \rvert$; the minimum over $θ$ comes from the values at the midpoints of 4096 cells and bounds of the derivatives in $θ$; $\lvert T - t \rvert$ is bounded directly; $B$ is the mpmath interval table of `check_mercator_range.py` and $\mathcal{V}_s(A_{\mathrm{M}})$ the mpmath bound of `check_transition.py`; and it builds its own subdivision. For the last step of `mercator-limit.md` §2, `check_shared_longitudes.py` runs the same subdivision on four intervals of $s$ in $[\frac{61}{100}, \frac{31}{50}]$ and, for $κ = 2$ on boxes of width at most $\frac{1}{8}$ where the first bound fails, encloses $\min_I \mathbb{E} \inf_{λ_{bc} \in I} B^{\ast}$ on 512 cells of $λ_{bc}$: lower bounds of $\sum_n c_{m,n} r^n (1 + \cos nλ_{bc})$ are tabulated at the multiples of $\frac{1}{2048}$ of $r$ for each cell, each radius has its own index, and the sum over the 512 panels is formed for each cell, in integers after rounding down to multiples of $2^{-40}$, before the minimum over the cells. `check_shared_angle.py`, written separately on the functions of `check_multi_point.py`, does the same with 1024 cells of $λ_{bc}$, values at the midpoints of the cells and bounds of the derivatives in $λ_{bc}$.

## 2. Validation: up to 40.54°

**The enclosures of `mercator-limit.md` §2.** Runs of 2026-12-05. `formalization/crossing/result_multi_point.txt` is the output of `check_multi_point.py`.

| | `two_point_bound_check.py`, `joint_variance_check.py`, binary64 intervals | `check_multi_point.py`, binary64 with margins |
|---|---|---|
| upper bound of $\mathcal{V}_{59/100}(A_{\mathrm{M}})$ | 0.005693707769006 | 0.005693707769006 |
| $s = \frac{59}{100}$: smallest lower bound of $\mathcal{L}_s(ξ_b, ξ_c) - \mathcal{V}_s(A_{\mathrm{M}})$ on the 16512 cells | 1.9297e-4, on cell (134, 121) | 2.9668e-4, on cell (135, 121) |
| $[\frac{59}{100}, \frac{61}{100}]$, $κ = 2$: boxes over the eight intervals of $s$, smallest lower bound of $\mathcal{L}_{s,κ} - \mathcal{V}_s(A_{\mathrm{M}})$ | 1115, 7.61e-7 | 1012, 3.34e-7 |
| $κ = 3$ | 2543, 1.92e-7 | 2469, 2.24e-6 |
| $κ = 4$ | 5269, 1.12e-6 | 5084, 2.50e-7 |
| all $κ$ | 8927, 1.916e-7 | 8565, 2.505e-7 |
| time | 1 s and 6 s | 5 s |

Cells and boxes are numbered and subdivided independently in the two columns, and the smallest bounds occur where the enclosures are widest. The second column tabulates $B_{\mathrm{pair}}$ on finer grids of $r$ and $θ$ and encloses $\ln 2$ where the first uses $\frac{69}{100}$. In `numerics/conformal/checks/occupancy_multi_point_check.py`, whose checks of the bounds themselves are in `mode-bounds.md` §11, the smallest values found by search over the latitudes, minus $\mathcal{V}_s(A_{\mathrm{M}})$:

| $s$ | $\mathcal{L}_s(ξ_b, ξ_c)$ | $\mathcal{L}_{s,2}$ | $\mathcal{L}_{s,3}$ | $\mathcal{L}_{s,4}$ |
|---|---|---|---|---|
| 0.59 | +5.2e-4 | +1.7e-3 | +6.3e-3 | +9.4e-3 |
| 0.60 | −9.5e-5 | +1.1e-3 | +5.6e-3 | +8.7e-3 |
| 0.61 | −7.4e-4 | +4.2e-4 | +4.9e-3 | +7.9e-3 |
| 0.62 | −1.4e-3 | −2.9e-4 | +4.1e-3 | +7.0e-3 |
| 0.65 | −3.8e-3 | −2.7e-3 | +1.5e-3 | +4.3e-3 |

The first two columns have their smallest value at $ξ ≈ \pm 0.05$; the third near $ξ$ = (−0.71, −0.62, 0.40) and the fourth near $\pm 0.64$, $\pm 0.73$. The search is a Nelder–Mead descent from 12 random starts for each entry.

**The enclosure of `mercator-limit.md` §2 with one longitude difference.** Runs of 2026-12-05. `formalization/crossing/result_shared_angle.txt` is the output of `check_shared_angle.py`.

| $[\frac{61}{100}, \frac{31}{50}]$, four intervals of $s$ | `check_shared_longitudes.py`, binary64 intervals | `check_shared_angle.py`, binary64 with margins |
|---|---|---|
| $κ = 2$: boxes, smallest lower bound of the variance minus $\mathcal{V}_s(A_{\mathrm{M}})$ | 974, 5.87e-7 | 921, 5.50e-8 |
| $κ = 2$: evaluations of the bound with one $λ_{bc}$ | 1205 | 1126 |
| $κ = 3$ | 2070, 3.19e-7 | 2026, 1.94e-6 |
| $κ = 4$ | 4255, 2.66e-7 | 4077, 2.37e-6 |
| all $κ$ | 7299, 2.664e-7 | 7024, 5.505e-8 |
| time | 21 s | 16 s |

Both programs were run with NumPy 2.5.3; `check_shared_longitudes.py` gives the same 12 results, digit for digit, with NumPy 2.2.6. In `numerics/conformal/checks/occupancy_multi_point_check.py`, with 361 values of $λ_{bc}$, the smallest $\mathcal{L}^{\ast}_s - \mathcal{V}_s(A_{\mathrm{M}})$ found by search over the two latitudes is +1.65e-3, +9.2e-4, +1.39e-4, −6.95e-4 at $s$ = 0.61, 0.62, 0.63, 0.64, at $ξ ≈ \pm 0.13$ for the first three and $\pm 0.35$ for the last, each with the minimum over $λ_{bc}$ at $λ_{bc} = π$; at the same latitudes $\mathcal{L}_{s,2} - \mathcal{V}_s(A_{\mathrm{M}})$ is +1.17e-3, +4.4e-4, −3.3e-4, −7.5e-4.

**The enclosure of `mercator-limit.md` §2 with one cone point in each cap.** Runs of 2026-12-07 with NumPy 2.5.3. `check_gap_projection.py` works on the functions of `joint_variance_check.py`: 1024 panels of the phase, the interval of $s$ entering the zonal field and the six projected modes as an interval, 512 cells of $λ_{bc}$ with $\cos nλ_{bc}$ enclosed on each, $α_j$ and $ν_j$ the projection coefficients of the midpoints, and the projection bound evaluated on the boxes of $κ = 2$ of width at most $\frac{1}{4}$ on which $\mathcal{L}_{s,2}$ does not suffice. `check_two_cap_projection.py` is written separately on the functions of `check_multi_point.py`, with 2048 panels, 512 cells of $λ_{bc}$ with the variation of $\cos nλ_{bc}$ bounded by $n$ times half the length of a cell, and every product and mean widened by explicit margins; `formalization/crossing/result_two_cap_projection.txt` is its output.

| $[\frac{31}{50}, \frac{13}{20}]$ | `check_gap_projection.py`, binary64 intervals | `check_two_cap_projection.py`, binary64 with margins |
|---|---|---|
| intervals of $s$ | 4 of length $\frac{1}{200}$, then 5 of length $\frac{1}{500}$ | 30 of length $\frac{1}{1000}$ |
| $κ = 2$: boxes, smallest lower bound of the variance minus $\mathcal{V}_s(A_{\mathrm{M}})$ | 1396, 7.87e-7 | 3426, 1.85e-7 |
| $κ = 2$: evaluations of the projection bound | 2147 | 6116 |
| $κ = 3$ | 15257, 1.49e-8 | 33998, 1.72e-9 |
| $κ = 4$ | 22724, 1.01e-8 | 58723, 4.53e-8 |
| running time | 19 s and 36 s | 74 s and 103 s in two runs |

The smallest bounds occur where the enclosures are widest and say nothing on the distance of the bounds from $\mathcal{V}_s(A_{\mathrm{M}})$. In floating point: `numerics/conformal/checks/occupancy_pole_triangle_check.py` gives the margins 0.001856 and 0.011129 of $\mathcal{L}^{\mathrm{P}}_s$ with two and six modes at $s = 0.64$, $ξ_b = ξ_c = 0$, where the minimum over $λ_{bc}$ is at 114.33° and 152.94°; `projection_explore.py` minimizes the bound with 24 modes over $(ξ_b, ξ_c, λ_{bc})$ and finds −6.05e-5 at $s = 0.62$, $ξ = \mp 0.9791$, and −3.98e-3 at $s = 0.779$.

## 3. Evaluation: the classes

The programs are in `formalization/attainment-gap/`.

**For `mercator-limit.md` §5.** `formalization/attainment-gap/check_one_cap.py` is the enclosure behind the theorem of `mercator-limit.md` §5, with $N = 5$.

- **The cover:** ten slabs $[\frac{650 + 5m}{1000}, \frac{655 + 5m}{1000}]$; 48 closed cells for each $ξ_j$ on $[-1, 1]$, taken as the 19600 ordered triples with repetitions; 96 cells of radius $\frac{π}{96}$ for each of $θ$ and $ψ$ on the full circle; 512 panels of equal probability in the phase.
- **The fields** on a panel, for all parameters of a box, are enclosed in ball arithmetic at 96 bits (Arb, through python-flint) and rounded outwards to integers in units of $2^{-14}$. The step function $e$ is the lower end of $\mathsf{E}_n$ on the panel over the slab, which is at the upper end of the slab and the lower end of the panel.
- **The Gram matrices** of the step functions after the projection are computed in integer arithmetic and rounded down; products with the enclosed cosines, the square roots and the division by $8 n^2$ are rounded in the safe direction, in units of $2^{-28}$.
- **The comparison:** $\mathcal{V}_s(A_{\mathrm{M}})$ at the upper end of the slab from twelve terms of the series of the dilogarithm with the bound $\frac{u^{13}}{169 (1 - u)}$ on the rest, rounded up. A triple of cells whose zonal term alone exceeds $\mathcal{V}_s(A_{\mathrm{M}})$ by more than $\frac{1}{1000}$ is discharged for all angles; for the others all $96^2$ pairs of angular cells are tested, the modes being added until the margin exceeds $\frac{1}{1000}$ or all five are in, and then the margin has to be positive.

On $[\frac{13}{20}, \frac{7}{10}]$ the run has 770284335 boxes, none unresolved. The smallest margin of a slab is between $\frac{268485}{2^{28}}$ and $\frac{269340}{2^{28}}$, just above the threshold $\frac{1}{1000}$ of the early discharge, on the eight slabs up to $\frac{69}{100}$, $\frac{254952}{2^{28}}$ on the ninth and $\frac{73325}{2^{28}}$ on the last. `crosscheck_one_cap.py` evaluates the lemma in floating point at four configurations.

**For `mercator-limit.md` §4.** `formalization/attainment-gap/check_two_band_gap.py` is the enclosure behind the theorem of `mercator-limit.md` §4.

- **The cover:** 45 slabs of $s$, of width $\frac{1}{500}$ from 0.65 to 0.68, $\frac{1}{1000}$ to 0.69 and $\frac{1}{2000}$ to 0.70; the rectangle $[0, 1] × [-1, 1]$ of $(ξ_b, ξ_c)$ by bisection, a box being dropped only if it lies strictly outside the triangle; 256 cells of $λ_{bc}$; 2048 panels of equal probability in the phase.
- **The fields** are enclosed in ball arithmetic at 96 bits and rounded outwards to integers in units of $2^{-17}$, the ordinates in units of $2^{-16}$; the powers $r_j^n$ come from a table of the exponential with outward integer products.
- **The first bound** uses a table of lower values of $B$ at radii $\frac{i}{4096}$, from $B_0$, $B_{32}$ and $B_{40}$ of `classification.md` §2, at the radius rounded down.
- **The second bound:** the coefficients $a_\pm$ come from a floating-point least-squares fit, which the inequality for $d_j$ does not require to be accurate; Gram entries, square roots and the division by $8 n^2$ are rounded in the safe direction in integer arithmetic.
- **The comparison:** as for `mercator-limit.md` §5; a box is discharged when its margin exceeds $2^{-15}$.

On $[\frac{13}{20}, \frac{7}{10}]$ the run has 5806 boxes discharged by the first bound and 13495 by the second on all 256 cells, 3460526 boxes in all, none unresolved. The smallest margin is $\frac{524928}{2^{34}} = \frac{4101}{2^{27}}$, on the slab $[\frac{1397}{2000}, \frac{1398}{2000}]$, just above the threshold of the discharge. `diagnostic_two_band_gap.py` evaluates the two bounds in floating point at three points.

**The range $[\frac{7}{10}, \frac{71}{100}]$.** `check_two_band_071.py`, `check_three_band_071.py` and `check_four_band_071.py` in the same directory are the three programs above and below with other parameters, and `check_mercator_071.py` runs them in turn and encloses the sines of the twelve inclinations of `fleet-optimum.md` against $\frac{7}{10}$ and $\frac{71}{100}$.

- **`mercator-limit.md` §4:** 30 slabs, of width $\frac{1}{2000}$ to 0.705, $\frac{3}{10000}$ to 0.708 and $\frac{1}{5000}$ to 0.710; 4096 panels of the phase in place of 2048; the same 24 modes, 256 cells of $λ_{bc}$ and threshold $2^{-15}$. 9043 boxes discharged by the first bound and 34745 by the second, 8903763 boxes in all, none unresolved; smallest margin $\frac{524384}{2^{34}} = \frac{16387}{2^{29}}$, on $[0.7025, 0.7030]$, and $\frac{528599}{2^{34}}$ on the last slab.
- **`mercator-limit.md` §5:** five slabs of width $\frac{1}{500}$; 56 cells for each $ξ_j$ in place of 48, the 30856 ordered triples; the same five modes, 512 panels and 96 cells for each angle. 612564750 boxes, none unresolved; smallest margin $\frac{243657}{2^{28}}$, on the last slab.
- **`mercator-limit.md` §6:** one slab; the same four modes, 256 panels, grid of 48 and target $\frac{1}{256}$, with bisection up to 64 cells for each ordinate. 1145 boxes discharged by the zonal bound and 71114 by the grid, none unresolved; smallest margin $\frac{1048789}{2^{28}}$.

`diagnostic_mercator_071.py` evaluates the three bounds in floating point at one configuration of each class at $s = 0.71$.

**The range $[\frac{71}{100}, \frac{18}{25}]$.**

- **`mercator-limit.md` §4:** `check_two_cap_consistency_072.py`, a program of its own for the lemma on the coupling of the first two modes, with the fields, tables and step functions of the program for `mercator-limit.md` §4 above: five slabs of width $\frac{1}{500}$, 4096 panels, 24 modes, 256 cells of $λ_{bc}$ in $[0, π]$, the constant $\frac{17}{16}$ verified on each slab, and a discharge threshold of $2^{-10}$. The last term of the lemma is bounded from below by the square of the distance from zero of the enclosed real part, divided by an upper bound of the denominator, in integer arithmetic. 95 boxes are discharged by the first bound, 472 by the projection bound and 1260 with the last term, each of the last two kinds on all 256 cells, 443487 boxes in all, none unresolved; smallest margin $\frac{16778306}{2^{34}}$, on the last slab. `diagnostic_two_cap_consistency_072.py` evaluates the lemma in floating point at three configurations, with the orthogonal splitting against cap points placed at given positions.
- **`mercator-limit.md` §5:** `check_three_band_072.py`, which imports `check_three_band_071.py` and runs its enclosure with ten slabs of width $\frac{1}{1000}$ and 96 cells for each $ξ_j$, the 152096 ordered triples. 5896144515 boxes, none unresolved; smallest margin $\frac{268438}{2^{28}}$, just above the threshold of the early discharge. With 64 cells and slabs of width $\frac{1}{500}$ the same program leaves 1312 boxes unresolved on $[0.718, 0.720]$.
- **`mercator-limit.md` §6:** `check_four_band_072.py`, which imports `check_four_band_071.py` and runs its enclosure on the slab $[\frac{71}{100}, \frac{18}{25}]$. 1214 boxes discharged by the zonal bound and 113192 by the grid, none unresolved; smallest margin $\frac{1048671}{2^{28}}$.

**The range $[\frac{18}{25}, \frac{77}{100}]$,** for `mercator-limit.md` §6. `check_four_band_077.py` runs the same enclosure through the loop of `check_four_band_072.py`, with parameters of its own, chosen for these notes: the list of slabs, six of width $\frac{1}{200}$ from 0.720, seven of width $\frac{1}{500}$ from 0.750 and six of width $\frac{1}{1000}$ from 0.764; the cover of the ordinates starting at 16 cells in place of 8; and one further level of bisection, 256 cells. A slab enters the enclosures as one interval of $s$, with $\mathcal{V}_s(A_{\mathrm{M}})$ at its upper end, and the cover starts from all ordered quadruples of cells at its first level, so both are parameters of the method. With the first level at 8 cells the program stops on $[0.73, 0.74]$ at its check of the range of the integer fields: for a cell at the edge of the band the enclosure of the distance $\lvert T - t \rvert$ reaches below zero, and that of $e^{-4 \lvert T - t \rvert}$ above 2, where the function is at most 1. The run discharges 41493 boxes by the zonal bound and 11580601 by the grid, none unresolved, in 350 s; the smallest margin of a slab is between $\frac{1048579}{2^{28}}$ and $\frac{1048980}{2^{28}}$, set by the threshold of the subdivision. Coarser parameters fail: slabs of width $\frac{1}{100}$ leave 14497 boxes on $[0.74, 0.75]$, of width $\frac{1}{200}$ 5784 on $[0.755, 0.76]$, of width $\frac{1}{500}$ 4238 on $[0.764, 0.766]$, and 128 cells with width $\frac{1}{1000}$ 326 on $[0.766, 0.767]$.

Each of the two programs for `mercator-limit.md` §5 and §6 on this range imports the program for its class on $[\frac{7}{10}, \frac{71}{100}]$ and supplies the slabs and the number of cells.

**The range $[\frac{18}{25}, \frac{779}{1000}]$, second program for `mercator-limit.md` §6.** `crosscheck_four_band_077.py` with `crosscheck_four_band_077.cpp` takes nothing from the programs above.

- **The tables of an anchor** are computed in ball arithmetic at 128 bits. The phase has 256 cells. On each cell the integrals of $e^{2nT} = \big(\frac{1 + x}{1 - x}\big)^n$ for $n ≤ 4$, of $T$, $T^2$, $-\ln\cosh T = \frac{1}{2} \ln(1 - x^2)$, its square and its product with $T$, with $x = s \sin U$, are enclosed by the rigorous integration of Arb, the integrands being analytic. Prefix sums give, for nodes $i ≤ k$, $\mathsf{G}^{(n)}_{ik} = e^{-n(t_i + t_k)}\,\mathbb{E}[e^{2nT}; U < U_i] + e^{-n(t_k - t_i)} \frac{k - i}{256} + e^{n(t_i + t_k)}\,\mathbb{E}[e^{-2nT}; U > U_k]$, and the first and second moments of $\ln\cosh T$ and of the distances $\lvert T - t_i \rvert$, from which $\operatorname{Var} f$ at a vertex is a sum over its nodes and pairs of nodes. $\mathcal{V}_s(A_{\mathrm{M}})$ is the dilogarithm of Arb.
- **Binary64.** The tables are handed over as binary64 numbers, each within $1.2 × 10^{-16}$ of the exact value, the radius of its ball included. A bound at a vertex uses fewer than 100 table entries and fewer than 200 operations on numbers of modulus below 16; $10^{-9}$ is added to every threshold for these, where they amount to less than $10^{-11}$. The program is compiled with `-fno-fast-math -ffp-contract=off`.
- **The longitudes at a vertex:** the values on a mesh of 12 points in each longitude, $λ_2$ over half a turn by the symmetry $λ \mapsto -λ$; a cell is settled with its bound when that is within $\frac{1}{4096}$ of the smallest mesh value found, or at 96 points; otherwise it is halved in each longitude. The cosines of the mesh come from the tables.
- **The cover:** bisection of the cube of the four node indices in its widest side; a box is dropped only if it lies strictly outside the ordered quadruples or has $U_1 + U_2 + U_3 + U_4 < 0$ throughout; a box of one cell that fails is counted as unresolved. The bound of a vertex is computed once and kept, rounded down to binary32.

The driver passes the two bounds of the second derivatives with each anchor: 13 and 820 for the eleven anchors from 0.720 to 0.770, 14 and 830 for the four from 0.770 to 0.779. The run accepts 2782106 boxes on 3202864 vertices for the first group and 1582684 boxes on 1880070 vertices for the second, none unresolved, in 884 s on two cores; the narrowest side of an accepted box is two cells at 0.770 in the first group and at 0.776 and 0.779, and four cells at the other anchors. Each anchor's smallest value after the losses is 0.003906, set by the subdivision.

**The range $[\frac{18}{25}, \frac{77}{100}]$,** for `mercator-limit.md` §4. `check_two_cap_077.py` writes tables in ball arithmetic at 96 bits and runs `two_cap_077_cover.cpp`, which it compiles at each run with `c++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off`. The C++ program computes with binary64 intervals, each operation widened to the neighbouring numbers on both sides.

- **The grid:** 4097 nodes of the phase, step $δ = \frac{π}{4096}$; the ordinates $t_i$, $\ln\cosh t_i$ and $e^{\pm t_i}$ at the nodes are enclosed in ball arithmetic and widened.
- **The scalar products in closed form.** With $A_i = \mathbb{E}\big[\mathbf{1}_{U ≤ U_i}\,e^{-2n(t_i - T)}\big]$ and $x_i = \frac{i}{4096}$, for $i ≤ k$: $\langle r_i^n, r_k^n \rangle = e^{-n(t_k - t_i)} (A_i + x_k - x_i + A_{4096 - k})$, $\langle r_i^n, e^{n(T - β)} \rangle = e^{n(t_i - β)} (A_i + 1 - x_i)$ and $\langle r_i^n, e^{-n(T + β)} \rangle = e^{-n(t_i + β)} (x_i + A_{4096 - i})$, with $β = \operatorname{artanh} s$. The Gram matrix of the two cap functions has the diagonal $A_{4096}$ and the off-diagonal entry $e^{-2nβ}$; its eigenvectors are the even and the odd combination, and its smaller eigenvalue is the difference of the two entries. $A_i = e^{-2n(t_i - t_{i-1})} A_{i-1}$ plus the integral over one cell, taken by Simpson's rule on the linear interpolant of $T$, with an error of at most $\frac{1}{4096} \big(2 n δ^2 + \frac{(2 n δ)^4}{2880}\big)$.
- **The zonal part:** the exact integrals of the piecewise linear interpolant of $f_2$ and of its square on the three pieces of the phase, less $16 δ^2$; $\mathcal{V}_s(A_{\mathrm{M}})$ from above by 16 terms of the dilogarithm and a bound of the rest.
- **The first bound:** the table of $B$ at radii $\frac{i}{4096}$ in units of $2^{-30}$, on 256 panels of the phase with the radius rounded down, with the source $b$ on the panels before a split and $c$ after it; any split gives a lower bound.
- **The bound of the lemma:** the sum over 24 modes is a cosine polynomial in $λ_{bc}$, evaluated with integer coefficients in units of $2^{-30}$ and a cosine table in units of $2^{-20}$, the rounding charged to the constant, at the nodes of 32, 128 or 512 cells of $[0, π]$, less $\frac{1}{8} \sum_n n^2 \lvert b_n \rvert$ times the square of the cell; the last term is enclosed on each cell of $λ_{bc}$ through $\cos λ_{bc}$.
- **The cover:** bisection of $[0, \frac{π}{2}] × [-\frac{π}{2}, \frac{π}{2}]$ in the wider side, a rectangle being dropped only if it lies strictly outside the triangle; a rectangle of one cell that fails ends the run.

The run accepts 352644 rectangles over the 26 anchors, on 373838 vertices, of which 164447 are settled by the first bound alone, none unresolved. The smallest accepted value at an anchor is between $\frac{131096}{2^{34}}$ and $\frac{159307}{2^{34}}$; it is set by the subdivision, which stops at the threshold. The driver encloses $0.76922337 < \sin 50.2842° < 0.76922338$. `diagnostic_two_cap_077.py` evaluates the bounds in floating point at five configurations.

**The range $[\frac{77}{100}, \frac{311}{400}]$,** for `mercator-limit.md` §4. `check_two_cap_three_modes.py` runs the enclosure of `check_two_cap_077.py` on a copy of `two_cap_077_cover.cpp` with nine replacements, each required to occur once. They set 40 modes in the projection bound; 2048 cells of $λ_{bc}$ after 32, 128 and 512; the margin $2^{-15}$; the constants 49 and 740 of the losses; the values 0.002, 0.0012 and 0.0008 at which the refinement in $λ_{bc}$ stops; and they insert `two_cap_three_modes_fragment.cpp`, a third bound at a vertex, taken on each cell of $λ_{bc}$ where the bound of the lemma on two modes is below 0.002. The bounds behind the tables hold on this range as in the paragraph on `mercator-limit.md` §5 below, with $\lvert f_2'' \rvert ≤ (\frac{1}{2} + s)\,\mathsf{b} + \mathsf{a}^2 < 17$.

- **The coefficients:** $l_n$ and $r_n$ for $n ≤ 3$ are the midpoints of the intervals of the tables of `check_two_cap_077.py`, and $\mathsf{q}_n$ the lower end of its interval.
- **A cell of $λ_{bc}$** of width $η_λ$ with left end $λ_0$: with $c_n = l_n + r_n e^{\mathrm{i} n λ_0}$, $\lvert \hat{\mathsf{Z}}_{n,σ}(λ_{bc}) - c_n \rvert ≤ ε_n = \lvert r_n \rvert\,n\,η_λ$ plus the widths of the intervals and the error of the cosine table. With $d_n(w) = \lvert w^n - c_n \rvert$, $\lvert w^n - \hat{\mathsf{Z}}_{n,σ}(λ_{bc}) \rvert^2 ≥ d_n^2 - 2 ε_n d_n$, so the sum of the lemma is at least $Φ(w) - 2 \sum_n \mathsf{q}_n ε_n d_n(w)$ with $Φ = \sum_n \mathsf{q}_n d_n^2$.
- **A square of the disk** with centre $w_0$ and half-diagonal $η$, and $m ≥ \lvert w \rvert$ on it: $Φ(w) ≥ Φ(w_0) - \lvert \nabla Φ(w_0) \rvert\,η - \frac{1}{2} K η^2$ with $\nabla Φ = 2 \sum_n \mathsf{q}_n (w_0^n - c_n)\,\overline{n w_0^{n-1}}$ and $K = \sum_n \mathsf{q}_n \big(2 n^2 m^{2n-2} + 2 n (n - 1)\,m^{n-2} (m^n + \lvert c_n \rvert)\big)$, since the second derivative of $\lvert φ \rvert^2$ along a unit direction has modulus at most $2 \lvert φ' \rvert^2 + 2 \lvert φ \rvert \lvert φ'' \rvert$ for a polynomial $φ$; and $d_n(w) ≤ d_n(w_0) + n m^{n-1} η$.
- **The search:** the square $[-1, 1]^2$ is divided in four, repeatedly. A square that misses the disk is dropped. A square is a leaf when its bound is within $2^{-20}$ of the smallest value of $Φ - 2 \sum_n \mathsf{q}_n ε_n d_n$ found at a centre in the disk, or when its side is $2^{-13}$. The result is the smaller of that smallest value less $2^{-20}$ and the bounds of the leaves of the second kind, less $10^{-11}$. This bound alone is computed in binary64 to nearest, in fewer than 200 operations on numbers below 128, whose rounding the last term exceeds; all other quantities are outward intervals.

The run accepts 99919 rectangles over the 16 anchors, on 108253 vertices, of which 33209 are settled by the first bound alone, none unresolved. The smallest accepted value at an anchor is between $\frac{524370}{2^{34}}$ and $\frac{551699}{2^{34}}$.

**The range $[\frac{311}{400}, \frac{973}{1250}]$,** for `mercator-limit.md` §4. `check_two_cap_gram.py` runs the program of the range before with ten anchors, the margin $2^{-18}$ and one round of the coupling of the two caps in `two_cap_three_modes_fragment.cpp`. For a cell of $λ_{bc}$: the search over the disk is done for each cap with $μ_n = 0$; then $μ_n$ is set to the sum over the two caps of $w^n - c_n$ at the two minimizers found, $ϱ_n$ to the lower end of $\mathsf{k}_n$ over the upper end of $\mathsf{q}_n$, less a relative $10^{-12}$, so that $\mathsf{q}_n ϱ_n ≤ \mathsf{k}_n$ for the lower end of $\mathsf{q}_n$ that the search uses; and the two searches are repeated with the targets $c_n - ϱ_n μ_n$. The constant $\sum_n \mathsf{q}_n ϱ_n (2 ϱ_n + 1) \lvert μ_n \rvert^2$ of the lemma is deducted with a relative $10^{-12}$ and $10^{-11}$ for its rounding, and the larger of the two results is kept. The run accepts 74447 rectangles over the ten anchors, on 80597 vertices, none unresolved; the smallest accepted value at an anchor is between $\frac{65825}{2^{34}}$ and $\frac{69907}{2^{34}}$.

**The range $[\frac{18}{25}, \frac{77}{100}]$,** for `mercator-limit.md` §5. `check_three_band_077.py` with `three_band_077_cover.cpp` has the construction of the program for `mercator-limit.md` §4 on this range: tables in ball arithmetic at 96 bits, outward binary64 intervals in C++, compiled at each run with the same options.

- **The grid:** 2049 nodes of the phase, step $δ = \frac{π}{2048}$, 20 modes.
- **The Gram entries in closed form:** with $A_i$ and its recurrence as for `mercator-limit.md` §4, for $i ≤ k$, $\mathsf{G}^{(n)}_{ik} = e^{-n(t_k - t_i)} (A_i + x_k - x_i + A_{2048 - k}) - c_i c_k / A_{2048}$ with $c_i = e^{n(t_i - β)} (A_i + 1 - x_i)$.
- **The zonal part:** with $g = -\ln\cosh T - \frac{1}{4} T$ and $q_j = \lvert T - t_j \rvert$, $\operatorname{Var} f_3 = \operatorname{Var} g + \sum_j \big(\frac{1}{16} \operatorname{Var} q_j + \frac{1}{2} \operatorname{Cov}(g, q_j)\big) + \frac{1}{8} \sum_{j<l} \operatorname{Cov}(q_j, q_l)$, each term from prefix integrals of the piecewise linear interpolants of $T$, $T^2$, $g$, $g^2$ and $Tg$; $\lvert f_3'' \rvert ≤ 17$ on a smooth piece, and $16 δ^2$ is deducted once.
- **A vertex** is the sum of a constant, a term for each of its three nodes and a term for each of its three pairs, so the tables are indexed by pairs of nodes. Each $L_{jl}$ is evaluated on 128 nodes of the circle with integer coefficients in units of $2^{-30}$ and a cosine table in units of $2^{-20}$, the rounding charged to the constant.
- **The angles:** first the sum of the three separate minima on 128 nodes; if that leaves the vertex below $\frac{1}{80}$, the common minimum over the meshes of 16, 32, 64 and 128 nodes in each angle, with the loss of the second lemma.
- **The cover:** bisection of the cube of the three node indices in its widest side, a box being dropped only if it lies strictly outside the ordered triples; a box of one cell that fails ends the run.

The run accepts 10244357 boxes over the 16 anchors, on 10642391 vertices, of which 3088077 are settled by the separate minima, none unresolved. The smallest accepted value at an anchor is between $\frac{1048577}{2^{30}}$ and $\frac{1048607}{2^{30}}$, set by the subdivision, which stops at the threshold. `diagnostic_three_band_077.py` evaluates the bound with 5 and 20 modes and $\mathsf{F}_{20}$ in floating point at four configurations and their mirror images.

**The range $[\frac{77}{100}, \frac{779}{1000}]$,** for `mercator-limit.md` §5. `check_three_band_779.py` runs the same enclosure. It takes the tables from `check_three_band_077.py` and compiles a copy of `three_band_077_cover.cpp` in which three expressions are replaced, each required to occur a stated number of times: the margin $2^{-10}$ by $2^{-12}$ in the two tests of a box, and the constants 1200 and 80 of the losses by 860 and 32. The anchors are the eleven of the proof, and the width passed with an anchor is the larger of its two slabs. The bounds behind the tables hold on this range: for the error of $A_i$, $\lvert \partial_U T \rvert ≤ 1$ and $\lvert \partial_U^2 T \rvert ≤ \mathsf{b} < 8$, where the bound $\frac{s}{1 - s^2} + \frac{2 s^3}{(1 - s^2)^2}$ of `mercator-limit.md` §4 is 8.10 at $\frac{779}{1000}$; for the zonal part, $\lvert f_3'' \rvert ≤ (1 + s)\,\mathsf{b} + \mathsf{a}^2 < 17$. The run accepts 2121518 boxes over the eleven anchors, on 2197752 vertices, none unresolved. The smallest accepted value at an anchor is between $\frac{262148}{2^{30}}$ and $\frac{262341}{2^{30}}$.

**For `mercator-limit.md` §6.** `formalization/attainment-gap/check_four_band_gap.py`, with the C source `four_band_angles.c` for the search on the grid, which it compiles with `cc` at each run, is the enclosure behind the theorem of `mercator-limit.md` §6, with $N = 4$ and $M = 48$.

- **The cover:** five slabs $[\frac{65 + m}{100}, \frac{66 + m}{100}]$; the ordered ordinates by cells of $[-1, 1]$, 8 for each ordinate at the first level, with nondecreasing indices and repetitions, bisected in every coordinate up to 32 cells, and 64 on the last two slabs; 256 panels of equal probability in the phase.
- **The fields** are enclosed in ball arithmetic at 96 bits and rounded outwards to integers in units of $2^{-14}$; the step function is the floor of the midpoint, and the root mean square of the panel errors, rounded up, is the norm error.
- **The zonal bound** alone discharges a box when it exceeds the target. Otherwise the pair tables of $F$ are formed with lower integers of the cosines at the grid angles, which is the safe direction because all $G_{jl,n}$ are nonnegative, and $\frac{5}{4 M^2}$ takes the place of $\frac{π^2}{8 M^2}$.
- **The grid search** returns the minimum over all $48^3$ vertices in 64-bit integers, skipping a scan of the last longitude when the sum of the three separate minima cannot improve the best value. A search that stops early below the cutoff of a box certifies nothing, and the box is subdivided.
- **The comparison:** as for `mercator-limit.md` §5; the target is a margin of $\frac{1}{256}$.

On $[\frac{13}{20}, \frac{7}{10}]$ the run has 5009 boxes discharged by the zonal bound and 129820 by the grid, none unresolved, and the smallest margin $\frac{1048598}{2^{28}}$, on the slab $[\frac{67}{100}, \frac{68}{100}]$. `crosscheck_four_band_gap.py` evaluates the truncation and the full variance in floating point at four configurations and tests the C routine against an enumeration in Python on a grid of 12.

## 4. Validation: the classes

For `mercator-limit.md` §5:

- **Replay.** `check_one_cap.py` ends with `PASS` in 28 s, with output identical to `formalization/attainment-gap/certificate_one_cap.log` apart from the version and time lines. `crosscheck_one_cap.py` reproduces its log in the four values of the bound to 12 digits; the residuals of its two identities are 4e-16 to 7e-16, as in the log.
- **By hand.** The three inequalities of the proof and the norm of a step approximation; the direction of the monotonicity of $\mathsf{E}_n$ in $s$ and in the phase; the cover of the ordered triples and of the two circles; the comparison at the upper end of a slab.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_three_band_check.py` codes the bound from the lemma, with a Gauss–Legendre rule on the pieces of the phase between the ordinates of the band points, and computes no enclosure.

| quantity | programs of the enclosure | binary64, coded from the notes |
|---|---|---|
| $\mathcal{L}^{\mathrm{P}}_{s,3,5} - \mathcal{V}_s(A_{\mathrm{M}})$ at $s = 0.70$, three band points at $ξ = -0.33$, 120° apart | 0.01163963 in `crosscheck_one_cap.py` | smallest value over all band points and angles 0.011628, at $ξ = -0.322$ |
| smallest $\mathcal{L}^{\mathrm{P}}_{s,3,5} - \mathcal{V}_s(A_{\mathrm{M}})$ on $[\frac{13}{20}, \frac{7}{10}]$ | at least $\frac{73325}{2^{28}}$ = 0.000273 by the enclosure | 0.0173, 0.0147, 0.0116 at $s$ = 0.65, 0.675, 0.70 |

The enclosure of `mercator-limit.md` §5 rests on the one program.

For `mercator-limit.md` §4:

- **Replay.** `check_two_band_gap.py` ends with `PASS` in 22 s, with output identical to `check_two_band_gap.log` apart from the version and time lines. `diagnostic_two_band_gap.py` reproduces its log apart from those lines.
- **By hand.** The inequality for $d_j$, with the orthogonality of the even and the odd function; the reduction to the triangle; the dependence on $λ_{bc}$ through $\cos nλ_{bc}$; the corollary.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_two_band_check.py` uses the functions of the notes for $\mathcal{L}_{s,2}$ and $\mathcal{L}^{\mathrm{P}}_s$ (`numerics/conformal/checks/occupancy_multi_point_check.py`, `numerics/conformal/checks/occupancy_pole_triangle_check.py`), which take nothing from `check_two_band_gap.py`, and computes no enclosure.

| quantity | `diagnostic_two_band_gap.log` | binary64, functions of the notes |
|---|---|---|
| $s = 0.65$, $ξ = (0.975, -0.975)$, 145°: first bound, second bound, less $\mathcal{V}_s(A_{\mathrm{M}})$ | +0.01087580, −0.00009431 | +0.01087622, −0.00009431 |
| $s = 0.70$, $ξ = (0.947, -0.947)$, 180° | +0.00869081, −0.00025167 | +0.00869098, −0.00025167 |
| $s = 0.70$, $ξ = (0.790, -0.790)$, 180° | +0.00080469, +0.00078220 | +0.00080438, +0.00078220 |
| smallest value of the larger of the two bounds less $\mathcal{V}_s(A_{\mathrm{M}})$ at $s = 0.70$ | at least $\frac{4101}{2^{27}}$ = 0.0000306 on the whole interval, by the enclosure | 0.000787, by 60 descents |

The first bound of the notes' functions is $\mathcal{L}_{s,2}$ itself, with its pair term, which vanishes at these three points. The enclosure of `mercator-limit.md` §4 rests on the one program.

For `mercator-limit.md` §6:

- **Replay.** `check_four_band_gap.py` ends with `PASS` in 6 s, with the C helper built by GCC 13.3.0, and its output is identical to `check_four_band_gap.log` apart from the version, compiler and time lines. `crosscheck_four_band_gap.py` reproduces its log apart from those lines.
- **By hand.** The norm on the direct sum and the errors $d_j$, with the weights 144, 36, 16, 9 over 1152 of the program; the expansion of $F$ and the bound on its second derivatives; the interpolation in three coordinates, with the convex combination of the vertex values; $π^2 < 10$; the offsets of the six pair tables in the C source, the symmetry under the reversal of the longitudes and the pruning; the cover of the ordered ordinates under bisection; the proof of the concluding theorem of `identification.md`.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_four_band_check.py` codes the truncation of `mode-bounds.md` §6, with a Gauss–Legendre rule on the pieces of the phase, and computes no enclosure.

| quantity | programs of the enclosure | binary64, coded from the notes |
|---|---|---|
| smallest $\mathcal{V}^{(4)}_s - \mathcal{V}_s(A_{\mathrm{M}})$ at $s$ = 0.65, 0.675, 0.70 | at least $\frac{1048598}{2^{28}}$ = 0.003906 on the whole interval, by the enclosure | 0.0281, 0.0264, 0.0242, by 60 descents |
| $\mathcal{V}^{(4)}_s - \mathcal{V}_s(A_{\mathrm{M}})$ at the equatorial square, $s = 0.65$ | 0.02829227 | the smallest value 0.02806 lies below it, at $ξ = \pm 0.175$ |

The enclosure of `mercator-limit.md` §6 rests on the one program.

For the range $[\frac{7}{10}, \frac{71}{100}]$:

- **Replay.** `check_mercator_071.py` ends with `PASS` in 96 s, with Python 3.13.18, NumPy 2.5.3, python-flint 0.9.0 and GCC 13.3.0: 68 s, 24 s and 2 s for the three programs. Every line of the three logs other than the version, compiler and time lines is reproduced. `diagnostic_mercator_071.py` reproduces its log apart from those lines.
- **The programs against those above.** Each differs from its counterpart for $[\frac{13}{20}, \frac{7}{10}]$ in the list of slabs and its unit, in the closing test on the upper end, and in the resolution stated in §3: the number of panels for `mercator-limit.md` §4 and of cells for `mercator-limit.md` §5. `four_band_angles.c` is the same file.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_071_check.py`, with the functions of the notes:

| configuration at $s = 0.71$, bound less $\mathcal{V}_s(A_{\mathrm{M}})$ | `diagnostic_mercator_071.log` | binary64, functions of the notes |
|---|---|---|
| two band points at $ξ = \pm 0.798$, 180°: 24-mode projection bound; first bound | +0.0003507792; +0.0003324901 | +0.0003507792; +0.0003324782 |
| three band points at $ξ = -0.325$, 120° apart: five modes | +0.0102560785 | +0.0102560785 |
| four band points at $ξ = \pm 0.27$ in two antipodal pairs, staggered by 90°: four modes | +0.0231756282 | +0.0231756282 |

The first bound of `diagnostic_mercator_071.log` changes from +0.0003322605 to +0.0003324901 between its two orders of quadrature.

For the range $[\frac{71}{100}, \frac{18}{25}]$:

- **Replay.** `check_two_cap_consistency_072.py` ends with `PASS` in 5 s, with output identical to its log apart from the version and time lines; `diagnostic_two_cap_consistency_072.py` reproduces its log in all values of the bounds, with residuals of its identity of 3e-16 to 1e-15, as in the log.
- **By hand.** The form of the coefficients of the projection with real $u, v, d, e$ and the bound by the real part; the eigenvalues of the Gram matrix; the enclosure of the coefficients; the constant $\frac{17}{16}$ for all $s$ of a slab.
- **The derived runs.** `check_three_band_072.py` ends with `PASS` in 223 s, `check_four_band_072.py` in 4 s and `check_four_band_077.py` in 350 s; their logs are in the same directory. Each imports the program for its class on a lower range, leaves it as it is, and supplies the slabs and the number of cells; the logs are identical, apart from the version and time lines, to those of copies of the imported programs with these values written in. For the third, `crosscheck_four_band_077.py` is a separately written enclosure of the same range; the two others have none.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_mode_consistency_check.py` codes the lemma on two modes of `mode-bounds.md` §4 with $h = \operatorname{artanh} s$ and $\mathsf{R} = 1$, by a complex least-squares fit on the nodes of a Gauss–Legendre rule, and computes no enclosure.

| quantity | `diagnostic_two_cap_consistency_072.log` | binary64, coded from the notes |
|---|---|---|
| $s = 0.72$, $ξ = (0.807, -0.807)$, 180°: projection bound less $\mathcal{V}_s(A_{\mathrm{M}})$; last term of the lemma | −0.0000973989; 0.0187507136 | −0.0000973989; 0.0187507136 |
| the same point: first bound less $\mathcal{V}_s(A_{\mathrm{M}})$ | −0.0000953946 | −0.0000953487, with $\mathcal{L}_{s,2}$ of the notes |
| smallest value of the larger of the first bound and the bound of the lemma, less $\mathcal{V}_s(A_{\mathrm{M}})$, at $s$ = 0.71, 0.72 | at least $\frac{16778306}{2^{34}}$ = 0.000977 on the whole interval, by the enclosure | 0.00815, 0.00714, by 40 descents |

**The range $[\frac{18}{25}, \frac{77}{100}]$, `mercator-limit.md` §4.**

- **By hand.** The finite sum as a lower bound, and the two bounds as bounds of it, from the proofs of `classification.md` §2; every constant of the lemma on the second derivatives; the chord inequality in three coordinates in turn and the acceptance of a rectangle; the rotated form of the last term of the coupling lemma; the scalar products in closed form, the recurrence for $A_i$ and its error; the error of the zonal part; the rest of the series of $\mathcal{V}_s(A_{\mathrm{M}})$; the test of the program for dropping a rectangle and its acceptance test against the proof.
- **Replay.** `check_two_cap_077.py` ends with `PASS` in 17 s, compiled with GCC 13.3.0, with output identical to its log apart from the version and time lines; `diagnostic_two_cap_077.py` reproduces its log in all values of the bounds.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_two_cap_077_check.py` codes $\mathsf{F}_{40}$ of `mercator-limit.md` §4 with the cap coefficients in the unit disk, on the nodes of a Gauss–Legendre rule, and computes no enclosure.

| quantity | programs of the enclosure | binary64, coded from the notes |
|---|---|---|
| $s = 0.77$, both band points on the equator, 127.2°: projection bound less $\mathcal{V}_s(A_{\mathrm{M}})$; last term; sum | −0.0000035345; 0.0002586930; +0.0002551585 | −0.0000035345; 0.0002586930; +0.0002551585 |
| the same at the inclination 50.2842°: sum | +0.0003899368 | +0.0003899368 |
| $\mathsf{F}_{40}$ less the larger of the two bounds, 200 random points of the range with the cap coefficients in the disk, 20 of them at the poles | | positive, smallest 0.0126 |
| second differences of $\mathsf{F}_{40}$ with step $10^{-3}$, 300 random points, a third of them with the two band phases within 0.002, a seventh with the cap coefficients on the unit circle | constants 120 and 1100 of the lemma | at most 0.41 in a band phase and 2.04 in $s$ |
| smallest value of the larger of the two bounds less $\mathcal{V}_s(A_{\mathrm{M}})$ at the inclination 50.2842° | above $2^{-17}$ = 0.0000076 on the whole range, by the enclosure | 0.000390, by 30 descents |

**The range $[\frac{18}{25}, \frac{77}{100}]$, `mercator-limit.md` §5.**

- **By hand.** The finite sum and the projection bound as its lower bound; the constants of the lemma on the second derivatives; the acceptance of a box at eight vertices and the interpolation; the Gram entries in closed form; the expansion of the zonal variance and the prefix formulas for the mean of $q_j$, its variance and the two kinds of covariance; the test of the program for dropping a box, its acceptance test and its losses against the proof.
- **Replay.** `check_three_band_077.py` ends with `PASS` in 38 s, compiled with GCC 13.3.0, with output identical to its log apart from the version and time lines; `diagnostic_three_band_077.py` reproduces its log in all values of the bounds, with residuals of 6e-17 to 4e-15.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_three_band_077_check.py` codes $\mathsf{F}_{20}$ of `mercator-limit.md` §5 and takes the projection bound from `numerics/conformal/checks/occupancy_gap_three_band_check.py`; it computes no enclosure.

| quantity | programs of the enclosure | binary64, coded from the notes |
|---|---|---|
| $s = 0.77$, $ξ_j = -0.335$, longitudes 120° apart: projection bound less $\mathcal{V}_s(A_{\mathrm{M}})$ with 5 modes; with 20; $\mathsf{F}_{20}$ with the cap point at the pole | −0.0003945189; +0.0028538802; +0.0030491733 | −0.0003945189; +0.0028538802; +0.0030491733 |
| the same at the inclination 50.2842° | −0.0002235374; +0.0030287000; +0.0032262543 | −0.0002235374; +0.0030287000; +0.0032262543 |
| $\mathsf{F}_{20}$ less the projection bound, 200 random points of the range with the cap coefficient in the disk, 20 of them at the pole | | positive, smallest 0.0010 |
| second differences of $\mathsf{F}_{20}$ with step $10^{-3}$, 300 random points, a third of them with two band phases within 0.002, a seventh with the cap coefficient on the unit circle | constants 80 and 1200 of the lemma | at most 0.47 in a band phase and 7.08 in $s$ |
| smallest value of the projection bound with 20 modes less $\mathcal{V}_s(A_{\mathrm{M}})$ at $s = 0.77$; at 50.2842° | above $2^{-10}$ = 0.00098 on the whole range, by the enclosure | 0.002854; 0.003029, at $ξ_j = -0.334$, 120° apart, by 30 descents |

**The range $[\frac{77}{100}, \frac{311}{400}]$, `mercator-limit.md` §4.**

- **By hand.** The bound of the lemma on three modes as a lower bound of $\mathsf{F}_{40}$; the constants 49 and 740; the three inequalities of §3 for a cell of $λ_{bc}$ and a square of the disk, and the result of the search as a lower bound; the nine replacements against the proof; the rounding of the binary64 part.
- **By solver.** `formalization/smt/attainment_two_cap_779.smt2`: the bounds on $T$ and its derivatives for $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ and every partial sum up to 49 and 740, unsatisfiable when negated, with Z3 5.4.2 on 2026-12-19.
- **Run.** `check_two_cap_three_modes.py` ends with `PASS` in 424 s on two cores on 2026-12-10, compiled with GCC 13.3.0; its output is `check_two_cap_three_modes.log`.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_two_cap_three_modes_check.py` codes the bound on three modes of `mode-bounds.md` §4, with the minimum over the disk by a polar grid and a descent, and the bound on a square of §3; it computes no enclosure.

| quantity | enclosure | binary64, coded from the notes |
|---|---|---|
| a sampled value of $\sum_n \mathsf{q}_n \lvert w^n - \hat{\mathsf{Z}}_n(λ_{bc}) \rvert^2$ on a square and a cell of $λ_{bc}$, less the bound of §3 there; 300 random cases, 400 samples each | | positive, smallest 0.0000106 |
| $\mathsf{F}_{40}$ less the bound on three modes, 200 random points of the range with the cap coefficients in the disk | | positive, smallest 0.0109 |
| second differences of $\mathsf{F}_{40}$ with step $10^{-3}$, 300 random points with $0.771 ≤ s ≤ 0.7765$, a third of them with the two band phases within 0.002, a seventh with the cap coefficients on the unit circle | constants 49 and 740 of the lemma | at most 0.30 in a band phase and 2.21 in $s$ |
| smallest value of the larger of the bound on three modes and $\mathcal{L}_{s,2}$, less $\mathcal{V}_s(A_{\mathrm{M}})$, at $s$ = 0.77, 0.775, 0.777, 0.7775, 0.778 | above $2^{-15}$ = 0.0000305 up to 0.7775 | 0.001553, 0.000593, 0.000197, 0.000097, −0.000004, at the equator and a longitude difference of 128.8° to 129.9°, by 12 descents |

**The range $[\frac{311}{400}, \frac{973}{1250}]$, `mercator-limit.md` §4.**

- **By hand.** The choice of $ϱ_n$ and the constant in the fragment against the lemma on three modes with the two caps together.
- **Run,** on 2026-12-10 with Python 3.13.18, python-flint 0.9.0, NumPy 2.5.3, SciPy 1.18.1 and GCC 13.3.0, ending with `PASS`: `check_two_cap_gram.py` in 2873 s on two cores. `check_two_cap_three_modes.py`, run again with the fragment that holds the coupling of the two caps, switched off, reproduces its log apart from the header and the time.
- **A separate evaluation,** in binary64, without an enclosure: `numerics/conformal/checks/occupancy_gap_two_cap_gram_check.py` for the bound with the Gram matrix.

| quantity | proved or enclosed | binary64 |
|---|---|---|
| bound with three modes and the Gram matrix at the band points of the family, less $\mathcal{V}_s(A_{\mathrm{M}})$, at $s$ = 0.7775, 0.778, 0.7785, 0.779 | above $2^{-18}$ over all band points up to 0.7784 | +0.000230, +0.000129, +0.000028, −0.000073; with six modes coupled +0.000236, +0.000135, +0.000034, −0.000068 |

**The range $[\frac{77}{100}, \frac{779}{1000}]$, `mercator-limit.md` §5.**

- **By hand.** The constants 32 and 860 of the lemma on this range; that the bounds behind the tables of the program hold up to $\frac{779}{1000}$; the three replacements in the source against the acceptance test of the proof.
- **By solver.** `formalization/smt/attainment_three_band_779.smt2`: the bounds on $T$ and its derivatives for $\frac{77}{100} ≤ s ≤ \frac{779}{1000}$ and every partial sum up to 32 and 860, unsatisfiable when negated, with Z3 5.4.2 on 2026-12-19.
- **Run.** `check_three_band_779.py` ends with `PASS` in 17 s on 2026-12-10, compiled with GCC 13.3.0; its output is `check_three_band_779.log`.
- **A separate evaluation.** `numerics/conformal/checks/occupancy_gap_three_band_779_check.py`, with $\mathsf{F}_{20}$ and the projection bound of the checks for the range before; it computes no enclosure.

| quantity | enclosure | binary64, coded from the notes |
|---|---|---|
| largest $\lvert \partial_U T \rvert$ and $\lvert \partial_U^2 T \rvert$ at $s = 0.779$, 20001 phases | below 0.7975 and 3.06, by the lemma | 0.7974; 1.9814 |
| second differences of $\mathsf{F}_{20}$ with step $10^{-3}$, 300 random points with $0.771 ≤ s ≤ 0.778$, a third of them with two band phases within 0.002, a seventh with the cap coefficient on the unit circle | constants 32 and 860 of the lemma | at most 0.46 in a band phase and 8.82 in $s$ |
| smallest value of the projection bound with 20 modes less $\mathcal{V}_s(A_{\mathrm{M}})$ at $s$ = 0.77, 0.775, 0.778, 0.778818, 0.779 | above $2^{-12}$ = 0.000244 on the whole range | 0.002854, 0.001703, 0.000991, 0.000794, 0.000750, at $ξ_j = -0.334$ to $-0.336$, 120° apart, by 30 descents |

**The range $[\frac{18}{25}, \frac{779}{1000}]$, `mercator-limit.md` §6: the second program.**

- **Its tables** against a quadrature written separately, in binary64 with 40 Gauss–Legendre nodes on each of 4000 cells: $\mathsf{F}_4$ at four random vertices and longitudes at $s = 0.77$ agrees to $2 × 10^{-11}$.
- **The constants of the lemma,** `numerics/conformal/checks/occupancy_gap_four_band_077_check.py`: on 20001 phases the largest $\lvert \partial_U T \rvert$ is 0.7836 and the largest $\lvert \partial_U^2 T \rvert$ 1.8914 at $s = 0.77$, against 0.7837 and 2.76; the second differences of $\mathsf{F}_4$ with step $10^{-3}$ at 300 random points, a third of them with two phases within 0.002 and a fifth with a phase within 0.02 of the edge of the band, are at most 0.68 in a band phase and 4.66 in $s$, against 13 and 820. For $s$ between 0.771 and 0.778 they are at most 0.64 and 7.50, against 14 and 830, and at $s = 0.779$ the two derivatives of $T$ are at most 0.7974 and 1.9814, against 0.7975 and 3.06.
- **The constants of the three lemmas on the second derivatives, by solver.** `formalization/smt/attainment_*.smt2`, eight files run by `formalization/run.py` with Z3 5.4.2 on 2026-12-19: the algebraic steps of the proofs of `mercator-limit.md` §4, §5 and §6 as implications between polynomial inequalities, every case unsatisfiable when negated. Covered: the bounds on $T$ and its four derivatives with the two Lipschitz constants on both ranges of $s$, $\lvert 2 s^2 - 1 - x^2 \rvert ≤ s^2$, every partial sum up to the constants 120 and 1100, 49 and 740, 80 and 1200, 32 and 860, 13 and 820, 14 and 830. `formalization/attainment_inputs.py`, run on 2026-12-10, checks their inputs: as identities in sympy the closed forms of the derivatives of $T$ in the phase and in $s$, the derivatives in $s$ as functions of $T$ and the two Lipschitz constants at $T = \operatorname{artanh} s$; as enclosures in Arb $\operatorname{artanh} \frac{77}{100} < 1.03$, the length of the range of $f$ at $\frac{77}{100}$ and $\frac{779}{1000}$, $e^{-1} < \frac{1}{2}$, $4 e^{-2} < 1$ and the sums over the modes; 27 checks, all holding. By hand: the monotonicity that places the largest values at the upper ends of the ranges, the passage from the derivatives of $r_j^n$ and $f$ to those of the norms and the variance, and the convexity of $\mathcal{V}_s(A_{\mathrm{M}})$.
- **The smallest value of $\mathsf{F}_4$,** by 40 descents: 0.021951 at $s = 0.72$, 0.013626 at 0.77, 0.013791 at the inclination 50.2842° and 0.011618 at 0.779, at $ξ = \pm 0.328$, $\pm 0.429$, $\pm 0.427$ and $\pm 0.443$ with the longitudes of the two-ring family. The program proves more than $\frac{1}{256}$ = 0.003906.
- **The two programs** for `mercator-limit.md` §6 on $[\frac{18}{25}, \frac{77}{100}]$ agree in the statement they prove, a margin above $\frac{1}{256}$, by different bounds: enclosures over boxes with slabs of $s$ in one, values at vertices with second derivatives in the other.

The survey of `mercator-limit.md` §3 is `numerics/conformal/checks/occupancy_gap_survey.log` with `numerics/conformal/checks/occupancy_gap_two_band_check.log` for the values off the grid, in binary64, with the functions of `numerics/conformal/checks/occupancy_multi_point_check.py` and `numerics/conformal/checks/occupancy_pole_triangle_check.py` for the three bounds; the longitude difference is taken on 721 values and the projection uses 24 modes, with 6 and 12 in the log.
