# Symmetry breaking at the three degeneracies

Material of 2026-12-05, outside the monograph. It continues `equatorial-pair-family.md`, whose sections it cites.

At each of $s_1$, $s_2$, $s_3$ one block of the Hessian has a simple null vector, and by `equatorial-pair-family.md` §8 the Hessian is nonsingular in the six other directions of the slice that fixes the common rotation, with 2, 1 and 0 negative eigenvalues among them. The null vector is a latitude shift at $s_1$, with signs $(-, +)$, fixed by $τ$; at $s_2$ and $s_3$ it is a mixed tilt, with signs $(-, -)$, fixed by $στ$.

*Theorem (symmetry breaking).* The three degeneracies lie in

$$\tfrac{2387}{20000} < s_1 < \tfrac{239}{2000}, \qquad \tfrac{769}{6250} < s_2 < \tfrac{1231}{10000}, \qquad \tfrac{1803}{5000} < s_3 < \tfrac{361}{1000}.$$

In a neighbourhood of the minimizer of the family at $s_j$ and modulo rotation, the stationary points of $\mathcal{V}_s$ are the minimizers of the family and exactly two further branches, which exist on one side of $s_j$:

| degeneracy | side | each branch is fixed by | the two are exchanged by | negative eigenvalues | variance against $\mathcal{E}_{\mathrm{e}}(s)$ |
|---|---|---|---|---|---|
| $s_1$ | $s > s_1$ | $τ$ | $σ$ | 3 | above |
| $s_2$ | $s > s_2$ | $στ$ | $σ$ and $τ$ | 2 | above |
| $s_3$ | $s < s_3$ | $στ$ | $σ$ and $τ$ | 0 | below |

Along the branches the displacement from the family is of the order $\sqrt{\lvert s - s_j \rvert}$ and the variance differs from $\mathcal{E}_{\mathrm{e}}(s)$ by a term of the order $(s - s_j)^2$; both branches are nondegenerate modulo rotation. The branches from $s_3$ are strict local minima of $\mathcal{V}_s$ among all p2 configurations. At $s_j$ itself the minimizer of the family is the only stationary point of the neighbourhood, degenerate in one direction: a saddle at $s_1$ and $s_2$, a strict local minimum at $s_3$.

The proof is in `equatorial-pair-symmetry-breaking.md`, with the expansion of the variance to fourth order along the two displacements and the constants of the branches. The reduction is proved there; the brackets and the signs of the two coefficients that decide the side are computer-assisted, by one program for each degeneracy. The statement is local. The three degeneracies lie below 21.15°, where Mercator is the only minimizer (`mercator-limit.md` §2), so the branches bear on the local structure of $\mathcal{V}_s$ and not on its minimizers.
