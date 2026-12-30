# A further symmetry breaking on the branch from $s_2$

Material of 2026-12-05, outside the monograph. It continues `equatorial-pair-family.md`, whose sections it cites.

The two branches that leave the family at $s_2$ are fixed by $στ$; let $A_2^{+}(s)$ be the members of the one whose first equatorial point has a positive ordinate $b$.

*Theorem (secondary symmetry breaking).* There is an inclination $s_\star$ with

$$0.12526040632158 < s_\star < 0.12526040632162,$$

that is 7.196°, and a stationary point of $\mathcal{V}_{s_\star}$ fixed by $στ$, joined to the minimizer of the family at $s_2$ by a continuous curve of stationary points fixed by $στ$, at which the Hessian modulo rotation has a simple eigenvalue 0 with a null direction odd under $στ$. In a neighbourhood of that point and modulo rotation the stationary points of $\mathcal{V}_s$ are exactly:

| inclination | stationary points | symmetry | negative eigenvalues |
|---|---|---|---|
| $s < s_\star$ | $A_2^{+}(s)$ | fixed by $στ$ | 2 |
| $s = s_\star$ | $A_2^{+}(s_\star)$ | fixed by $στ$ | 2, and one eigenvalue 0 |
| $s > s_\star$ | $A_2^{+}(s)$ | fixed by $στ$ | 3 |
| $s > s_\star$ | two further saddles, exchanged by $στ$ | none | 2 each |

The same holds at the mirror image on the other branch from $s_2$.

The proof is in `equatorial-pair-symmetry-breaking.md`: the reduction and the symmetries are proved, and the point, the curve, the eigenvalues and the constants are computer-assisted, by one program in ball arithmetic. The statement is local, and it produces saddles, no local minimum.
