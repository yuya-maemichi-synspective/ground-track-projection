# Numerical exploration: a double point at a pole

Exploratory material of 2026-12-05, outside the monograph. It continues `closure.md` and `classification.md`.

The values are numerical and enter no proof. The generalized configurations with a double point at the north pole and two further cone points were minimized over the two latitudes and the longitude difference, from 40 random starts for each $s$ (`numerics/conformal/checks/occupancy_collision_check.py`, item 10 of its output):

| $s$ | $\mathcal{E}_{\mathrm{M}}$ | best with a double point at the pole | the two other points | minimum of the two-ring family |
|---|---|---|---|---|
| 0.6 | 0.006192 | 0.006192 | both at the south pole | none |
| 0.8 | 0.031752 | 0.031752 | both at the south pole | 0.041575 |
| 0.85 | 0.049238 | 0.049238 | both at the south pole | 0.040054 |
| 0.9 | 0.080373 | 0.074062 | −44.60°, opposite meridians | 0.038062 |
| 0.95 | 0.148140 | 0.112206 | −48.56°, opposite meridians | 0.035908 |
| 0.99 | 0.338745 | 0.221532 | −53.09°, opposite meridians | 0.034280 |

Up to $s = 0.85$ the search returns Mercator. From 0.9 on, generalized configurations with one double point at a pole have a smaller variance than Mercator; by `closure.md` §6 they are not local minima of $\mathcal{V}_s$, and their variance is far above that of the minimum of the two-ring family. By `classification.md` §4 they are not minimizers at any inclination: a minimum within one type of collision is a different object from a minimizer of $\mathcal{V}_s$.
