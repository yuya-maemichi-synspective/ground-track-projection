# Tuning a pseudocylindrical projection

Supplement to `report.md` §8.2: the two families around Kavrayskiy VII, the table of their best members, and what the tuning does. The values are measured on synthetic circular orbits; the plain coefficient of variation stands next to $σ_{\mathrm{ls}}$.

## 1. The families and the orbits

Three orbits (97.4° at 560 km, 51.6° at 420 km, 30° at 500 km), 24 h each, and 94 members of two families $x = \tfrac{3}{2}\,λ\,g(φ)$ around Kavrayskiy VII: A(a), $g = (1 - a)\,g_K + a\,g_U$, where $g_K$ is Kavrayskiy's meridian spacing and $g_U$ the spacing that equalizes the east–west rate of a 97.4° reference orbit; and B(p), $g = \sqrt{1/3}\,\cos^p φ$. Each member is taken with $y = φ$ and with the y-reparameterization of `report.md` §1.2 for the 97.4° reference orbit, $y = \arcsin(\sin φ / \sin 82.6°)$, the ordinate linear in time. With $y = φ$ the principal scales of the maps are bounded, and bounded away from zero, on the latitudes these tracks reach. The ordinate linear in time has an unbounded derivative at 82.6° and is continued by a constant beyond; the 97.4° track passes this latitude and reaches 82.64°.

## 2. The best members

$σ_{\mathrm{ls}}$ / CV over all steps, as written by `numerics/pseudocylindrical/tuning.py` to `numerics/pseudocylindrical/tuning.md`:

| map | 97.4° | 51.6° | 30° | mean |
|---|---|---|---|---|
| Kavrayskiy VII | 0.367 / 0.532 | 0.136 / 0.138 | 0.054 / 0.054 | 0.186 / 0.241 |
| Kavrayskiy VII, y linear in time | 0.371 / 0.538 | 0.134 / 0.136 | 0.053 / 0.053 | 0.186 / 0.243 |
| g_U, y linear in time | 0.333 / 0.340 | 0.379 / 0.371 | 0.230 / 0.221 | 0.314 / 0.311 |
| lowest mean σ_ls: B(0.3), y = φ | 0.358 / 0.511 | 0.137 / 0.139 | 0.053 / 0.053 | 0.183 / 0.234 |
| lowest 97.4° σ_ls: A(0.65), y linear in time | 0.252 / 0.274 | 0.296 / 0.294 | 0.163 / 0.159 | 0.237 / 0.242 |
| lowest maximum σ_ls: A(0.50), y = φ | 0.259 / 0.287 | 0.261 / 0.259 | 0.136 / 0.134 | 0.219 / 0.227 |

**The speed of a step.** The program takes the displacement on the map over the time step. The abscissa is that of the Jacobian at the mean latitude and longitude of the step, applied to the differences of the two coordinates; the ordinate is the difference of $y$ over the step. The definition of `report.md` §2.1 takes the scale of the map along the step at its midpoint, here the midpoint of the arc on the sphere, times the arc length. With $y = φ$, and on the tracks at 51.6° and 30° with either ordinate, the two evaluations agree within 0.0005 in both measures. On the 97.4° track with y linear in time they give, as $σ_{\mathrm{ls}}$ / CV over all steps (`numerics/pseudocylindrical/tuning_turning_latitude_check.py`):

| map | ordinate by differences | by the definition |
|---|---|---|
| Kavrayskiy VII, y linear in time | 0.3711 / 0.5383 | 0.3713 / 0.5391 |
| g_U, y linear in time | 0.3332 / 0.3402 | 0.3569 / 0.3447 |
| A(0.65), y linear in time | 0.2518 / 0.2742 | 0.2523 / 0.2760 |

The three members named lowest in the table of this section are the same by both.

**The steps at the turning latitude.** Of the 8639 steps of the 97.4° track 105 have one end or both beyond 82.6°. For g_U with y linear in time the value over all steps depends on the steps about this latitude, and so does the difference between the two evaluations: over the 8534 steps whose mean latitude is more than 0.05° inside it both give 0.2964, against 0.3332 and 0.3569 over all steps. A(0.65) with y linear in time hardly depends on them: it has 0.2505 and 0.2503 over the same 8534 steps, against 0.2518 and 0.2523. With $y = φ$ the steps about the turning latitude weigh on g_U as well, which has 0.4505 over all steps and 0.3993 over the 8534.

**The start of the sampling.** With the first sample 0 to 9 s after the epoch, $σ_{\mathrm{ls}}$ of g_U with y linear in time on the 97.4° track ranges from 0.3324 to 0.3344 by differences and from 0.3551 to 0.3574 by the definition, and its CV from 0.3400 to 0.3404 and from 0.3443 to 0.3658. The lowest $σ_{\mathrm{ls}}$ of this track over the 94 members is 0.2518 to 0.2519 by differences, at every start for A(0.65) with y linear in time. By the definition it is 0.2521 to 0.2553, at eight of the ten starts for this member and at two for A(0.60) with $y = φ$.

## 3. What the tuning does

Tuning moves the dispersion between inclinations and hardly lowers its mean: the lowest mean in either family is 0.183 against 0.186 for Kavrayskiy VII, and the two members of the table with the lowest value on the 97.4° track have means of 0.237 and 0.219. The SSO track can be brought from 0.37 down to 0.25–0.26 only by raising the 51.6° track from 0.14 to 0.26–0.30 and the 30° track from 0.05 to 0.14–0.16. On the 97.4° track the y-reparameterization alone changes the value of Kavrayskiy VII little, from 0.3669 to 0.3711, and lowers that of g_U from 0.4505 to 0.3332; it leaves the east–west speed as it is (`report.md` §8.1).
