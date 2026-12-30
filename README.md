# Ground-track map projection

Which world-map projection draws satellite ground tracks as continuous curves that move at a uniform apparent speed, for a fleet of low-Earth-orbit satellites. This archive holds the study: a main text, supplements with the mathematics, a register of open questions, the programs behind the computer-assisted statements, a Python prototype and three single-file viewers.

**Status.** As of 2026-12-27 the viewer application, kept in its own repository outside this archive, opens on Lee's conformal tetrahedral map in the oblique aspect (`report.md` §7.2); Peirce quincuncial stays selectable for comparison. For the fleet of the case study the main text recommends this map among the conformal maps with four cone points (`report.md` §7.2 and §9.3): it lowers the mean and the maximum of σ_ls by 17% and 16% relative to Peirce quincuncial, with the meridian pair at 35°W and 24 h windows from each satellite's own epoch.

## About this work

This is personal research by Yuya Maemichi. It is not a publication or product of his employer and does not represent its views.

## Where to start

| to | read |
|---|---|
| see the decision, the recommendation and the rules of rendering | this file |
| read the analysis, the measurements and the comparison of the candidates | `report.md`, the main text |
| find a document, a program or a result with its status | `index.md` |
| follow the mathematics | the supplements in the directories of `notes/`, in the order of `index.md` |
| see what is open | `open-questions.md` |
| find the ground of a statement of the main text | `claim-sources.md` |
| look up a symbol | `notation.md` |
| rerun a check | `formalization/README.md`; `uv run --locked python check_refs.py` for the section references |
| see the recommended map with the tracks of the fleet | Figures 2 and 3 of `report.md`, in §7.2 |
| try the recommended map | `viewers/oblique-lee.html`, opened in a browser; `viewers/peirce.html` shows Peirce quincuncial and `viewers/kavrayskiy7.html` Kavrayskiy VII |

## Goal

Render satellite ground tracks on a world map such that:

1. Each track is visually continuous.
2. The map is conformal, so that the apparent speed of a track at a point does not depend on its heading.
3. The apparent speed of a point moving along the track is as uniform as possible across all plotted orbits.

The first two are requirements and the third is the objective: a map that cuts the tracks or gives up conformality is not chosen for a more uniform speed (`report.md` §1). Equal area and fidelity of shape in the large are out of scope.

## What the study finds

In the order of `report.md`, each with its status:

1. For a conformal map the fluctuation of apparent speed along a track is, up to the variation of the ground speed, the dispersion of the log scale factor over the track. The variance of the log apparent speed is that of the log scale factor plus that of the log ground speed and twice their covariance (§2.3; proved), and on the tracks of the fleet σ_ls differs from the dispersion of the log scale factor by at most 0.005 on each conformal map of the tables of §7.1 and on the recommended map (§7.2; numerical). The same dispersion under the occupancy measure of an orbit needs no propagated track, and under the area measure it scores the map alone (§2.3).
2. The conformal maps that tile the plane have one of four signatures of cone points (§3; proved).
3. Under the area measure the regular tetrahedron, Lee's map, has the least dispersion over all four signatures (§4; proved, and known within its own signature).
4. For one non-equatorial orbit of inclination i, Mercator's value is the infimum over configurations of four cone points below an effective inclination, min(i, 180° − i), of 51.15°. From there on an optimal configuration exists; it is identified up to 51.17° and on an open interval about 66.93°, and open elsewhere (§5; computer-assisted).
5. On synthetic circular orbits the ranking of the named projections changes with the inclination (§6; numerical).
6. For the twelve satellites of the case study, Lee's map in an oblique aspect with its meridian pair at 35°W lowers the mean and the maximum of σ_ls by 17% and 16% relative to Peirce quincuncial, with 24 h windows from each satellite's own epoch; both reductions vary with the longitude of the pair and the start of the window, and §7.2 gives the ranges over the longitudes and the starts computed (numerical). The configuration with the lowest fleet mean found under the occupancy measures is a near-regular tetrahedron; the member of its two-parameter family with the lowest fleet mean found numerically is a strict local minimum among all configurations of four cone points, up to rotation about the Earth's axis (computer-assisted), and its global optimality is open.
7. A cylindrical map with an optimized ordinate, which scrolls in one axis and stops short of the poles, reaches a fleet mean of 0.097 or a maximum of 0.183, on two different maps, under a cap of 3 on its axis ratio (§8; numerical).

## Decision and recommendation

Decision (2026-10-16): **Peirce quincuncial** over Kavrayskiy VII. The priority set at the start — continuity first, scale uniformity second — is kept. Kavrayskiy VII cannot tile the plane (adjacent copies touch only at the equator and leave lens-shaped gaps at high latitude), so it must be shown as one map with every track of the fleet cut about once per orbit; choosing it would have reversed the priority. Peirce is conformal, so the apparent speed of a track does not depend on its heading and local shapes are kept, and it keeps all 12 satellites at σ_ls 0.20–0.23 (a speed factor of at most 1.26) with no cuts; Kavrayskiy VII reaches 0.37 (factor 1.44) on the SSO group. A Kavrayskiy VII viewer is kept as a separate file for comparison.

Decision (2026-12-27): **Lee's conformal tetrahedral map in the oblique aspect** succeeds Peirce quincuncial as the map on which the application opens. Settled on 2026-12-11 for this map: the meridian pair at 35°W, where the nearest cone point is 7.0° from land in the 110m land polygons of Natural Earth, which leave out small islands (`report.md` §7.2); the plane turned so that the meridian edge is vertical with north up; the regular member, without a tilt that would centre a face on a place. Its advantage over Peirce quincuncial depends on the inclinations of the fleet: for one orbit under its occupancy measure the dispersion of ln k is above that of Peirce at effective inclinations from 8.8° to 15.5° and from 53.1° to 64.4° and below it elsewhere (`report.md` §7.2; numerical), and no orbit of the fleet lies in these two ranges. No inverse map is built, and the application does not use one; the near-regular configuration M\* is not implemented.

## Rendering rules and statements of this page

The analysis, the measurements and the comparison of the candidates are in `report.md`: the metrics and the protocol of evaluation in §2, the maps that tile the plane in §3.2, single maps under the area measure and on synthetic orbits in §6, the fleet in §7, the maps that scroll in one axis in §8. This section holds the rules by which Peirce's map is drawn and tiled.

### Cuts and tiling

- A track on Peirce's map crosses the edges of the square 1.8 to 1.9 times per orbit on prograde orbits at 500 km with inclinations from 15° to 82.6° and 2.1 times on a sun-synchronous one at 97.4° (the edges are the four half-meridians through the cone points, south of the equator); a single-meridian cut is crossed 0.9 and 1.1 times per orbit (`report.md` §3.2). For rendering, a track is split into polylines at the cuts: a segment that crosses one of the four southern half-meridians through the cone points (longitude 0°, 90°, 180°, 270°, south of the equator) is dropped, and the track ends and restarts there. The test is exact, does not depend on the step, and works on a single segment.
- Peirce quincuncial tiles the plane. With the base square centered at the origin and half-side L (south pole at the corners), a point (x, y) is placed in tile (a, b) as ((−1)^(a+b)·x + 2La, (−1)^(a+b)·y + 2Lb), i.e. odd tiles are rotated by 180°. Coastlines and tracks continue smoothly across the edges, so a scrollable 2-D view shows no cut. The splitting remains: every track and coastline is split at the cuts into pieces of the base square, and each piece is drawn under the four tile transforms. The tiling repeats by pure translation with period 2 tiles in each axis; a 2×2 block of tiles is its unit cell, and a viewer renders that block once and fills the screen with it. Every single tile already contains the whole sphere once; the 2-tile period concerns orientation only. Implementation note: draw the base-square pieces under each of the four tile transforms. Folding an unwrapped polyline by translations alone leaves each tile with only the pieces of one orientation class, because translations are a proper subgroup of the tiling group.

## Application and prototypes

- **The viewer application** — two maps: the oblique Lee map of `report.md` §7.2, on which it opens, and Peirce quincuncial. It is kept in its own repository and is not part of this archive; that repository holds its design, its measurements and the correspondence between the terms of this archive and its code. `report.md` remains the reference for the projection, the tiling and the metrics.
- **`viewers/peirce.html`, `viewers/kavrayskiy7.html`** — single-file viewers, frozen. `viewers/peirce.html` is the reference the application was checked against; `viewers/kavrayskiy7.html` is the only viewer on Kavrayskiy VII.
- **`viewers/oblique-lee.html`** — single-file viewer for Lee's map in the oblique aspect, after `viewers/peirce.html`: TLE input, panning in both axes, playback, with inputs for the longitude of the meridian pair and the turn of the plane. Its forward map and unfolding agree with the Python module to 2e-12 (`numerics/conformal/oblique_lee_viewer_check.py`). With the plane turned by +30° in place of −90°, the arc of the Japanese archipelago stands vertical in half of the copies, with north at Tokyo 26.5° from the vertical.
- **`numerics/`** — a Python prototype (numpy, pyproj/PROJ, skyfield, matplotlib; Natural Earth 110m coastline) covering the pseudocylindrical family and its tuning, the conformal candidates, the inclination sweep and fleet evaluation, the scale-factor statistics, the cone-point search, the figures of `report.md`, and Peirce rendering with time ticks and 2×2 tiling. It is exploration code, written so each script reads on its own. The floating-point checks cited by the companion notes are in `numerics/conformal/checks/`, and the numerical surveys of the minimizer above 51.17° in `numerics/minimizer_identity/`.

In the application the map fills the window with the repeating tiling and pans freely in both axes. On Peirce's map the orientation is that of d3-geo-projection, with the north pole at the center of the base square and longitude 0° at the midpoint of its right edge, and has no control. On the oblique Lee map the meridian pair is at 35°W with the meridian edge vertical and north up, fixed and without a control; the plane is covered by a rectangle of 2√3 L × 2L holding four copies, and tracks and coastlines are unfolded to the nearest copy, so that no line is cut.

## Open items (decisions belong to the owner of the archive)

The items of this list are decisions on the application and on further candidates. The mathematical questions left open are in `open-questions.md`.

- AuthaGraph (deferred, unmeasured): a tetrahedral net, so it tiles the plane like Lee's map. Narukawa (2022) gives projection formulas for an approximation of it, which is neither conformal nor equal-area (`report.md` §9.2); the dispersion of the scale factor does not apply, and the apparent speed on the approximation can be measured on propagated tracks.
- Further classes, if any: non-conformal compromise projections, Eisenlohr (conformal, no singular point, lowest scale range among such maps; expected to behave like August).
- Central meridian: a control for it, or another default (presentation choice only; over 24 h, at every inclination of the tables and of the fine set of `report.md` §6.3, the standard deviation of σ_ls across nodes is at most 0.004 on Peirce's map, `report.md` §2.2).
- Horizontal scrolling for Kavrayskiy VII in `viewers/kavrayskiy7.html`: the viewer shows a single map with tracks split at the antimeridian. An east–west repeating view is implemented in its rendering path and switched off, because following a track across copies reads as a leap. Candidate designs: a wrap that keeps one copy visible and re-centers when the user drags past half a map width, or a continuous repeat with a stronger visual boundary between copies.

## Glossary

- **Ground track** — the curve traced on the Earth's surface by the sub-satellite point over time.
- **Sub-satellite point** — the point on the surface directly below the satellite (geodetic nadir).
- **Apparent speed** — speed of the projected sub-satellite point in map coordinates; for the step k of a track, s_k = (linear scale of the map along the step, at its midpoint) × (ground arc length of the step) / Δt, with arc length and scale on the unit sphere (`report.md` §2.1).
- **Projection Jacobian (J)** — the 2×2 matrix of partial derivatives of map coordinates with respect to surface coordinates; maps ground velocity to map velocity.
- **Conformal projection** — one whose Jacobian is a rotation times a scalar at every point; local angles are preserved and scale is direction-independent.
- **Scale factor (k)** — the scalar part of a conformal Jacobian; how much the map magnifies the surface at a point. The main statistic is the standard deviation of ln k weighted by surface area, the dispersion under the area measure of `report.md` §2; the coefficient of variation of k under the same weight is kept as a secondary check.
- **Pseudocylindrical projection** — parallels are straight horizontal lines, meridians are curves; x = g(φ)·λ, y = f(φ).
- **Kavrayskiy VII** — pseudocylindrical compromise projection, x = (3/2)·λ·√(1/3 − (φ/π)²), y = φ.
- **Lee conformal tetrahedral** — conformal projection of the sphere onto the net of a regular tetrahedron; cone points at the four vertices; tiles the plane with triangles.
- **Peirce quincuncial** — conformal projection of the sphere onto a square; one pole at the center, the other at the four corners; four cone points on the equator at the edge midpoints; tiles the plane.
- **August epicycloidal** — conformal world projection with no singular point; boundary is an epicycloid; scale grows monotonically toward the rim.
- **Lagrange projection** — conformal projection of the world into a circle; poles are singular.
- **Branch point / ramification** — a singular point where the map wraps the sphere's full angle onto a fraction of it (ramification 2: 360° → 180°); the angle defects sum to 4π over the sphere (Gauss–Bonnet).
- **Singular point** — a point where a conformal projection's scale factor is zero or infinite (conformality fails).
- **Cut** — a curve on the sphere along which the map is discontinuous; tracks crossing it are split.
- **Tessellation / tiling** — repeating the map image across the plane without gaps.
- **Wallpaper group / orbifold** — a wallpaper group is a discrete symmetry group of the plane with two independent translations; its orbifold is the plane folded by the group. A world map tiles the plane seamlessly exactly when that orbifold is a sphere with cone points.
- **Cone point (order e)** — a point where the sphere's full angle appears as 360°/e on the map; k ~ r^(1/e − 1) nearby. Order 2 is a branch point of ramification 2.
- **Unit cell** — term borrowed from crystallography; here, the smallest block of tiles (2×2 for Peirce) that fills the plane by translation alone. Each tile holds the whole sphere once; the cell is larger than a tile only because adjacent tiles differ in orientation.
- **Inclination (i)** — angle between the orbital plane and the equator; i > 90° is retrograde. The effective inclination ι = min(i, 180° − i), `i_eff` in the programs of `numerics/pseudocylindrical/`, is the maximum latitude reached.
- **RAAN** — right ascension of the ascending node; sets where the orbit plane crosses the equator.
- **Argument of latitude (u)** — angle along the orbit from the ascending node; linear in time for a circular orbit.
- **Mean motion (n)** — orbital revolutions per day.
- **Circular orbit relations** — sin φ = sin i · sin u; dλ/dt = ω·cos i / cos²φ − Ω_E.
- **Axis ratio** — at a point of a map, the larger principal scale over the smaller, the ratio of the axes of Tissot's indicatrix; 1 everywhere for a conformal map. The maximal angular deformation ω has sin(ω/2) = (ratio − 1)/(ratio + 1).
- **Log-speed dispersion (σ_ls)** — standard deviation of the natural logarithm of apparent speed over uniform time steps; dimensionless, invariant to speed unit and map scale; e^(σ_ls) is the geometric standard deviation. For a conformal map it is, up to the variation of the ground speed, the Airy–Kavrayskiy criterion centered on its mean and weighted by track occupancy.
- **Excluded CV (CV_ε)** — coefficient of variation of apparent speed over steps farther than ε = 1° from every singular point of the map, on Kavrayskiy VII from the poles (`report.md` §2.1).

## Abbreviations

- **CV** — coefficient of variation (std / mean)
- **PROJ** — the open-source cartographic projection library (used via `pyproj`)
- **RAAN** — right ascension of the ascending node
- **SGP4** — simplified general perturbations model used to propagate TLEs
- **SSO** — sun-synchronous orbit (≈ 97–98° inclination for ~500–800 km altitude)
- **TLE** — two-line element set
- **Ω_E** — Earth's sidereal rotation rate
- **ω** — orbital angular rate

## License

| Material | License |
|---|---|
| Documents, figures, and the logs and data produced by the programs | [CC BY 4.0](LICENSES/CC-BY-4.0.txt) |
| Programs, including the Lean and SMT files and the viewers | [Apache License 2.0](LICENSES/Apache-2.0.txt) |

Third-party data is covered by neither license:

- **Orbital elements** — `fleet_2026-12-07.json` and `fleet_2026-10-15.json` in `numerics/conformal/`, the copies of the former in `numerics/cylindrical/data/` and `formalization/fleet-optimum/`, and the sample elements in `viewers/oblique-lee.html`. They are general perturbations elements from [CelesTrak](https://celestrak.org/); each record of the JSON files names its satellite by `OBJECT_ID` and `NORAD_CAT_ID`.
- **Coastlines and land polygons** — `numerics/ne_110m_coastline.geojson`, `numerics/ne_110m_land.geojson` and the coastlines in the viewers, from [Natural Earth](https://www.naturalearthdata.com/), in the public domain.

## Acknowledgements

Claude, an AI model by Anthropic, was used throughout this work: in the computations, the proofs, the programs and the writing. The table "Results and their status" in `index.md` states how each result is supported. The author is responsible for the content.
