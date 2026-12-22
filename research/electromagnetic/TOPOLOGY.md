# Phase 5 protocol

[Field model](METHOD.md) · [Study status](STATUS.md) ·
[Campaign commands](../../scripts/campaigns/electromagnetic/README.md#multiple-conductors)

## Comparison

Compare the best **tested** multi-body configuration with the best
tested pair under a common smooth area budget of 18, a centered cube
of side 0.30 and a clearance floor of 0.35. Units remain those of
the [stationary PEC model](METHOD.md#assumptions-and-units).
A and B independently minimize $\langle T_{00}\rangle_V$ and
$\langle T_{00}\rangle_V+\lambda_{\min}(\langle T_{ij}\rangle_V)$.
Use **one direction over the cube**. The second score is a finite-volume
null projection. No complete-ray integral or gravity calculation enters it.
The tables also retain the integrated negative magnitude and negative volume.

The length unit is the original opposing plate gap. Opposite faces across
the target have at least unit separation. Neighboring rims and layers
can approach within 0.10. This opens a design space unavailable in Phase 4.
Report the strict all-pairs unit-gap control separately. No global
bounding box is imposed in this phase. All surfaces are ideal and open,
and additional sheets share the same area budget.

## Symmetry controls

Use the exact lower net of trial 14020. Split its outward amplitudes
between the lower and upper sheets in proportions $1-f$ and $f$ for
$f=0,0.25,0.5,0.75,1$. Restore each projected width independently at area
9. The normalized shape is fixed. Physical widths change slightly.
The flat reference and the swapped pair check the sign convention.
The earlier contact decoder required the upper surface to reach the
clearance plane at its center. Both centered depressions are admissible
when 0.35 is a lower bound. Their actual closest distance can exceed it.

For independent control of depth $d$, radius $w$ and absolute central
curvature $c$, let $t=r^2/w^2$ and $q=cw^2/(2d)$. Use

$$h(r)=d(1-t)_+^3[1+(3-q)t],\qquad 0\le q\le 4.$$

Inside the support, the derivative with respect to $t$ is
$-d(1-t)^2[q+4(3-q)t]$. The height is monotone and
$h''(0)=-c$. The radius fixes the support. Adjust $q$ when changing $d$
or $w$ at fixed curvature. The reference is $(0.034,0.95,0.145)$.
Subtract the smooth area excess
$\pi w^2\int_0^1(\sqrt{1+h_r^2}-1)\,dt$ from the assigned area before
taking the square root to obtain the side length. Use 36-point Gauss
integration. The compact disk lies inside each square.

Split the total profile at fixed $q$ and $w$. Also repeat at offset
$(0.48,0.48)$ and radius 0.8. The projected opposite target corner
is $0.63\sqrt 2$ from the bump center. This leaves an exact witness
of 0.35 clearance on **both** sheets for every split. This control
changes position as well as contact, so the two series separately
test sensitivity to the split. Compare individual $T_{00}$ and fixed
axial null projections with the coupled value on matching meshes.
Subtract the sum of the isolated tensors to define the interaction,
including all orders. Minimizing the null direction before subtraction
would violate additivity.

## Layout parameters

See the [generators](../../src/casimir_search/em/layouts.py) and
[decoder](../../scripts/campaigns/electromagnetic/topology_designs.py).
The parameters in the archived JSON are physical values in this order.

| Family | Bodies | Parameters and construction |
| --- | ---: | --- |
| spline | 2 | Two stored outward coefficient nets with the Phase 4 knots. |
| dish, walls | 2–4 | Total depth, support radius, $q$, upper share, common offset, lateral length, negative and positive x distances. Wall height is 0.76, leaving 0.12 at ±z. The 2-body case ignores all wall parameters. |
| triangle | 3 | Inradius $R$, inset $m$, rotation in radians. Tangential width $2\sqrt3(R-m)$, z span set by area 6. The three normals differ by 120°. The gap along the normal difference is $\sqrt3m$. |
| box, cube | 4–6 | x, y and z rim margins. Equal squares of width $\sqrt{18/n}$ offset outward from half that width. The cube has six disjoint faces and open seams. |
| shell | 4–12 | Latitude half-width $b$, longitude coverage $p$, rotation. Equal sectors on a sphere with $4\pi R^2 p\sin b=18$. Both poles and longitudinal seams are open. |
| stack, frame | 2–6 | Layer gap, square hole width (zero for unperforated stacks), opposite x shifts. Add sheets alternately outside z offsets ±0.5. Each side is $\sqrt{18/n+\mathrm{hole}^2}$. |
| channel | 4–6 | Rim gap $g$, side-wall length, side-wall x distance. Two full z plates, two x walls of height $1-2g$ and zero to two square y end faces of that side. Divide remaining area between z plates. |

A stacked arrangement tests nested layers. It does not sample the
space of concentric closed shells. The box and cube cases leave gaps
between independent faces. A welded closed box is a separate
[reference](METHOD.md#closed-conducting-box).

For every solve, separating planes bound distances across entire facets.
Candidate axes include the coordinate axes and, for the triangular and
spherical families, radial directions and normalized differences.
The cube support is $0.15 \lVert n\rVert_1$ on a unit axis $n$.
The reported bound can be lower than the true distance. Smooth shell
patches have the same extreme projected limits along the separating
radial and seam planes or stronger ones. Smooth areas are prescribed
analytically or by quadrature. The tables include actual triangulated areas.

## Solver and selection

[Block integration](../../src/casimir_search/em/pair.py) assigns bodies
in descending triangle count to the lighter of two groups. Each body
keeps its own current space. The Schur complement includes all couplings.
Both diagonal and rectangular blocks use the same corrected disjoint
panel rule for nearby triangles. Work is bounded by 6,272 faces per
group. The separate direct BDM1 check uses at most 4,096 total faces.
It changes the basis, matrix assembly path and contraction, and shares
the field kernel and quadrature.

Each independent search has eight generations of 32 designs. A and B
start with separate random representatives of every family/count pair
and seven common controls. After initialization, each batch uses eight
mutations of objective leaders, 21 archive mutations and three random
immigrants. Reflected Gaussian steps change dimensions and position.
Discrete steps add or remove a wall, layer, face or shell patch where
allowed. The descriptor consists of family, count and a three-bin
physical parameter (depth, margin, angular width or aperture size).

Every second generation promotes two two-body and two multi-body designs
plus up to two family representatives per campaign. Finer evaluations
guide further proposals. The archive retains all inputs and marks the
union of near-ties at the screen and adaptive rules within twice the
largest observed absolute score change in each campaign. This is a
heuristic, not a statistical confidence interval. A small subset
advances to the fine stage. Unknown rankings remain possible within
a cell. Finalists are selected across both campaigns using both scores.

| Rule | Nominal cells across 3 | Grid | Gauss nodes / cutoff | Surface |
| --- | ---: | ---: | ---: | --- |
| Screen | 32 | 6³ | 16 / 32 | RWG |
| Adaptive | 40 | 8³ | 24 / 32 | RWG, curvature redistribution on compact dishes and edge clustering on follow-up channels |
| Fine | 46 | 10³ | 32 / 32 | RWG |
| Alternate | 44 | 10³ | 32 / 32 | Uniform, flipped diagonals |
| Flux | 28 | 10³ | 32 / 32 | BDM1, flipped diagonals |
| Target | 50 | 20³ | 48 / 48 | RWG |

The mesh pitch is approximate. Dimensions round to whole cells, and
the implementation may reduce resolution to fit both dense blocks.
Flat polygons and angular patches use regular coordinates by default.
Dishes and splines use center grading 1.6 except where specified.
The adaptive dish rule redistributes nodes according to the magnitude
of the second derivative on a pilot section. Other families use ordinary
refinement. This is geometry-based adaptation without a field residual.
Keep conclusions conditional on candidate selection, geometry family,
the observed changes in matched differences and the shared PEC model.

## Topology prototype

The [level-set representation](../../src/casimir_search/em/levelset.py)
stores signed nodal values on a Cartesian lattice. Boolean operations and
nodal perturbations allow holes, splits, mergers and cavities. Marching
tetrahedra with shared edge intersections extracts closed connected
surfaces. Tests check manifold edges, Euler characteristics and RWG
compatibility. The representation rejects exact nodal ties, material
touching its outer domain and meshes above budget. It is separate from
the two campaigns. Before evolutionary use, add quality remeshing, an
area projection, minimum feature thickness and continuous clearance
checks for nonconvex components. Test sensitivity to lattice orientation
and mesh scale on the same benchmark geometries.

## Matched resolution checks

The [recheck](../../scripts/campaigns/electromagnetic/resolution.py) selects
the two original target leaders plus the best two-body and multi-body
density layouts on the follow-up target grid. Keep the 10³ grid,
32 frequencies and cutoff 32 while raising the nominal cell count from
46 to 50 and 54. At 50 cells also test the adaptive mesh. A direct BDM1
repeat requests 32 cells, with the usual budget adjustment. Raise order
and cutoff together from 32 to 48 on the 50-cell geometry before changing
only spatial sampling to 20³. Compare these paired variations to the
difference between designs. All runs share the original clock.
