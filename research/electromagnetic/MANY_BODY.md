# Phase 6 measurement protocol

The starting point is [Phase 5](../../results/electromagnetic/topology-01/README.md)
at `1d5c014`. We calculate renormalized local electromagnetic stress in
vacuum around static, ideal, zero-thickness perfect conductors. No
temperature, loss, dispersion, finite thickness or support structure enters
the model. The geometric length unit is $L$. Density and null stress use
$\hbar c/L^4$ and the volume integral uses $\hbar c/L$.

## What is held fixed

A cube of side $s$ centered at the origin must remain at least 0.35 from
every face. Normally $s=0.30$ and area totals 18. We use a lower bound
on clearance. For example, some of the regular polyhedra necessarily sit
farther from the cube. All inter-body floors are lower bounds on distance
between sets of points. Projection onto a separating unit direction
certifies each pair over entire facets. The new campaigns do not impose an
outer containing box.

The scalar measures are the mean $u$ of $T_{00}$, the integral of
$\max(0,-T_{00})$, the volume where $T_{00}<0$, and the minimum of the
**volume-averaged** null projection. The latter is
$u+\lambda_{\min}(\overline{T}_{ij})$ for static fields and $k^0=1$.
We also store the standard deviation of density across probes. A relative
spread is meaningful away from zero. The static cube score does not test
a complete null ray.

## Removing conductors

The reference has two square faces of side $\sqrt{6.28}$ at $z=\pm0.5$,
two $2.6\times0.8$ walls at $x=\pm0.5$ and two $0.8\times0.8$ caps at
$y=\pm0.5$. Assign mask bits in the order $z-,z+,x-,x+,y-,y+$, starting
with bit zero. For every nonempty subset $S$ form

$$
D(S)=\sum_{B\subseteq S}(-1)^{|S|-|B|}T(B),\quad
Q_m=\sum_{|S|=m}D(S),\qquad T(\emptyset)=0.
$$

Here $T(B)$ is the mean tensor in the same vacuum cube with the same
quadrature. The [inversion](../../src/casimir_search/em/manybody.py)
applies a difference along each mask bit. Summing the $Q_m$ reconstructs
the all-body tensor. There are 6, 15, 20, 15, 6 and 1 terms. We report
density and the fixed $+z$ null projection. Eigenvalue minimization and
negative clipping are nonlinear and cannot be decomposed this way.
The two-body term contains repeated scattering within each pair. The
higher terms measure the change on including distinct additional bodies.

Do not reallocate the material of removed sheets in this diagnostic.
All six triangulations or volume-grid planes are constructed before masking.
The surface calculation uses the [existing block solver](TOPOLOGY.md) with
32 Gauss points on $[0,32]$ and $10^3$ midpoints. Compare nominal 46 and
50 cells per length 3, and 46 with mesh density increased near edges.
The three full masks serve as checks against the archived Phase 5 tensor.

## Surface count and seams

[Counts](../../src/casimir_search/em/counts.py) builds three sequences at
2, 3, 4, 5, 6, 8, 12, 16, 20 and 32. Each is evaluated under common
separation floors of 0.10 and 1.00. The same lower bounds apply to the
five regular polyhedra and the concentric controls. The 30-cell sweep
uses $6^3$ midpoints and 20 frequencies, the 42-cell sweep $8^3$ and 28.
The mesh generator reduces its nominal cell count by two if a dense group
would exceed 6,272 triangles. Use the actual face counts in the tables.

- The channel starts with two horizontal plates, adds the sides, then
  the ends. Each further square of area 0.28 lies behind an end cap
  with alternating signs. Horizontal area pays for the added material.
  Under strict separation the sides and ends move beyond the other
  faces. An asymmetric variant shifts individual positions and offsets.
- A band of disconnected spherical patches is normalized to area 18
  on the actual mesh. Its radius varies with count to make room for gaps.
  This is an open band, with no polar caps.
- Taking the polar of the convex hull of each regular set of normals
  gives the regular faces. Translate each along its normal to open
  certified seams. Additional nested controls distribute square faces
  across concentric layers starting at 12 bodies.
- The [follow-up](../../scripts/campaigns/electromagnetic/edge_check.py)
  removes outer caps at fixed inner meshes. Its partial layouts have less
  material. This distinguishes their incremental field from the cost of
  reallocating material in the area-constrained comparison.

For the seam test the planes stay at $\pm0.5$. Set $h=1-2g$, wall length
$b=2.6$ and horizontal side $w=\sqrt{9-bh-h^2}$. The cap sides are $h$.
Each endpoint gap is set geometrically. The adaptive spacing
[equidistributes intervals](../../src/casimir_search/em/enclosure.py)
using distance to the rim and to the projections of neighboring faces.
The monitor increases as $g$ decreases and is capped to avoid extreme
aspect ratios. Compare uniform meshes, graded meshes and flipped diagonals.
A second series holds the horizontal faces fixed and changes $b$ instead.
It still reallocates lateral material. A geometric trend in this family
does not determine the response to changing a single seam in isolation.

The [welded reference](../../src/casimir_search/em/cavity.py) is an
independent image sum for the **interior** unit cube, using the same
target. Its six connected unit faces have area 6. The open channel also
has material outside the unit cavity. A finite open gap does not fix the
zero-gap limit or electrical connectivity.

## Evolution and target size

[Six-face decoder](../../src/casimir_search/em/walls.py) ·
[Search](../../scripts/campaigns/electromagnetic/optimize_box.py)

At each $s$ in 0.30, 0.45, 0.60 and 0.90 use inner planes at
$\pm(0.35+s/2)$. Keep gaps at least 0.10 and total faceted area 18.
Each face gets eight coordinates for normal offset, two slopes, signed
bow, edge profile, projected dimensions and either a material split or
a lateral offset. Parameter redundancy means 48 coordinates need not
yield 48 independent physical degrees of freedom. Positive outward
heights preserve clearance. Side faces and caps are trimmed inside an
envelope. Compute lateral area first and scale the two remaining faces
to split the residual. Each mesh pays its own area, so a curved candidate
can move slightly under refinement.

Run eight independent elitist searches. For size index $i=0,1,2,3$ the
density seed is $610041+100i$ and null seed $610088+100i$. Each run
evaluates seven batches of 14. The first includes four flat-wall channels
with different side lengths, asymmetric rectangles and bent walls.
Subsequent batches recombine the top five, mutate coordinates, and include
symmetric and rectangular proposals. Candidate histories and every exact
parameter vector are retained. The searches share cached field values
for identical inputs. They do not share fitness rankings.

Screen on nominal 24 cells, $5^3$, 16 frequencies. Reevaluate the leading
five per branch plus the length-2.6 references at 38 graded cells,
$8^3$, 24 frequencies. Promote two per branch at 46 cells, $10^3$, 32
frequencies. Compare the selected designs and references on a flipped
50-cell graded mesh and at nominal 48 cells with $14^3$ probes and 40
frequencies through 40. Recheck the winning order after refinement. This
is a finite search with a strong starting geometry.

## Independent finite-difference Maxwell formulation

[Volume solver](../../src/casimir_search/em/yee.py) ·
[Direct curl test](../../tests/test_yee.py)

Take a periodic Cartesian volume and put electric variables on edges
and magnetic variables on faces. Include every endpoint of each axis-aligned
rectangle in the grid. In energy-normalized coordinates the one-dimensional
gradient is the forward incidence divided by square roots of the primal
edge and dual node widths. Write $G$ for the gradient and $C$ for the
staggered curl. For each positive imaginary frequency $q$ compute

$$
K=q^2(C^*C+q^2I)^{-1}
 =(q^2I+GG^*)(C^*C+GG^*+q^2I)^{-1}.
$$

With $P$ restricting tangential electric edges, the PEC constraint matrix
is $M=PKP^*$. Repeated edges at welded corners count once. For interpolated
observations $F_E=K P^*$ and $F_B=CK P^*/q$, integrate
$F_E M^{-1} F_E^* - F_B M^{-1} F_B^*$ over $dq/\pi$ and convert the
resulting covariance to the static stress tensor. This is the change
relative to the same empty periodic volume. No surface-current basis,
triangle quadrature or continuum Yukawa kernel enters the volume inverse.

The discrete vector Laplacian separates. Diagonalize each one-dimensional
difference by SVD. Approximate $1/a$ by the trapezoid rule in $v$ for
$\int\exp(v-a\exp v)\,dv$. Form only the tensor products needed at the
conductors and probes, interpolating the field amplitudes by cubic splines
before contraction. The full dense inverse of a small nonuniform periodic
curl operator tests the electric and magnetic blocks separately.

Density settings 10, 14 and 18 are nominal intervals per unit in the
conducting region. Spacing is coarser outside it. Test grading, periodic
length 8 versus 10, frequency and heat integration, and probe count.
The finite period, discrete edge location, interpolation and resolution
all contribute to bias. Check the welded reference and compare methods
on the same open geometries before interpreting small differences.

## Interpretation

Quote observed ranges over specified refinements and paired differences
using the same rules on both designs. These are sensitivity estimates.
They do not bound systematic continuum errors. Treat changing signs or
small gains comparable to method variation as unresolved. A plateau for
a prescribed allocation of area is not a bound for unrestricted geometry.
