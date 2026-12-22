# Electromagnetic surface model

[Run examples](../../scripts/campaigns/electromagnetic/README.md) · [Study status](STATUS.md)

## Assumptions and units

The model describes stationary, perfectly conducting, zero-thickness surfaces
in vacuum at zero temperature. Each input mesh translates as one rigid body.
Closed meshes represent hollow shells with vacuum on either side. The
calculation omits dispersion, finite thickness, motion and gravity.

Use one length unit $L$ throughout, including STL coordinates. Multiply
the dimensionless tensor by $\hbar c/L^4$, energy by $\hbar c/L$ and force by
$\hbar c/L^2$. The imaginary wavenumber $\kappa$ is measured in inverse
lengths. All output is in the rest frame of the conductors.

## Surface solve

Our implementation uses the perfect-conductor surface-current formulation
of [Reid, White and Johnson](https://arxiv.org/abs/1203.0075).
[Johnson's numerical review](https://math.mit.edu/~stevenj/papers/Johnson11.pdf)
describes the imaginary-frequency Green function method. The numerical
quadrature, discretization and checks here are specific to this repository.

For each edge shared by two triangles the [basis](../../src/casimir_search/em/basis.py)
uses opposite signs of $(s-v)/(2A)$, where $v$ is the opposite vertex and $A$
the triangle area. The common edge length is absorbed into the unknown.
There is no current across an open rim. Let $J_i$ and $D$ denote quadrature
weighted current components and their surface divergence, with quadrature
points as rows and edges as columns.

For each positive $\kappa$, the [kernel](../../src/casimir_search/em/green.py)
is $G(r)=e^{-\kappa r}/(4\pi r)$. The real symmetric system is

$$
M=\kappa^2\sum_i J_i^T G J_i + D^T G D.
$$

We use a symmetric three-point rule on each triangle. For a source and target
on the same triangle, split the source panel at the target, integrate the
radial moments of its linear interpolant analytically, use 14-point angular
quadrature and symmetrize the panel block. Distinct panels use product
quadrature even when they share an edge. This approximation needs refinement
for close surfaces and thin or strongly stretched triangles. At very low
frequency the current system can become ill-conditioned.

## Local measurements

At a vacuum point, write $g$ for a row of free scalar kernels to the
surface nodes. With derivatives taken at the probe, form the three rows of
each source coupling

$$
L_i=\kappa^2 g J_i-(\partial_i g)D,\qquad
H_i=\kappa\sum_{jl}\epsilon_{ijl}(\partial_j g)J_l.
$$

Only the field scattered from induced currents enters the equal-time
covariance. This removes the empty-space term before evaluating coincident
points. Electric and magnetic contributions carry opposite signs after
continuation to imaginary frequency. The [solver](../../src/casimir_search/em/solver.py)
evaluates

$$
C=\int_0^\infty (L M^{-1} L^T-H M^{-1} H^T)\,d\kappa/\pi.
$$

A Cholesky factorization serves all probes at each frequency. Gauss–Legendre
quadrature stops at a finite cutoff. Check both the order and cutoff when
changing length scales or sampling near surfaces.

The [observable functions](../../src/casimir_search/em/observables.py)
use $u=\mathrm{tr}(C)/2$, $T_{00}=u$, $T_{0i}=0$ and $T_{ij}=u\delta_{ij}-C_{ij}$.
For $k=(1,\mathbf n)$ with unit spatial direction, the null projection is
$u+\mathbf n^T T_{ij}\mathbf n$. Its minimum is $u$ plus the smallest
spatial eigenvalue. The maps show point samples. Their signs can change
with numerical resolution, and they imply no complete-ray result.

The full scattered tensor includes each isolated boundary's contribution.
For an interaction diagnostic, subtract the sum of the isolated tensors
computed at the same points with the same meshes. Use the full tensor for
the target volume integral.

## Interaction energy and force

For isolated blocks $M_{aa}$, the interaction energy is

$$
E_{\rm int}=\int_0^\infty
\left[\log\det M - \sum_a\log\det M_{aa}\right]\frac{d\kappa}{2\pi}.
$$

The force on body $a$ is the negative translation derivative of this energy.
Only inter-body blocks vary under rigid translation. The code contracts their
kernel derivatives with the inverse matrix and accumulates opposite forces
for each pair. The inverse contains all bodies. A single body's net
translation force is zero even when its local stress is nonzero.
[Tests](../../tests/test_em.py) check all three components against finite
differences with a lateral offset. This system energy and the integral
over a small vacuum cube answer different questions.

## Independent references

- [Brown and Maclay](https://doi.org/10.1103/PhysRev.184.1272) give the
  infinite-plate result. For gap $d$ normal to z, the tensor is
  $-\pi^2\mathrm{diag}(1,-1,-1,3)/(720d^4)$. A finite plate has edges.
  Vary its width as well as triangulation before judging agreement.
- [Saharian, Eq. 8.32](https://arxiv.org/pdf/hep-th/0002239#page=30)
  gives $u(0)\simeq -0.0381/a^4$ and equal pressures $u(0)/3$ for a conducting
  shell of radius $a$. Inscribed planar triangles approximate this shell.
  Check the density and isotropy as the mesh approaches the smooth sphere.

## Phase 2 numerical design

The [batched path](../../src/casimir_search/em/integrate.py) computes the
same total static tensor. With a lower Cholesky factor $M=AA^T$, each
coupling $F$ needs one triangular solve for $Y=A^{-1}F^T$. The covariance
contribution is $Y^TY$. This avoids forming the inverse for local fields.
Host code prepares the mesh, sparse basis and quadrature rules. The
[CuPy runtime](../../src/casimir_search/em/runtime.py) evaluates distances,
Green kernels and self-panel moments, assembles the dense matrix, applies
cuSOLVER Cholesky and triangular solves, and accumulates the frequency
integrals on device. The full tensor is reconstructed on the host. Net
forces and the isolated-body interaction tensor remain available through
the original CPU solver.

For density samples $u_i$ at the midpoints of equal-volume cells, we report

$$
\bar{u}=N^{-1}\sum_i u_i,\qquad
E_- = (V/N)\sum_i\min(u_i,0),\qquad
V_-=(V/N)\sum_i\mathbf{1}_{u_i<0}.
$$

The negative integral is signed. Its magnitude is $-E_-$. The mean includes
positive samples. Each fractional step is $|x_j-x_{j-1}|/|x_{j-1}|$. A
step from zero to zero counts as zero. A step away from zero is unbounded.
A primary step passes strictly below 0.02. The final step of each series is
recorded in [status.json](../../results/electromagnetic/convergence-01/status.json).
This diagnostic cannot certify a continuum error bound or select a winner.

The [case generator](../../src/casimir_search/em/refinement.py) fixes the cube
side at 0.3 for both pairs and 0.6 for the unit shell. Square plates of
width 3 sit at z = ±0.5. The curved pair uses the original
[control nets](../../scripts/campaigns/electromagnetic/configs/bowls.json).
Triangle counts are totals across surfaces. Each patch has a uniform
interior parameter grid, with extra rim splits to achieve the exact face
count. For a closed shell, the convex hull of F/2 + 2 Fibonacci points on
the unit sphere gives F faces. Successive meshes need not be nested.
Separate regular-grid and fixed-facet tests check the influence of this choice.

| Series | Varied levels | Fixed settings |
| --- | --- | --- |
| Mesh | 250, 500, 1,000, 2,000, 4,000 faces | 32 nodes, cutoff 32, 10³ probes |
| Frequency | 16, 32, 64, 128 nodes | 1,000 faces, cutoff 32, 10³ probes |
| Target | 10³, 20³, 40³ probes | 1,000 faces, 32 nodes, cutoff 32 |
| Cutoff | 24, 32, 48 | 1,000 faces, 64 nodes, 10³ probes |

An extra mesh series uses 20³ probes. Other curved-pair controls change
only frequency order, grid or mesh distribution from a named baseline.
The [results](../../results/electromagnetic/convergence-01/README.md) include
center-only width controls and separately integrated isolated surfaces.

## Panel and probe integration

The [pair rules](../../src/casimir_search/em/panels.py) replace selected
$3\times3$ Green blocks without adding unknowns. For background on removing
singularities in products of triangles see [Reid, Johnson and White](https://arxiv.org/abs/1312.1703)
and [Seibel](https://arxiv.org/abs/2112.05028). These are our own
coordinate changes and implementations. For barycentric coordinates
$\lambda$, the linear interpolants at the three original nodes are
$b_i=2\lambda_i-1/3$. With $X,Y$ uniformly distributed on each triangle,
the block is $9\,\mathbb E[b_i(X)G_\kappa(X,Y)b_j(Y)]$. Both basis matrices
already include one third of the triangle area.

- On coincident triangles, split the difference hexagon into six sectors
  and integrate the two linear factors over the overlap analytically.
- For a common edge, align the edge coordinates and integrate their
  shared translation analytically. For a common vertex, scale both radial
  coordinates by the larger radius. In each case a radial Jacobian removes
  the kernel singularity. Cache distances across frequencies.
- Disjoint neighbors use product Gauss integration when their centroid
  distance is at most the specified multiple of the mean of their two
  longest edge lengths. More distant pairs retain the three-node rule.
- The [sampling operators](../../src/casimir_search/em/sampling.py) transfer
  the same linear current to 7 or 16 weighted points for field evaluation
  (polynomial degree 5 or 8). Independently, the composite matrix rule
  splits each parent into four or sixteen triangles and applies the old
  kernel to the resulting integration grid. Parent edge unknowns and
  physical support stay fixed. This is a second quadrature estimate,
  still subject to the same current-space error.

The batched solver retains its original defaults. To use the primary
quadrature from this follow-up, pass `panels=PanelRule(6, near=1.5)`
and `probe_degree=5` to `integrate`. Validate any new geometry separately,
especially long thin elements, creases or closely approaching surfaces.
The equal-weight legacy sampler still supplies the far-field matrix terms.

## Closed conducting box

The [image reference](../../src/casimir_search/em/cavity.py) computes the
interior density without a surface mesh, current basis or matrix solve.
For related closed-path methods in rectangular cavities see
[Liu, chapter IV](https://people.tamu.edu/~fulling/qvac09/liudiss.pdf).
Our reference uses the separated free equal-time covariance
$(2\hat r\hat r^T-I)/(\pi^2 r^4)$ for each field. For a diagonal image
reflection $R$, electric and magnetic image factors are $\det(R)R$ and
$R$. Odd reflections cancel in the total density. The identity image is
removed before integration.

For side lengths $d$ and coordinates $x$ about the center, each integer
triple supplies a translation $r_j=2n_jd_j$ with contribution
$-1/(\pi^2 r^4)$, excluding the origin. For each of the three possible
unreflected axes $i$, retain $r_i$ and replace the other coordinates by
$(2n_j+1)d_j+2x_j$. The corresponding contribution is
$(4r_i^2/r^2-1)/(\pi^2 r^4)$. Use
$r^{-4}=\int_0^\infty t\exp(-tr^2)\,dt$ to separate the three lattice
sums, with Poisson summation at small heat times. The longitudinal factor
inside this integral becomes $2t r_i^2-1$. Units are normalized to the
shortest side and restored by the inverse fourth power.

[Tests](../../tests/test_cavity.py) compare against direct real-space
summation, scaling, reflection and a higher quadrature order. The campaign
checks the unit cube on 64 interior probes. For new aspect ratios or
probes approaching an edge, increase both the image range and integration
order and check the truncation again. Agreement in a closed box does
not certify open rims.

## Reflection symmetry

For corresponding meshes on opposite sides of $z=0$, the full current
matrix has diagonal blocks $A$ and off-diagonal blocks $B$. The
[mirror solver](../../src/casimir_search/em/mirror.py) factors $A+B$
and $A-B$ separately. For a field coupling $F$ to the lower plate, the
upper coupling at $x$ is $H(x)=S F(Sx)$ for electric fields and
$-S F(Sx)$ for magnetic fields, where $S=\mathrm{diag}(1,1,-1)$.
Projecting onto even and odd currents gives $(F\pm H)/\sqrt{2}$.
Both sectors enter the total tensor. Every probe may be off the
symmetry plane.

This reduction requires identical facet ordering, exactly reflected
coordinates and sufficient gap for the standard cross-body product
rule. It rejects unsupported pairs. The general solver is still needed
for two independently varied spline nets. The mirror calculation uses
the same physical and quadrature approximations as the general one.

## Matched spline controls

The [fixed comparison](../../src/casimir_search/em/matched.py) uses two
clamped cubic tensor-product B-splines with one interior knot at 0.5
in each direction. The two 5 × 5 control nets exactly represent

$$
(x,y,z)=\big(wp,wq,\pm[1/2+2h(p^2+q^2)]\big),\qquad
-1/2\le p,q\le1/2 .
$$

Set $h=0$ for the flat control and $h=0.3$ for the curved control.
Both fit inside $[-1.5,1.5]^2\times[-0.8,0.8]$. Both reach their
minimum gap of 1 on axis and clear the centered target cube by 0.35.
For each sheet solve the area constraint

$$
w\int_{-1/2}^{1/2}\!\!\int_{-1/2}^{1/2}
\sqrt{w^2+16h^2(p^2+q^2)}\,dp\,dq=9.
$$

This changes the projected width. Area is a material proxy for a
common, uniform thickness. The electromagnetic calculation still uses
ideal sheets with zero thickness. The area equation uses a 24 × 24
Gauss rule and a scalar root solve. An independent 48 × 48 evaluation
checks the area, and the result table also gives the area of each
faceted approximation. Even mesh sizes include the point of minimum gap.
The two nets are prescribed and mirror related. No control height was
fitted to a field value.

## Independent sheets

The [pair integrator](../../src/casimir_search/em/pair.py) supports distinct
meshes, edge counts and shapes. For two surfaces partition the current
matrix into diagonal blocks $A,B$ and an off-diagonal block $C$. Form

$$
A=L_A L_A^T,\qquad X=L_A^{-1} C,\qquad
B-X^T X=L_B L_B^T .
$$

For dipole right hand sides $F_A^T,F_B^T$, accumulate the same covariance
as the full system using

$$
Y=L_A^{-1} F_A^T,\qquad Z=L_B^{-1}(F_B^T-X^T Y),
\qquad F M^{-1} F^T=Y^T Y + Z^T Z.
$$

This factorization keeps the full coupling between the two conductors.
Recomputing the cross distances each frequency reduces storage. The same
self, near and probe quadratures apply to each sheet separately. A bound on
the distance between bounding boxes certifies that every cross pair lies
outside the near-panel correction radius. If the bound fails, use the
[direct solver](../../src/casimir_search/em/integrate.py) within its face
limit. The pair solver allows at most 6,272 triangles on each body.

[Unit tests](../../tests/test_pair.py) use unequal edge counts, swap the
bodies, reflect coordinates on each Cartesian axis, compare all tensor
components with existing solvers and check force balance. The campaign
also measures $\|\partial_i T_{ij}\|_2$ using centered finite differences
with step $10^{-4}$ at four interior points. The resulting maximum tests
local momentum conservation in vacuum. A finite set of points can miss
other residuals. The trace identity is built into the tensor construction,
so it only checks bookkeeping. The force routine imposes equal and
opposite forces pairwise. The existing interaction-energy derivative
test provides another check.

### Geometry and material budget

Write $p=u-1/2$, $q=v-1/2$, with $u,v$ in the unit square. Each sheet
uses its own projected width $w$ and outward displacement $h$.

$$
(x,y,z)=(wp,wq,\pm(1/2+h(u,v))),\qquad
w\int_{[0,1]^2}\sqrt{w^2+h_u^2+h_v^2}\,du\,dv=9.
$$

The [geometry module](../../src/casimir_search/em/design.py) solves for
$w$ by bracketing the area root. Gauss rules of orders 24 and 48 per
smooth span must agree with the target area within $10^{-10}$. Recorded
triangle areas show how the numerical approximation differs from that
smooth budget. The model uses ideal zero-thickness sheets. An area
constraint only represents a material volume for a specified thickness.

The 50 input heights are independent coefficients of two clamped
bicubic splines with a single central knot per axis. The convex hull of
each span's Bézier coefficients certifies $0\le h\le0.30$ throughout.
This sufficient test can reject some valid graphs. The comparison set
also requires equality of the unit minimum separation and 0.35 minimum
clearance to the centered cube of side 0.30. Both profiles either reach
zero at the center, or one spans the full width at zero displacement
while the other reaches zero somewhere. In the latter case the minimum
clearance is for the pair as a whole. Each sheet individually stays at
least 0.35 away. Local separation and projected width can vary. Every
case fits inside $[-1.5,1.5]^2\times[-0.8,0.8]$.

### Deformation families

The [fixed profiles](../../src/casimir_search/em/deformations.py) use
peak displacements $a=0.03,0.12,0.30$ and a flat control. Let
$R=2(p^2+q^2)$ and $D=4B_2(u)B_2(v)$ where $B_2$ is the central
cubic basis function, indexed from zero. The wave and rim tests use
analytic height graphs to preserve the exact sinusoid and flat center
before triangulation. The other families use the 5 × 5 spline nets.

| Family | Lower outward displacement | Upper outward displacement |
| --- | --- | --- |
| Flat | 0 | 0 |
| Paraboloids | $aR$ | $aR$ |
| Convex toward target | $aR$ | 0 |
| Concave toward target | $a(1-R)$ | 0 |
| Saddle | $a(1/2+2p^2-2q^2)$ | 0 |
| Central bump | $a(1-D)$ | 0 |
| Central depression (dent) | $aD$ | 0 |
| Mixed | $a(1-D)$ | $aR/2$ |
| Crossed cylinders | $4ap^2$ | $2aq^2$ |
| Offset | Tapered displacement of one outer control row | Transposed and reversed profile with 70% amplitude |
| Curved rims | $a[(4\lvert p\rvert-1)_+^3+(4\lvert q\rvert-1)_+^3]/2$ | Same |
| One or two waves | $a\sin^2(m\pi p)$, $m=1,2$ | 0 |

### Three rankings

The [score functions](../../src/casimir_search/em/ranking.py) use equal
volume weights. Minimize $\overline{T_{00}}$, maximize
$\int_V\max(-T_{00},0)\,d^3x$, and separately minimize the volume mean
of $T_{\mu\nu}k^\mu k^\nu$ over one common direction
$k=(1,\mathbf n)$ with $\lVert\mathbf n\rVert=1$. In this static model
the third score is $\overline{T_{00}}+\lambda_{\min}(\overline{T_{ij}})$.
It keeps the direction fixed throughout each target. The axial mean and
minimum over individual points and directions are separate diagnostics.
None of these scores represents a complete-ray integral.

Compare the same 37 cases across resolutions. The screening criterion
requires Spearman correlation at least 0.98, identical top-five sets
without a cutoff tie, unchanged comparisons against flat plates, and
less than 2% relative score error for each of the five finest leaders.
These thresholds are study decisions. Passing on a fixed panel of
deformations cannot guarantee the ranking of arbitrary new shapes.

### Periodic corrugation reference

[Emig, Hanke, Golestanian and Kardar](https://arxiv.org/pdf/cond-mat/0211193)
give the mixed order-$a^2$ term in the interaction energy of periodic
corrugations. The [reference function](../../src/casimir_search/em/corrugation.py)
uses equations 46 and 50 and sums the Lerch series of equation 49.
For equal phase, $x=H/\lambda$ and $J=J_{TM}+J_{TE}$, the energy and
normal force coefficients per projected area are $J(x)/H^5$ and
$[5J(x)-xJ'(x)]/H^6$. The force convention is positive upward on the
upper sheet. A positive mixed coefficient is compatible with a net
attractive force.

[The CPU test](../../scripts/campaigns/electromagnetic/waves.py) uses
finite squares of projected width 3, $H=1$, wavelength 3 and profiles
$z=\pm H/2+s a\cos(2\pi x/3)$ with independent signs $s$. For energy
or upper normal force $Q$, extract

$$
\frac{Q_{++}+Q_{--}-Q_{+-}-Q_{-+}}{4\times 9 a^2}.
$$

The signs cancel terms that depend on only one sheet. Finite edges,
higher powers of amplitude and mesh errors remain. This fixed mean-gap
test measures the interaction at changing clearance and area. Its
outputs are excluded from the fixed-clearance local-field rankings.

## Evolution of two sheets

The [search protocol](../../scripts/campaigns/electromagnetic/README.md#evolution-and-verification)
uses the Phase 3 static PEC equations and three rankings above. Only the
signed mean enters selection. Both surfaces are independently supplied
tensor-product cubic splines with two spans per axis, clamped knot vector
$(0,0,0,0,0.5,1,1,1,1)$ and a 5 × 5 coefficient matrix $H$ per sheet.
For $u,v$ in the unit square the coordinates are

$$
(x,y,z)=\left(w(u-1/2),w(v-1/2),s[1/2+B(u) H B(v)^T]\right)
$$

with $s=-1$ below and $+1$ above. The widths $w$ vary independently
to keep the smooth area at 9. The [area solve](../../src/casimir_search/em/design.py)
integrates $w\sqrt{w^2+h_u^2+h_v^2}$ with 24 Gauss points per span per
axis, then checks at 48 and 64 points to absolute tolerance $10^{-10}$.
The triangulated area approaches that smooth area on refinement.

### Continuous constraints

[Five parameterizations](../../src/casimir_search/em/contacts.py) retain
different contacts. A unit gene usually enters as its square, giving
more resolution near zero height. There are 50 supplied coefficients.
The constraints reduce the maximum free dimension in this campaign to
42. The families cover only part of the feasible set.

| Family | Genes | Gap witness and permitted deformation |
| --- | ---: | --- |
| pocket | 9 | Free lower interior, pinned perimeter and flat upper sheet. Several interior peaks can coexist. |
| corner | 24 | Free lower controls except one corner. Flat upper sheet. |
| center | 42 | Both sheets touch the respective height bounds at the center. Signed inner controls permit nonmonotone profiles. |
| channel | 38 | One lower rim midpoint lies beneath a zero-displacement line across the upper sheet. |
| ledge | 29 | A lower corner faces an undisturbed half of the upper sheet. The far upper half can bend. |

The tensor-product Bézier hull on each span must remain between 0 and
0.30. This bounds the entire interpolant, including between mesh nodes,
even with signed spline coefficients. Widths at most 3 keep the sheets
inside the 3 × 3 × 1.6 box. The vertical distance between **any** two
points on opposite sheets is at least 1. Evaluating both splines at one
common world-space witness establishes equality. For channel and ledge,
reduce the upper amplitude as needed so its width reaches that witness.
The upper center is 0.35 above the nearest face of the side-0.30 target
cube. This also attains the lower bound on distance to either sheet.
The constraint is on the closest approach of the union. A depressed lower
center can be farther from the target.

### Selection and diversity

The [population schedule](../../scripts/campaigns/electromagnetic/population.py)
evaluates ten controls first. They include flat plates, all seven successful
depths from 0.01 through 0.07, and two multiple-depression starts.
Two scrambled Sobol sequences (410041 and 410088) each contribute 2,048
points. The first Sobol coordinate chooses a family, the second sets the
amplitude regime. Four families include draws near the previous depression.
Independent random streams seeded at each scramble plus 1,000 drive evolution.

Each of the ten run–family combinations gets 20 parents, with three
places reserved for random draws outside the leading set. Per-family
selection prevents the best family from displacing the others during
50 generations of differential evolution. The [strategy](../../src/casimir_search/strategies.py)
mixes rand/1 and current-to-pbest/1, uses binomial crossover and reflects
coordinates at the unit boundaries. The best two families per scramble
then start four positive-weight, full-covariance CMA-ES runs. Each uses
ten offspring over 50 generations, with initial step size 0.012 for
pocket and 0.035 otherwise. Adaptation uses the unfolded displacements
as in the [CMA-ES update equations](https://arxiv.org/pdf/1604.00772).
Only the evaluated coordinates are folded. Separate scrambles share
controls, constraints, code and discretization bias.

### Accuracy checks

The [holdout](../../scripts/campaigns/electromagnetic/evolve.py) contains
32 new, asymmetric, doubly curved inputs generated with seed 410032.
The primary screen must have rank correlation at least 0.98, overlap of
at least four of the five leaders, relative fine regret below 0.2% and
maximum scaled top-five error below 2%. Regret compares the fine score of
the screen winner to the fine minimum. Both errors use the magnitude of
the fine minimum as denominator. The test samples a range of shapes.
Scores within a very narrow basin can still change order.

| Key | Pair faces | Grid | Gauss nodes and cutoff | Current space and connectivity |
| --- | ---: | ---: | --- | --- |
| screen | 4,096 | 6³ | 16, 32 | RWG graded |
| medium | 9,216 | 10³ | 32, 32 | RWG graded |
| fine | 12,544 | 10³ | 32, 32 | RWG graded |
| spatial | 12,544 | 20³ | 32, 32 | RWG graded, Phase 3 comparison |
| target | 12,544 | 20³ | 48, 48 | RWG graded, primary final estimate |
| alternate | 12,544 | 20³ | 48, 48 | RWG uniform and opposite diagonal |
| pair44 | 7,744 | 20³ | 48, 48 | RWG graded, matched isolated sheets |
| flux24 | 2,304 | 20³ | 48, 48 | BDM1 graded, opposite diagonal |
| flux32 | 4,096 | 20³ | 48, 48 | BDM1 graded, opposite diagonal, matched isolated sheets |

Grading is 1.6. Panel order is 6 with near factor 1.5 and probe degree 5.
The independent [linear flux implementation](../../src/casimir_search/bdm.py)
uses two traces per internal edge, a first-order
[Brezzi–Douglas–Marini space](https://defelement.org/elements/brezzi-douglas-marini.html).
On a triangle of area $A$, for the edge opposite $v_i$ one local function
at endpoint $j$ is $\lambda_j(v_j-v_i)/(2A)$. Its divergence is $1/(2A)$.
Adding the two endpoint functions recovers the RWG function. The second
calculation factors one coupled matrix and contracts the electric and
magnetic sources separately. It shares Green functions, panel corrections,
probe quadrature and the ideal conductor model with the main calculation.
It tests sensitivity to the discrete current space and assembly route.
Common systematic error remains possible.

### Resolving small differences

For each candidate and reference, compute $g_j=\bar\rho_{\rm ref,j}-
\bar\rho_{\rm trial,j}$ at each matched rule $j$. A positive gain favors
the candidate. The [comparison](../../scripts/campaigns/electromagnetic/evolution_analysis.py)
sums absolute changes in **paired gains** along six edges, from medium to
fine, fine to spatial, spatial to target, target to alternate, target to
flux32, and flux24 to flux32. Call a difference resolved in these tests
only when all seven gains have the same strict sign and the magnitude of
the target gain exceeds that sum. This diagnostic was chosen before the
final checks finished. Several terms can overlap. It provides neither a
confidence interval nor a rigorous bound on the continuum error.

Record the two isolated sheet means and subtract both from the pair to
obtain the interaction mean at identical settings within each basis.
Also move each finalist by ±0.003 times one fixed standard normal vector
in gene space (seed 411000 plus trial ID), reflect at the bounds and
recertify both sheets. This probes one local direction per design.
Report perturbation effects separately from numerical sensitivity.
