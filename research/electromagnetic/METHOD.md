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
