# Clearance-constrained electromagnetic enclosures

[Measured comparisons](../../results/electromagnetic/shells-01/README.md) · [Field convention](METHOD.md)

## Objective and admissible set

Minimize the signed volume average of the renormalized electromagnetic energy density in a specified vacuum region V. Work at zero temperature with stationary, perfectly electrically conducting (PEC) sheets, vacuum on each side and only the infinite-space field subtracted. One common L fixes lengths and densities in ℏc/L⁴. Sheet area is counted once, at most 18 L². Every sheet must avoid the interior of D = V + B(h), the Minkowski sum with a ball of radius h = 0.35 L. The [18 L² equality experiment](../../results/electromagnetic/mechanism-01/README.md) is a different admissible set.

Class A encloses the region with one welded shell. B leaves two opposing circular ports along z. C has six separated patches. The seam gap measures inter-body distance. Bores measure free straight-line diameter. H and O are separate topology probes. The signed electric and magnetic terms include self contributions. The full static tensor has zero flux by construction. The least mean null projection is the mean energy plus the smallest eigenvalue of the averaged spatial stress, with unit temporal component. It describes a finite volume. No full-ray inference follows.

## A comparison argument for the ideal PEC model

This is a proposed derivation, with a numerical relaxation below. It assumes well-defined PEC traces on piecewise Lipschitz surfaces, the vacuum imaginary-frequency representation and interior limits of smeared sources. It does not assert a sharp bound or claim priority. For related domain bounds on a different observable see [Venkataram et al.](https://www.princeton.edu/~arod/papers/Venkataram20-CP.pdf).

At each imaginary wavenumber κ > 0, take the positive Maxwell form

$$
a(E,E)=\|\nabla\times E\|^2+\kappa^2\|E\|^2.
$$

Use the full curl space, retaining the longitudinal part of the resolvent. Impose vanishing tangential trace at the sheets S. Write R₀ for the free inverse and R_S for the constrained inverse on all vacuum components. Let R_D denote the inverse restricted to fields in D with zero tangential trace, extended by zero. A test field supported this way satisfies every admissible exterior PEC constraint. Since the inverse quadratic form at a source f is the supremum of $2\operatorname{Re}(f,E)-a(E,E)$, nesting the test spaces gives

$$
0\preceq R_D\preceq R_S\preceq R_0,\qquad
0\preceq \Delta_S=R_0-R_S\preceq \Delta_D.
$$

This comparison even allows holes and disconnected sheets. The material cap only restricts the allowed set further. Apply the ordering to smooth probes and their curls before taking a coincident-point limit inside V. At positive clearance the scattering kernels are smooth there. Let P collect electric probes multiplied by κ and magnetic probes acted on by curl, with square-root volume weights. Then $G_S=P\Delta_S P^*$ obeys $0\preceq G_S\preceq G_D$. In the project's Wick-rotated convention,

$$
U_S=\frac{1}{2\pi}\int_0^\infty
\operatorname{Tr}(J G_S)\,d\kappa,\qquad J=\operatorname{diag}(I_E,-I_B).
$$

Thus the offset shell maximizes each nonnegative quadratic response separately. Its positive electric cost competes with the negative magnetic term. Opening the enclosure can help only if the electric response lost exceeds the magnetic response lost. The signed trace has no immediate monotonicity.

### Two lower estimates

Dropping the electric term shows $U_S\ge U_{B,D}$, the signed magnetic contribution in the offset cavity. A weaker pointwise comparison follows by restricting the fields to a ball of radius h about each probe. Only the magnetic dipole term survives in its magnetic center response. Using the regular and decaying radial waves in [Saharian, Eq. 14.20](https://arxiv.org/pdf/0708.1187#page=60), the TE term at the center gives

$$
U_S\ge -\frac{C_B}{h^4},\quad
C_B=\frac{1}{2\pi^2}\int_0^\infty
\frac{x^3e^{-2x}}{(x-1)/(x+1)+e^{-2x}}\,dx
\simeq 0.11866279.
$$

[Center quadrature](../../scripts/campaigns/electromagnetic/controls/limits.py) gives −7.90756 at h = 0.35. The electric coefficient +0.08055503 restores the known signed center coefficient −0.03810776. These coefficients also admit a separate check by multiplying the two computed center components for the spherical control by its radius to the fourth power.

Keep cross-probe and electric–magnetic correlations for a sharper relaxation. For a finite probe rule, write $G_S=G_D^{1/2} X G_D^{1/2}$ with $0\preceq X\preceq I$ on the range. Minimize over all such X at each frequency independently. Diagonalizing the signed matrix gives the negative-eigenvalue sum

$$
U_S\ge \frac{1}{2\pi}\int_0^\infty
\sum_j \min(0,\lambda_j(G_D^{1/2} J G_D^{1/2}))\,d\kappa .
$$

Indeed each diagonal entry of X in that eigenbasis lies between zero and one. Taking the projector on the negative part attains the relaxed minimum. A fixed physical conductor must produce compatible responses at all frequencies. There is no construction here for realizing that projector.

The algebraic inequality holds for the exact response at any positive-weight probe rule. The [computation](../../src/casimir_search/em/envelope.py) forms the off-diagonal blocks by two methods, includes the integration weights, symmetrizes and clips small negative Gram eigenvalues. The output tracks the discarded negative mass, sum of skew Frobenius norms and signed trace. The surface method uses a slightly enlarged faceted D. The source method approximates the analytic D. Neither finite mesh, frequency cutoff nor target quadrature has a certified continuum remainder. The reported numerical relaxation is an estimate, with no rigorous last digit. A proof of optimality would need a stronger constraint coupling the two field responses, or a feasible construction attaining a sharp bound.

## Parameterizations and certificates

- For cubes, the analytic baseline is the boundary of the target plus a 0.35 L ball. Vary core half-side k with the [rounded family](../../src/casimir_search/em/rounded_family.py). The p-ball competitors circumscribe D. Their radius maximizes the p-norm of a box corner translated by a direction on a sphere. The [one-dimensional maximization](../../src/casimir_search/em/radial.py) adds a curvature-based interpolation allowance.
- Spherical, ellipsoidal, rectangular and cylindrical targets have volume 0.027 L³. Width ratios are 2:1:0.75 for the ellipsoid, 2:1:1 and 2:2:1 for the boxes, and equal diameter and height for the cylinder. The [target module](../../src/casimir_search/em/targets.py) solves for the offset along unit rays. It uses Gaussian product rules for boxes and squared radius, azimuth and height integration for curved targets.
- Cube separation tests all triangle edges, projected supporting corners and endpoints. For the other convex targets each triangle is placed beyond a target support plane plus h. The projected minimum over the three vertices proves the same inequality at every point by convexity. This is a conservative certificate. In the tables clearance for analytic surfaces is a guaranteed floor and their area uses the exact rounded formula or solid-angle quadrature. Mesh area is the sum of all facet areas. Fixed-scale comparisons use the parent dilation and, for other targets, the same support planes. They distinguish actual deformations from motion of the entire mesh during clearance correction.
- Nonnegative radial lifts preserve containment. The 98 localized caps use a compact cubic profile in the directional dot product. The signed controls of a 5³ tensor-product cubic B-spline are squared after evaluation. The implicit family sets a radial residual minus a squared 12-mode field to zero. This permits asymmetry, multiple extrema and nonconvexity within a star-shaped chart. It cannot change genus. An explicit raised loop tests a different genus. Its feet track two mesh cells so its dimensions change with resolution. Staggered independent covers test a three-body alternative. Neither topology probe belongs in the port or seam leaderboards.
- The [search](../../scripts/campaigns/electromagnetic/shell_free.py) preserves three separate families per target or opening. Each starts with eight scrambled Sobol points. Equal numbers of DE and CMA-ES generations follow, four of each for the main closed target, two for each opening or gap and one for each additional target. Two designs per representation survive to medium resolution. Both solvers nominate a nonzero challenger for refinement. This is a bounded exploration of the stated families.

## Independent checks

RWG panel currents use the exterior and interior vacuum. Linear edge fluxes (BDM) are a second current discretization sharing the integral kernel. They do not give independent physics for open surfaces. For closed enclosures a separate solver cancels the tangential electric field of each probe at analytic boundary nodes using exterior dual sources. It uses independent field kernels and linear systems. The two solvers share the stress convention and target weights. The original electric-source variant failed the cube control and remains excluded. See the [run evidence](../../results/electromagnetic/shells-01/README.md).
