# Searching for locally negative null stress

The first comparison asks whether changing a body's shape and orientation
improves the local score once the spacing of equal-volume spheres has also
been optimized. The staggered layout is one starting family. A later search
can release the threefold symmetry and move individual bodies independently.

## Geometry

![Top view and axial section of the illustrative geometry](seed.svg)

The [example](../../scripts/campaigns/shapes_3d/configs/staggered.json)
uses a common length unit. Its numbers are choices for a geometry check.
They have no measured advantage.

| Parameter | Meaning |
| --- | --- |
| `tube_radius` | Minimum transverse distance R from the z axis to every surface |
| `sphere_radius` | Radius s of a sphere with the volume of one body |
| `layer_separation` | Distance between the two planes of centers at opposite z |
| `twist_deg` | Azimuthal offset of the upper triple relative to the lower one |
| `aspect_ratio` | Polar semiaxis a divided by equatorial semiaxis b |
| `tilt_deg` | Angle from the outward axial direction toward the radial direction |

Set $a b^2 = s^3$ for each spheroid. Its polar axis lies in a plane through
the z axis. For tilt $\theta$, the ring of centers has radius
$R + \sqrt{a^2 \sin^2 \theta + b^2 \cos^2 \theta}$. The projected inner edge then
touches the same tube for every tilt. Setting $a=b=s$ gives the control.

The [geometry builder](../../src/casimir_search/geometry.py) requires disjoint
bounding spheres. This sufficient test can reject valid close pairs. Use a
tighter surface distance test before interpreting the edge of that search
domain as a physical optimum.

## Proposed observables

Start with a massless, minimally coupled scalar field in flat 3+1 dimensions,
static Dirichlet boundaries and units $\hbar=c=1$. Fix $k=(1,0,0,1)$ in
$(t,x,y,z)$ coordinates. Define $q(\mathbf{x})=k^\mu k^\nu \langle T_{\mu\nu} \rangle_{\rm ren}$
using the empty-space vacuum as the subtraction reference. Keep contributions
from individual bodies when evaluating the local field.

**Minimize the volume mean.** Use a fixed ball B of radius R/4 centered at
the origin for the first comparison. Lower scores are better. Report the
value and its uncertainty even if every candidate scores above zero.

$$
S = \frac{R^4}{\operatorname{Vol}(B)} \int_B q(\mathbf{x})\,d^3x
$$

**Check the complete ray separately.** For the static field use the straight
ray $(t,x,y,z)=(\lambda,0,0,\lambda)$. Report the positive and negative contributions,
the finite integration interval and a bound or estimate for each missing tail.

$$
A = R^3 \int_{-\infty}^{\infty} q(0,0,z)\,dz
$$

A negative S alone says nothing conclusive about the sign of A.
[Fewster, Olum and Pfenning](https://arxiv.org/abs/gr-qc/0609007) establish
the averaged null energy condition for a minimally coupled free scalar
under specified assumptions on a flat tube around the ray and its causal
structure. Check those assumptions, subtraction, normalization and convergence
if a calculation gives a negative full integral.

## From reference calculation to search

1. Test the vacuum subtraction and a known boundary solution on CPU in
   float64. The [aperture benchmark](../apertures/STATUS.md) gives a separate
   complete-ray check for a solver that supports an infinite screen.
2. Evaluate the seed and its control. Check rigid rotations about z,
   permutations and a uniform rescaling of every length. Refine surface
   resolution, frequency integration, ball quadrature and ray tails separately.
3. Sweep twist and separation for both families. Vary tilt and aspect ratio
   for the spheroids while fixing R and s. Compare the best of each family
   under declared bounds and evaluation budgets. Repeat with independent
   seeds before interpreting an optimizer ranking.
4. Once the CPU scores converge, compare a GPU implementation on the same
   inputs. Measure memory through the full solve before distributing independent
   candidates across devices. Preserve inputs and convergence tables for
   finalists. A difference smaller than the numerical uncertainty is unresolved.
