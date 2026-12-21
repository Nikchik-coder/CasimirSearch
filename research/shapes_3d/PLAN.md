# Inverse design of six Casimir bodies

The first search asks which shape and placement make the signed mean null
stress most negative in a fixed vacuum cylinder. Compare each ellipsoid
configuration with independently height-tuned spheres. The [campaign
guide](../../scripts/campaigns/shapes_3d/README.md) gives executable commands
and the [pilot archive](../../results/shapes_3d/pilot/README.md) holds the
supplied data.

## Pilot geometry

Let a denote the empty tube radius. In units of a, each of six bodies has
five coordinates, height, azimuth offset, radial parameter u, tangential
parameter v and tilt about the radial direction. In the radial, rotated
tangential and rotated vertical directions the semiaxes are
$0.34(e^u,e^{-u/2+v},e^{-u/2-v})$. Their product fixes the volume.
The center radius equals one plus the radial semiaxis. Each surface
therefore has unit clearance. Reject intersecting bounding spheres.

The first family starts from six sectors spaced by 60°, with offsets up to
0.06 radians in either direction and heights from −2.2 to 2.2. The paired
family allows the upper triple an additional 60° of rotation and requires
heights of magnitude at least 0.6 on opposite sides. The ranges are
−0.25 to 0.25 for u, 0 to 0.18 for v and ±90° for tilt.

## Observables

Use a massless scalar field at minimal and conformal coupling in flat 3+1 dimensions,
static Dirichlet boundaries and units $\hbar=c=1$. Fix $k=(1,0,0,1)$ in
$(t,x,y,z)$ coordinates. Define $q(\mathbf{x})=k^\mu k^\nu \langle T_{\mu\nu} \rangle_{\rm ren}$
using the empty-space vacuum as the subtraction reference. Keep contributions
from individual bodies when evaluating the local field.

**Minimize the volume mean.** Use a cylinder B centered at the origin with radius 0.35a and half-height 0.4a. Lower scores are better. Report the
value and its uncertainty even if every candidate scores above zero.

$$
S = \frac{a^4}{\operatorname{Vol}(B)} \int_B q(\mathbf{x})\,d^3x
$$

**Check the complete ray separately.** For the static field use the straight
ray $(t,x,y,z)=(\lambda,0,0,\lambda)$. Report the positive and negative contributions,
the finite integration interval and a bound or estimate for each missing tail.

$$
A = a^3 \int_{-\infty}^{\infty} q(0,0,z)\,dz
$$

A negative S alone says nothing conclusive about the sign of A.
[Fewster, Olum and Pfenning](https://arxiv.org/abs/gr-qc/0609007) establish
the averaged null energy condition for a minimally coupled free scalar
under specified assumptions on a flat tube around the ray and its causal
structure. Check those assumptions, subtraction, normalization and convergence
if a calculation gives a negative full integral.

## Numerical checks and next experiment

The [field solver](../../src/casimir_search/field3d.py) collocates the
Dirichlet boundary condition at surface points with interior sources.
For each imaginary frequency f it solves a dense float64 system with the
kernel exp(−fr)/(4πr). Write K for the negative scattered Green function.
The minimal integrand is (f²K − ∂z∂z′K)/π at coincidence. Conformal coupling
adds the second axial derivative of K along the diagonal divided by 6π.
Check that this total derivative integrates to zero on the complete ray.
The quadrature includes both infinite tails via |z|/a = 4/t, 0 < t < 1.

Compare against the exterior spherical partial waves and an independent
[single-layer discretization](../../src/casimir_search/single_layer.py).
See [Schwartz-Perlov and Olum](https://arxiv.org/abs/hep-th/0507013) for
the isolated sphere at general coupling. Vary frequency cutoff, surface
resolution, source depth, orientation and probe quadrature. A ranking that
changes within those checks remains unresolved.

The pilot reaches both shape bounds. Before extending the family to
toroids, shells or perforated bodies, vary those bounds under explicit
minimum thickness and surface area constraints. Compare shapes with the
same clearance, volume and target. A scalar result alone cannot predict
electromagnetic performance or establish scientific novelty.

## Earlier geometry preview

This separate example uses spheroids and a ball of radius R/4. It does not set the pilot parameters.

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
