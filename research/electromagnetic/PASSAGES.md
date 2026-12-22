# Accessible null stress in finite aluminum channels

[Results and uncertainty](../../results/electromagnetic/passages-01/README.md) · [Run instructions](../../scripts/campaigns/electromagnetic/README.md#open-passages) · [Device baseline](DEVICE.md)

## Observable

In a stationary reciprocal equilibrium with no imposed flux the symmetrized
Poynting vector vanishes. Use orthonormal cylindrical components in vacuum,
$c=1$, and $k^\mu=(1,\mathbf n)$ with unit spatial direction and affine
coordinate in units of length. Subtract the empty Minkowski ground state.
Write $C=\epsilon_0\langle EE\rangle+\mu_0^{-1}\langle BB\rangle$ after
subtraction, $u=\mathrm{tr}(C)/2$. The full symmetric tensor is

$$
 T=\begin{pmatrix}
 u&0&0&0\\0&u-C_{rr}&0&-C_{rz}\\0&0&u-C_{\phi\phi}&0\\
 0&-C_{rz}&0&u-C_{zz}
 \end{pmatrix},\qquad N=2u-\mathbf n^T C\mathbf n .
$$

Reflection in the meridional plane removes $C_{r\phi}, C_{\phi z}$ even
for a fore-aft asymmetric channel. The [tensor samples](../../results/electromagnetic/passages-01/tensor.csv)
give all eight electric and magnetic entries before their sum. Along the axis
$N_z=C_{rr}+C_{\phi\phi}$. A negative value can coexist with positive $u$.
The minimum over directions at one point is $2u-\lambda_{\max}(C)$.
Varying the direction from point to point does not define a null geodesic.
The direction control fixes a direction in the displayed plane. Axial
leaderboards use one straight ray through the center.

At $T>0$ the imaginary-frequency solution returns the change from free
thermal equilibrium. Add $u_b=\pi^2(k_B T)^4/[15(\hbar c)^3]$ and
$p_b=u_b/3$ for the physical vacuum stress. Thus $N_{\rm phys}=\Delta N+4u_b/3$.
For isolated devices the physical complete integral diverges to positive
infinity at equilibrium. The finite-path physical integral in the tables
covers exactly the device length. A complete subtracted integral only
measures the change. Material rest energy lies outside the vacuum sampling mask.

## Finite structures

Use a cylinder of radius 215 nm with length $369N$ nm. A spherical bore
has $a(z)=\max(D/2,\sqrt{(167.5^2-z^2)_+})$ nm for local cell coordinate
$|z|\le184.5$ nm. The uncut web between spheres is 34 nm. This is a finite
column in vacuum, with flat end caps and no surrounding FCC array.
The exterior boundary breaks the original bulk-host symmetry.
The four finalists share an 80 nm through-hole. Freeform names encode
the periodic cubic interpolant through seven radii on the equally spaced
axial knots including both ends. Clip the interpolant below 40 nm.
For a chain all cells repeat the same bore and conductor, with no double
count at a join. Fix the metal volume per pitch within a chain series.
Geometry comparisons across families report different masses and hold
the outer envelope fixed. The plate, pair of rings and toroid controls
use their own finite outer dimensions in [the geometry code](../../src/casimir_search/em/bore.py).
The asymmetric probes vary along the axis. This reduction imposes rotational symmetry.

## Two independent response calculations

Both use the passive local bulk Lorentz–Drude fits from [Rakić et al., Tables 1–2](https://doi.org/10.1364/AO.37.005271)
on the imaginary axis. The dimensionless inverse length $\kappa$ uses 100 nm
as unit $L$. Multiply integrated covariances by $\hbar c/L^4$.
For $T=0$, a Gauss rule in $\sqrt{\kappa}$ handles low frequencies.
At finite temperature sum Matsubara modes with half weight at zero.
Keep the first six nodes and compress the remaining positive discrete
measure by Lanczos quadrature. Where applicable the static point is a
small-frequency surrogate ($\kappa=0.0003$, $\epsilon-1=10^4$).
Both codes share this quadrature family and the optical fits.
The change at 4 K from zero is smaller than the solver disagreement.

### Radial finite volumes and axial propagation

[Section](../../src/casimir_search/em/passage.py) uses a discrete transverse
gradient $G$ and curl $H$ with $HG=0$ on a stretched staggered radial mesh.
Choose phase $E_\phi=iV$ in the $e^{im\phi}$ sector. For tangential vector
$u=(E_r,V)$ and longitudinal scalar $Z$ the Euclidean quadratic form is

$$
 \int dz\,\bigl[\|u'-G Z\|^2+\|Hu\|^2+
 \kappa^2(u^T\epsilon_t u+Z^T\epsilon_z Z)\bigr].
$$

Eliminate $Z$. With $v=\kappa u$ and $w=u'-G Z$,
$v'=(\kappa I+G\epsilon_z^{-1}G^T/\kappa)w$ and
$w'=(\kappa\epsilon_t+H^TH/\kappa)v$. Diagonalize the vacuum guide
and rescale each conjugate pair to unit lead admittance. In these
coordinates $x'=Ay,\ y'=Bx$. For $A=LL^T$ diagonalize
$L^T B L=U p^2 U^T$. The slab Dirichlet-to-Neumann blocks for width
$h$ are $Z_p\coth(ph) Z_p^T$ and $-Z_p\,\mathrm{csch}(ph)Z_p^T$
with $Z_p=L^{-T}U\sqrt{p}$. Eliminate interior ports by Schur complements.

For left and right inward loads $l,r$ let $M=(l+r)^{-1}$. The vacuum-subtracted
coordinate, flux and mixed Green blocks divided by $\kappa$ are
$M-I/2,\ I/2-lMr,\ Ml-I/2$. Apply the electric minus sign from Wick
rotation, reconstruct axial fields with $G^T,H$, then add the curl response.
Only $|m|=1$ contributes to the axial null contraction at radius zero.
The semi-infinite vacuum leads decay as $\exp[-(q_i+q_j)|z|]$ in mode
pairs. Their full signed integrals therefore use $1/(q_i+q_j)$.
The outer radial PEC truncation is present in the reference too. Its
radius increases under refinement. Tiny numerical negative tails in that
auxiliary guide are insufficient evidence of an exterior effect.
Use Schur doubling to decouple the remote ports of an infinite repeated
cell. Compare the periodic cell with the interiors of finite chains and
their signed increments. An infinite periodic system has no entrance.

Radial electric mixing uses harmonic averages and tangential mixing uses
arithmetic averages. Oblique walls become steps. This makes the local
magnitudes converge slowly. The grid PEC control uses a high dielectric
contrast, $10^8$. Its flat 200 nm gap check at 48, 80 and 112 radial
intervals up to 800 nm gives −1.07834, −1.09881 and −1.10464 J/m³
against $-\pi^2\hbar c/(180s^4)=-1.08344$ J/m³. The finest differs by
1.96%. Allow for the finite guide subtraction and the axis reconstruction.
This planar error cannot be transferred to curved geometries.

### Fourier surface currents

[Ring currents](../../src/casimir_search/em/ring_current.py) solve the
coupled tangential electric and magnetic interface equations (PMCHWT)
directly in infinite space. Use meridional hats divided by radius and
azimuthal pulses. For electric currents the angular basis has cosine
meridian and sine azimuthal phase. The magnetic pair is shifted by a
quarter period. With $g_q=e^{-qR}/(4\pi R)$ define $G_q$ as the vector
single layer, $V_q$ as its scalar divergence–divergence form and $C_q$
as the tangential curl coupling. Let $q^2=\kappa^2\epsilon$ in metal.
After multiplying the magnetic equation by minus one, the reciprocal matrix is

$$
 \begin{pmatrix}
 V_\kappa+\kappa^2G_\kappa + V_q/\epsilon + \kappa^2G_q &
 \kappa(C_\kappa+C_q)\\
 \kappa(C_\kappa+C_q)^T &
 -(V_\kappa+V_q+\kappa^2 G_\kappa+q^2 G_q)
 \end{pmatrix}.
$$

PEC keeps the exterior electric block alone. The projected vacuum
dipoles couple by $(\kappa^2 I-\nabla\nabla)g_\kappa$ and
$\kappa\nabla g_\kappa\times$. Contract the solved fields with the same
source columns, reversing the sign of the magnetic source quadratic form.
[General probes](../../src/casimir_search/em/ring_tensor.py) include
azimuthal orders 0 through 10 on the finer map. The code integrates
the azimuth first, splits coincident meridian panels into graded
Duffy triangles and tests the resulting kernel on each basis pair.
At zero radius the independent angular probe reduces to the $m=1$
formula for the transverse components. The central samples exclude
points within 52 nm of the wall for the four finalist maps. Wider
aperture disk checks use a separate radial mesh. Never interpolate
through unsampled metal.

## Numerical masks and signs

PCHIP interpolates each axial profile, splitting at every zero before
integrating $I_-=\int[-N]_+\,dz$. $I_+=I+I_-$ and the complete integral
$I=I_+-I_-$ include the exterior. The grid uses exact spectral tails for
the signed sum, with the negative part sampled to 3.6 μm past each end.
For the surface profiles sample the exterior to 40 μm past each end and
use separate Simpson integrals. Cross-check all four finalists by mapping
each lead with $s=70u/(1-u)$ nm, 84 nodes per lead, and a 156-point
interior rule. The frequency and spatial truncations have no rigorous
interval enclosure. A central 100 nm window is predefined at $[-50,50]$.
Continuous length counts the longest negative interval within the device.
Disk area measures the connected negative region at $z=0$ truncated 1 nm
short of the minimum bore radius. Thus the disk can be traversed but some
off-axis rays have very small clearance downstream.

## Material sensitivity

The oxide test adds 1–5 nm radially on the bore and the outside surface,
using the [ordinary sapphire proxy](DEVICE.md) continued to imaginary
frequency. The open clearance decreases accordingly. End-cap coating,
chemical disorder and true conformal slopes are unresolved. The tolerance
control changes inner and outer metal radii in opposite directions by 2 nm.
The longitudinal diagnostic is the thin-layer hard-wall limit with
$\beta=1.5\times10^6$ m/s. It adds
$(1/\epsilon_b-1/\epsilon)/(\Delta r\,q_L)$ to the normal radial inverse
permittivity in interface cells with
$q_L^2=[\xi(\xi+\gamma)+\omega_D^2/\epsilon_b]/\beta^2$
and bound-electron dielectric $\epsilon_b$. This is a planar local
approximation to the nonlocal boundary layer. It omits longitudinal
transport between curved surfaces, axial faces and edges. Its small
change lies within grid uncertainty. Optical coefficients are held fixed
across temperature. No experimental material validation is implied.

## Conditional strength versus length bound

The [plate with a hole](https://arxiv.org/abs/hep-th/0506136) calculation
treats a scalar with reflecting boundary conditions. The
[Fewster–Olum–Pfenning result](https://arxiv.org/abs/gr-qc/0609007)
uses a minimally coupled scalar, a suitable flat tube and causal conditions,
with regularity or uniformity assumptions. [Sopova and Ford](https://arxiv.org/abs/quant-ph/0504143)
compute electromagnetic stress for planar dielectric half-spaces, including
temperature. None of those results by itself proves an ANEC statement
for these finite dispersive conductors. The argument below uses the
timelike sampling idea of [Fewster and Roman](https://arxiv.org/abs/gr-qc/0209036)
and the spin-one positivity framework of [Fewster and Pfenning](https://arxiv.org/abs/gr-qc/0303106).
It is a conditional calculation for this project, pending independent review.

Assume a static state and a straight, empty, flat tube of radius $d$
extending past the sampled segment. In every sampling diamond assume
a positive field-strength two-point function with the free Maxwell
commutator, the Minkowski vacuum short-distance singularity and smooth
subtracted pullback. These are substantive local quantum-field hypotheses
on the environment. Fitting a macroscopic dielectric does not establish
them. Use length units for proper time and set $\hbar=c=1$ temporarily.

In the rest frame of a timelike sampler with four-velocity $u$, the
null contraction is a sum of two transverse field squares times
$(k\cdot u)^2$. For instance along $+z$ the squares are
$(E_x-B_y)^2+(E_y+B_x)^2$. The rest-frame vacuum spectral density of the
sum is $2\omega^3/(3\pi^2)$, from two transverse polarizations with
vacuum energy spectrum $\omega^3/(2\pi^2)$ and isotropic pressure $u_b/3$.
For real smooth compactly supported $g$, the subtracted two-point
pullback is symmetric by the commutator hypothesis. Fourier inversion
on the diagonal therefore doubles its positive-frequency half. Drop
the nonnegative state quadratic form on $g(\tau)e^{i\alpha\tau}$,
retaining the vacuum subtraction. With
$\hat g(\omega)=\int e^{i\omega\tau}g(\tau)d\tau$ this gives

$$
 \int g^2 N\,d\tau \ \ge\
 -\frac{2(k\cdot u)^2}{3\pi^3}
 \int_0^\infty d\alpha\int_0^\infty d\omega\,\omega^3
 |\hat g(\omega+\alpha)|^2
 =-\frac{(k\cdot u)^2}{6\pi^2}\int |g''|^2 d\tau .
$$

For a sampler traversing lab length $\ell$ in proper duration $s<2d$,
the boosted diamond has transverse radius at most $s/2$.
$(k\cdot u)^2=s^2/(\sqrt{\ell^2+s^2}+\ell)^2$. Stationarity replaces the
timelike samples by the spatial profile. Take $g=\sin^2(\pi\tau/s)$ on
$[0,s]$, extended by zero, by smooth approximation in $H^2_0$.
Its second-derivative norm squared divided by its norm squared is
$16\pi^4/(3s^4)$. Let $s$ increase to $2d$ and restore units. For an
everywhere negative interval with $N\le-A<0$,

$$
 A \ \le\ \frac{8\pi^2\hbar c}
 {9(2d)^2(\sqrt{\ell^2+(2d)^2}+\ell)^2}.
$$

The same bound applies to the magnitude of a negative normalized
sine-fourth weighted average. It does not bound the minimum point
over a fixed length. At large $\ell/d$ it falls as
$\pi^2\hbar c/(18d^2\ell^2)$. At 40 nm clearance and 118.23 nm
length the bound is about 636 J/m³, very loose compared with the
simulated stresses. With a uniform infinite tube and integrable static
profile, center the weight at the origin and multiply back by its
spatial integral $3\ell/8$. The lower bound tends to zero, while
dominated convergence gives the complete integral. This conditional
argument implies nonnegativity in that class. It does not carry over to
a thermal background-subtracted state difference, time-dependent fields,
arbitrary materials without the local hypotheses or a curved wormhole.

## Weak gravity

For the isolated annular solid, integrate $dm=2\pi\rho r\,dr\,dz$ with
$\rho=2700$ kg/m³. The field at the origin is
$g_z=2\pi G\rho \int z[(a^2+z^2)^{-1/2}-(b^2+z^2)^{-1/2}]dz$
for inner and outer radii $a,b$. The axial gradient replaces each
$z/(a^2+z^2)^{1/2}$ by $(a^2-2z^2)/(a^2+z^2)^{5/2}$.
These are Newtonian mass terms. At an empty point Einstein's equation
gives the local source $R_{\mu\nu}k^\mu k^\nu=8\pi G N/c^4$.
Negative null convergence contributes to defocusing. The vacuum active
source in linearized static gravity is $(u+\sum_i T_{ii})/c^2=2u/c^2$
for trace-free vacuum stress. Neither sign alone specifies the net force.
A conserved full source requires the stresses that sustain the structure,
the response inside matter, exterior fields and support masses. No
support or elastic model was specified. No complete gravitational field
or negative total active mass follows from the selected vacuum samples.
