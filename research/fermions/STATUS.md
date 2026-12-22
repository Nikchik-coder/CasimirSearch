# Charged fermions in magnetic fields

Pilot from 9df27dd. See the [run ledger](../../STATUS.md) for execution,
evidence and next steps and the [commands](../../scripts/campaigns/fermions/README.md)
for replay. The main distinction is between a spatial identification
of the Dirac field and a magnetic field that happens to close on itself.

## References and scope

* [Maldacena, Milekhin and Popov, section 5](https://arxiv.org/pdf/1807.04726#page=14)
  use flux-supported modes and a choice of spin structure and Wilson line.
  We recover the flat cylinder term $-q\pi/(6L)$ for $q$ massless modes.
  Their throat energy also contains an anomaly term and depends on
  redshift and field-line lengths. We have no gravitational solution.
* [Sitenko, Eqs. 92–96, 100 and 105](https://arxiv.org/pdf/1411.2460#page=23)
  provides the antiperiodic checks below. A transmitting identification
  can carry current across the seam. A pair of reflecting plates
  would require a different self-adjoint extension. The infinite-volume
  magnetic effective action cancels in our subtraction.
* [Weigel, sections 4–6 and Eq. 15](https://arxiv.org/pdf/hep-th/0601195#page=5)
  motivates the neutral return-flux benchmark. We reproduce the
  on-shell quadratic term using Gaussian profiles and change the
  diffuse return profile. The full phase-shift determinant remains open.
* [Frank and Loss](https://arxiv.org/abs/2012.13646) give necessary
  conditions for normalizable magnetic zero modes. A projected 1D mode
  spectrum should first be justified for any finite apparatus.

These are controls. The additional test here compares the quantum and
Maxwell parts of the **volume-averaged** longitudinal null stress of
structured fields under the same flux-preserving strain. No priority
claim or general theorem for local stress follows.

## One compact direction

Take $\hbar=c=k_B=1$, a free four-component Dirac field, zero chemical
potential, $B$ parallel to $z$ and $\psi(z+L)=e^{2\pi i a}\psi(z)$.
Put $b=|eB|L^2$, $M=mL$, $\tau=TL$. Landau levels have dimensionless
transverse masses $u_n=\sqrt{M^2+2nb}$, spin multiplicities
$d_n=2-\delta_{n0}$ and orbital degeneracy $|eB|A/(2\pi)$.
Subtract the infinite line with the same field and temperature.
Define $W(y,a)=2\sum_{j\ge1}\cos(2\pi ja)e^{-j^2/(4y^2)}$, with
$W(0,a)=0$. Applying Poisson summation in space and imaginary time
to the negative filled-sea energy gives the excess free energy density
in units $\hbar c/L^4$,

$$
f=\int_0^\infty \frac{ds}{8\pi^2s^3}\,
 e^{-M^2s}\,bs\coth(bs)\,W(\sqrt s,a)
 [1+W(\tau\sqrt s,1/2)].
$$

The magnetic factor comes from $bs\sum_n d_n e^{-2nbs}$.
For the thermal line alone replace the product of winding factors by
$W(\tau\sqrt s,1/2)$. Add this back to compare with the cold
infinite line at fixed field. The energy and diagonal stresses follow
from entropy, longitudinal strain at fixed area and lateral strain
at fixed flux. The off-diagonal stresses vanish in this equilibrium,
charge-symmetric determinant (no chemical potential).

$$
\rho=f-\tau f_\tau,\quad p_t=-f+b f_b,\quad
p_z=\rho-2p_t-Mf_M,\quad N_z=\rho+p_z.
$$

At zero temperature the independent direct sum is

$$
f=\frac{b}{\pi^2}\sum_{n=0}^\infty\sum_{j=1}^\infty
d_n\cos(2\pi ja)\frac{u_n K_1(ju_n)}j ,
\qquad n=0,1,\ldots
$$

The zero-gap term is $b(a^2-a+1/6)$. At $a=1/2$ and $M=0$ the
zero-field limit gives $p_z=-7\pi^2/60$. For $b\gg1$,
$\rho=p_z\simeq-b/12$ and $p_t\simeq0$. The lowest-level twist
changes sign at $a=(1-1/\sqrt3)/2$. For $M\gg1$ the first winding
scales as $b\sqrt{M}\exp(-M)$ at fixed strong-field dominance.
Polynomial growth in field cannot restore a macroscopic electron
effect. Unbounded exponential growth in field formally can, at the
cost of still faster growth in classical energy and breakdown of
the fixed-background approximation.

Numerical checks use winding images through six, switching at
$y=0.35$ to $1+W=2\sqrt\pi y\sum_{j=-4}^4 e^{-4\pi^2 y^2(j+a)^2}$
up to omitted tails. The log quadrature spans $[-33,74)$ at
steps 0.10 and 0.05. Compare absolute differences in the sweep,
including near zero. The Bessel check uses $ju_n\le45$ in its
listed cases plus the analytic massless level. Vanishing values at
large mass or temperature can be underflow. Cancellation between
the bath and compact terms can also lose all significant digits.
These are deterministic checks, without statistical error bars.

The SI table uses $b=eBL^2/\hbar$, $M=mcL/\hbar$,
$\tau=k_BT L/(\hbar c)$ and a bookkeeping area for 1000 nominal
flux modes. It has no side walls. Both signs scale linearly with
sample area at fixed field. Uniform values are also local minima.
The negative length and line integral cover one compact turn only.
A negative constant has compensation ratio zero on that turn,
which says nothing about a complete achronal ray in Minkowski space.
The field has $\rho_B=p_{t,B}=-p_{z,B}=B^2/(2\mu_0)$.
Field energy divided by $c^2$ is a mass equivalent only. Apparatus
energy, support stresses and net active mass are unknown.

## Open space and return flux

At zero temperature a straight static $B_z(x,y)$ preserves boosts
along $z$. A boost-invariant vacuum and subtraction force
$T_{zz}=-T_{00}$ pointwise, even for lateral structure. For the
tube control use
$B_z=B_0[e^{-r^2/w^2}-R^{-2}e^{-r^2/(Rw)^2}]$.
The two fluxes cancel. Parseval gives the classical energy per length
$\pi B_0^2w^2(1+R^{-2}-4/(1+R^2))/(4\mu_0)$.
For the electron vacuum replace the classical spectral weight by
$-\Pi(s)$ at order $B^2$, with $s=|\mathbf k|^2\bar\lambda_e^2$,

$$
\Pi(s)=\frac{2\alpha}{\pi}\int_0^1 x(1-x)
\log[1+s x(1-x)]\,dx .
$$

This is the on-shell subtraction $\Pi(0)=0$. The Gaussian integral
runs through $kw=8$ with 128 and 256 Gauss nodes in both variables.
The return correction vanishes as $R$ grows. The omitted higher
field powers can become important relative to a very small
gradient contribution at large width.

### Test in three dimensions

The [field generator](../../src/casimir_search/fermions/flat.py)
takes spectral curls of Gaussian potentials. A straight tube,
azimuthal torus, two-peak bottle, coupled lateral pair, rotating
transverse potential, axial chain and localized core with end
returns all have zero net flux. The **background** repeats every
12 or 16 source widths. The loop kernel uses continuous fermion
momenta. Compare Fourier indices through 16 and 24 at fixed period.
Each cell has the same 1 T RMS amplitude. The source current scale
is $\sqrt{\langle|\nabla\times B|^2\rangle}/\mu_0$ before vacuum
backreaction. At larger periods cells occupy a smaller fraction of
the box, hence compare dimensionless ratios to track isolation.

Stretch $z$ by $h$ at fixed gauge one-form in material coordinates.
Then $B_\perp\to B_\perp/h$, $k_z\to k_z/h$, $V\to hV$.
For spectral energy weight $R(s)$, differentiating
$E=V\sum_{\mathbf k}|B_{\mathbf k}|^2R(s)/(2\mu_0)$ gives

$$
\overline N_z=\frac{E-\partial_{\log h} E}{V}
=\frac1{\mu_0}\sum_{\mathbf k}
\left[|B_{\perp}|^2R(s)+|B|^2s_zR'(s)\right],
\qquad s_z=k_z^2\bar\lambda_e^2.
$$

The derivative is evaluated at $h=1$. The Maxwell term uses $R=1$
and the sea uses $R=-\Pi$. A separate finite-difference test
checks the sign. Since $\mathbf k\cdot B=0$,
$|B|^2s_z\le |B_\perp|^2s$. Thus the combined **cell average**
is nonnegative whenever $\Pi+s\Pi'\le1$ on the retained spectrum.
A sufficient bound is $\alpha[\log(1+s/4)+1]/(3\pi)\le1$.
This explains the compensation by Maxwell stress in the weak-field
calculation without assuming an electromagnetic cavity bound.
It gives no sign for a local value or individual ray. In particular
the negative sea term here is integrated over the cell and cannot
be assigned a negative length, ray compensation ratio or local
minimum. A finite emitter, supporting matter and source work are
outside the model.

A closed magnetic line in ordinary space has a single-valued
Cartesian spinor with a gauge Wilson phase. A projected spinning
frame can acquire an additional holonomy. For example a spinor
following a planar tangent transforms by $e^{-i\phi\sigma_z/2}$
and changes sign after one revolution. In that rotating frame an
adiabatic amplitude must compensate this sign along with any
gauge phase. This supplies neither an isolated one-dimensional
eigenmode nor its spectral weight. Nonadiabatic mixing, transverse
transport and continuum scattering must be resolved. Magnetic
bottles in open space also require scattering conditions.

Next compute the local stress with a metric insertion at nonzero
momentum, audit the Ward identity with source forces and check
the volume integral against the strain result. Resolve the 3D
Dirac spectrum and leakage before optimizing a toroidal guide.
A sea contribution alone does not justify a device search.
