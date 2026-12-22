# Why positive stress returns along a clear ray

[Measurements](../../results/electromagnetic/tunnels-01/README.md) ·
[Trajectory explorer](../../results/electromagnetic/tunnels-01/report.html) ·
[Run instructions](../../scripts/campaigns/electromagnetic/README.md#smooth-tunnels)

## Scope and normalization

Use the static expectation $N=T_{\mu\nu}k^\mu k^\nu$ for $k=(1,0,0,1)$
with $x^0=ct$. In a reciprocal static system with no mean flux,
$N=T_{00}+T_{zz}$. It is a transverse field variance after subtraction.
Its SI unit is J/m³. Multiplying by nm gives nJ/m². Throughout, $d=40$
nm is the radius of a clear straight cylinder, $L$ the axial length of
a finite device or the pitch of a periodic one, and $w$ the length of
one connected negative interval. In the repeated finite runs $L$ is the
whole device and $P=125$ nm is one pitch.

On the specified domain integrate the positive part of $N$ and the
positive part of $-N$ separately. Write these as $I_+,I_-$ and
$C=I_+/I_-$. A period has no entrances. A positive signed integral per
period repeated indefinitely gives a divergent positive integral along
the full ray. Open devices include the exterior. At nonzero temperature
the finite scattering integral uses an empty bath as reference. Restoring
the uniform bath adds $4u_{\rm bb}/3$ everywhere, giving an infinite
positive integral on an infinite ray. Neither $I_-$ nor a local NEC
violation measures the energy of the conducting device.

## Straight guide and a boundary perturbation

The zero-temperature vacuum of an infinite static perfectly conducting
cylinder (PEC) is invariant under longitudinal boosts. In the $(t,z)$
plane the stress is proportional to the Minkowski metric. Therefore
$N=0$ at every interior point, for any radius. This agrees with the
[Minkowski limit following Eq. 4.21](https://arxiv.org/pdf/1604.06244#page=12).
The mixed axial stress equals the mixed time component, so lowering
both indices gives opposite signs. The numerical straight-cylinder
integrand on the axis is proportional to $(p^2-k^2)$ times a radial
function of $\sqrt{k^2+p^2}$ and vanishes on angular integration.
Here and below $k$ inside frequency integrals denotes positive imaginary
wavenumber. Openings, matter at rest and a thermal state break the boost
argument.

For a mean radius $R$, work in units of $R$ with wall
$r=1+h(z)$, $h=\epsilon\cos Qz$, $Q=2\pi R/P$ and
$R=d/(1-\epsilon)$. Restore stress with $\hbar c/R^4$.
An on-axis transverse source excites only $|m|=1$ in a rotationally
invariant guide. For a harmonic $\exp(ipz)$ and $q^2=k^2+p^2$, put
$E_z=E(r)\cos\phi$ and $(\nabla\times E)_z/k=H(r)\sin\phi$. Maxwell
reconstruction gives

$$
 E_r=\frac{-ip E'-kH/r}{q^2}\cos\phi,\qquad
 E_\phi=\frac{ip E/r+kH'}{q^2}\sin\phi .
$$

Each longitudinal amplitude obeys the modified Bessel equation of order
one. The two incident columns have amplitudes
$q K_1(qr)/(2\pi)$ times $(ip,-k)$ for $E$ and $(k,-ip)$ for $H$.
Add regular $I_1$ waves. At the straight wall $E=H'=0$ and the
Wronskian gives $E'=-q(ip,-k)/(2\pi I_1(q))$ and
$H=(k,-ip)/(2\pi I'_1(q))$. The actual PEC conditions are
$E_z+h'E_r=E_\phi=0$ at $r=1+h$. For the first correction at the
unit circle the two boundary data are $-hE'_z-h'E_r$ and
$-hE'_\phi$. Omitting the slope term changes the response.

Define $G(q)=1/I'_1(q)$, $A(q)=(q/I_1(q)-G(q))/q^2$,
$s=p+Q$, $(g,a)=(G,A)(q)$ and $(j,b)=(G,A)(\sqrt{k^2+s^2})$.
Substitution of the regular sideband with momentum $s$ into the
transverse electric minus magnetic reaction gives the linear response

$$
 F(Q)=\int_0^\infty dk\int_{-\infty}^{\infty}\frac{dp}{4\pi^3}
 \left[(k^2-s^2)gb+(k^2-p^2)aj+
 (k^4-p^2s^2)ab+(ps-k^2)gj\right].
$$

This formula is implemented in [guide_modes.py](../../src/casimir_search/em/guide_modes.py).
It is even by momentum reflection, and $F(0)=0$ by angular integration.
The small-argument Bessel series remove the apparent singularity in
$A$ and the large-argument exponential controls the first derivatives
under the integral, including the second derivative in $Q$. Thus the
leading allowed power is quadratic. Numerically
$F(Q)=-\beta Q^2+O(Q^4)$ with $\beta\simeq0.0284562$.
The weak wave gives $N R^4/(\hbar c)=\epsilon F(Q)\cos Qz+O(\epsilon^2)$.
The crest and throat have opposite signs at first order. For a general
weak perturbation superpose its Fourier modes. Rotation of a circular
background leaves the on-axis contraction invariant, so a purely
azimuthally nonconstant, zero-angular-mean perturbation first contributes
at second or higher order. End effects and changes of mean radius must
be controlled when comparing helical shapes.

### Two checks and the origin of the excess

1. Solve the coupled PEC conditions at $2M+1$ phases using regular waves
   with momenta $p+jQ$, $-M\le j\le M$, for each incident momentum.
   Normalize the columns before solving. Integrate over polar momentum
   and frequency. The harmonic coefficients give the full nonlinear
   profile within this truncation. This is a small-ripple Rayleigh
   representation. No convergence assertion for arbitrary profiles is
   needed.
2. [ripple.py](../../src/casimir_search/em/ripple.py) separately extends
   the straight-wall traces to second order using Cartesian quadrature.
   With subscripts denoting perturbation order, the second axial datum
   is $-hE'_{z1}-h'E_{r1}-h^2E''_{z0}/2-hh'E'_{r0}$. The second
   azimuthal datum is $-hE'_{\phi1}-h^2E''_{\phi0}/2$. Successive
   shifts by $\pm Q$ give zero and double frequency. The solvers
   share Maxwell normalization, Bessel library and geometry.

For a slowly varying dimensional radius $r(z)$, assume a **local**
derivative expansion away from entrances. Reflection and scaling allow

$$
 N=\hbar c\left[\beta\frac{r''}{r^3}
             +\gamma\frac{(r')^2}{r^4}\right]+\cdots .
$$

The first variation fixes $\beta$. For the cosine, dividing the second
order mean and double harmonic by $Q^2$ gives $(3\beta+\gamma)/2$
and $(3\beta-\gamma)/2$ in the long-wave limit. In
[the expansion check](../../results/electromagnetic/tunnels-01/expansion.csv)
both approach 0.042684. At $Q=1/256$ the two quadratures give
$\gamma$ estimates $1.40\times10^{-7}$ and $1.21\times10^{-7}$.
The difference decays with $Q$. These data support dropping the slope
square at this order, without proving exact cancellation. Compare the
resulting prediction with the **unfitted**, much larger finite
deformations in [curvature.csv](../../results/electromagnetic/tunnels-01/curvature.csv).
At $L/d=256$ its relative profile error in the middle 80% is 0.47–2.54%
across five shapes. This comparison shares a numerical floor with the
long finite-guide calculation.

The mechanism follows directly by integration by parts,

$$
 \int N\,dz \simeq \hbar c\left\{
 \beta [r'/r^3]_{\rm ends}+
 (3\beta+\gamma)\int (r')^2/r^4\,dz\right\}.
$$

Over one period the boundary term vanishes. The narrower parts have
more weight. The first-order opposite lobes cancel while a **positive
quadratic residual** remains in the computed family. Consequently
$C-1\simeq(3\pi/2)\epsilon$ for a weak, long sinusoid when
$\gamma$ is negligible. At 0.2% this predicts 0.009425 versus 0.009469
at $P/d=256$. The approximation does not include radiation into open
leads or a material susceptibility. At fixed modulation and clearance,
lengthening a single pitch weakens the stress as $P^{-2}$ and the
negative integral as $P^{-1}$. Repeating a fixed pitch instead creates
separate lobes. The open-train data resolve an additional positive
contribution at the two ends roughly independent of repeat count.
## A conditional Maxwell bound

This section strengthens the [earlier bound](PASSAGES.md#conditional-strength-versus-length-bound).
It is a conditional deduction for static profiles. The assumptions are
essential, especially for macroscopic media.

* Use a flat, straight, completely clear tube, stationary state, and
  Minkowski-vacuum subtraction. Require positive type for the
  field-strength two-point function, a well-defined timelike pullback
  with smooth subtracted difference, and the free Maxwell commutator
  on every sampling diamond inside the tube.
* For causal local evolution a signal between two points on one
  sampler cannot visit a wall outside their diamond. This motivates
  the commutator hypothesis for ideal conductors and local causal
  field-plus-matter theories. A dielectric function evaluated at
  imaginary frequency alone cannot establish the required quantum
  state, noise, causality and regularity. Global boundary constraints,
  matter with spatial dispersion and nonstationary states require
  separate checks.

In a timelike sampler's rest frame the two transverse squares for a
unit time-component null vector are $(E_x-B_y)^2+(E_y+B_x)^2$.
For propagation angle $\theta$, the two polarizations sum to
$2\omega^2(1-\cos\theta)^2$ in measure
$d^3p/[(2\pi)^3\,2\omega]$. The angular average $4/3$ gives
$2\omega^3/(3\pi^2)$ per unit frequency. A laboratory-normalized
null vector adds the squared Doppler factor $(k\cdot u)^2$.
This independently recovers the coefficient used previously.
The free commutator makes the two-point difference symmetric. Fourier
inversion along the sampler reduces the diagonal to twice the
positive-frequency half. Positivity drops the state term and leaves
the negative vacuum term, proportional to
$\int_0^\infty \nu^4|\hat g(\nu)|^2\,d\nu/4$.
Parseval then gives the proper-time inequality with coefficient
$(k\cdot u)^2/(6\pi^2)$ multiplying $\|g''\|_2^2$ in natural units.

For a real spatial test function supported on width $W$, move a
timelike observer along it in proper length $s<2d$. The diamond has
transverse radius at most $s/2$. Stationarity supplies the same profile.
Use $dz/d\tau=W/s$ and
$k\cdot u=s/(\sqrt{W^2+s^2}+W)$ in magnitude, and take $s\uparrow2d$.
For $g\in H^2_0$ by smooth approximation,

$$
 \int g^2 N\,dz \ge
 -\frac{\hbar c W^4}
 {6\pi^2(2d)^2(\sqrt{W^2+4d^2}+W)^2}\int |g''|^2\,dz .
$$

Normalize the weight by $\int g^2$. The best constant in this family
comes from the first clamped eigenfunction of the fourth derivative on
the unit interval. Using $x=z/W$ about the midpoint, choose

$$
 g=\frac{\cosh(ax)}{\cosh(a/2)}-
   \frac{\cos(ax)}{\cos(a/2)},\qquad
 \cos(a)\cosh(a)=1,\quad a=4.73004074486\ldots .
$$

It has zero value and slope at the ends. Direct quadrature and the
eigenvalue both give the normalized curvature cost $a^4=500.563902$
on the unit interval. This lowers the previous sine-squared sampling
cost by 3.65%. Hence the magnitude of a negative weighted mean, or any
**uniform** floor $-N\ge A$ throughout the interval, satisfies

$$
 A\le \frac{\hbar c\,a^4}{6\pi^2(2d)^2(\sqrt{W^2+4d^2}+W)^2}
 \sim \frac{\hbar c\,a^4}{96\pi^2 d^2 W^2}.
$$

The result allows faster decay, sharp isolated minima and ordinary
unweighted averages dominated by edges. It does not impose equality
of exponents. For an absolutely integrable static profile scale a
centered weight with unit peak to arbitrarily large $W$. The integrated
lower bound is $-O(1/W)$ and dominated convergence yields
$\int_{\mathbb R}N\,dz\ge0$. This gives a route to electromagnetic
ANEC under the stated local hypotheses. The small numerical ratios in
[bounds.csv](../../results/electromagnetic/tunnels-01/bounds.csv)
check consistency only. All 135 selected zero-temperature intervals
with $I_-$ in the main lobe at least 0.1 nJ/m² were below 3.4% of
the bound, including controls that can be affected by mesh bias.

### What can be said about distance

Choose $g=1$ throughout a negative core of length $w$, decreasing to
zero on both shoulders of width $\Delta$ using $1-3t^2+2t^3$ for
$t$ running from zero to one. Then $W=w+2\Delta$ and
$\int|g''|^2=24/\Delta^3$. Since $0\le g^2\le1$ and the denominator
contains $(\sqrt{W^2+4d^2}+W)^2\ge4W^2$, the **total positive**
amount within the enlarged interval obeys

$$
 I_+(\Delta)\ge I_-(\mathrm{core})
   -\frac{\hbar c\,(w+2\Delta)^2}{4\pi^2d^2\Delta^3}.
$$

This places an upper distance on collecting any fraction below one.
It imposes no positive gap before compensation begins. A continuous
sign change can place positive stress immediately next to the negative
interval. A positive band between every pair of lobes does not follow
from the integrated inequality.

For a separate **lower** distance, restrict to zero-temperature static
reciprocal nonmagnetic electric media with positive susceptibility on
the imaginary axis or their PEC limit. The [ball comparison](ENCLOSURES.md)
bounds the positive transverse electric variance by that of a PEC
ball of radius $d$, while the magnetic contribution is nonpositive.
Isotropy at the center gives $N\le N_{\max}=4(0.08055503)\hbar c/(3d^4)$.
Thus two shoulders must span at least
$\Delta\ge f I_-(\mathrm{core})/(2N_{\max})$ each in the symmetric
padding convention to collect fraction $f$. This bounds the required
support, even when the first positive point is arbitrarily close.
For the 105.32 nm bare Al surface result, the resulting half-repayment
bounds range from 0.0063 nm to 120 µm. They are far too loose for
device design. The observed **full** repayment padding is 30.0 nm.
Use the [implementation](../../src/casimir_search/em/tube_bounds.py)
for other fractions.

## Literature and open questions

The targeted review covered static and corrugated cylinders, Casimir
waveguides, boundary ANEC and sampling inequalities. The
[Fewster–Olum–Pfenning tube argument](https://arxiv.org/abs/gr-qc/0609007)
treats a minimally coupled scalar. [Fewster and Roman](https://arxiv.org/abs/gr-qc/0209036)
distinguish null-line sampling from null contractions sampled on timelike
curves. [Fewster and Pfenning](https://arxiv.org/abs/gr-qc/0303106)
develop spin-one quantum energy inequalities. The conditional calculation
above combines these ideas using the two transverse Maxwell squares.
[Ford and Roman](https://arxiv.org/abs/gr-qc/9901074) discuss temporal
compensation and [Fewster and Teo](https://arxiv.org/abs/gr-qc/9908073)
express related restrictions through eigenvalues. Those results do
not directly supply a repayment length for this spatial profile.

Nearby observables include [dielectric planar stress with temperature](https://arxiv.org/abs/quant-ph/0504143),
[forces for elliptic cylinders](https://arxiv.org/abs/1303.6354) and
[torque for corrugated scalar cylinders](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.78.065019).
I found no direct match for the combination of the interior EM
null-response coefficient, positive excess per period and separate
open-end accounting. Priority is unestablished. The most useful next
checks are a direct integral proof of the sign of $\beta$ and the
cancellation of $\gamma$, together with a boundary-conforming
independent solver for the mouths.

### Three distinct research directions

| Direction | Next discriminating calculation |
| --- | --- |
| Electromagnetic Casimir | Independently resolve the entrance contribution at fixed pitch. Check the causal state hypotheses in a microscopic dispersive model. |
| QCD Casimir | Start with the [SU(3) lattice mirror setup](https://arxiv.org/abs/2302.00376). Measure the renormalized local stress tensor, take continuum and volume limits and include support stresses. An interaction energy alone cannot establish a local NEC sign. |
| Magnetically confined fermions | Use [charged massless fermions in magnetic flux](https://arxiv.org/abs/1807.04726) to motivate a separate model. Include edge modes, return flux, external-field stress and the full ray before comparing compensation. |

Only the electromagnetic branch was simulated here. Neither the Maxwell
bound nor the observed cancellation has been shown to hold in all three.
