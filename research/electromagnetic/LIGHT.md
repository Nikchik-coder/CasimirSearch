# Can a light signal get through sooner?

[Results](../../results/electromagnetic/light-01/README.md) · [Interactive comparison](../../results/electromagnetic/light-01/report.html) · [Replay](../../scripts/campaigns/electromagnetic/README.md#light-propagation)

## Three different clocks

A **phase time** expresses the displacement of successive wave crests
as an equivalent time. A **peak time** locates the maximum of a
particular pulse envelope after diffraction and interference. A
**signal front** asks when altering the source can first affect a
receiver. The last question requires a causal response. A band-limited
pulse does not have a sharp onset. For an experimental example of the
distinction see [Stenner, Gauthier and Neifeld](https://www.nature.com/articles/nature02016).

We study the first two in separate models. The front calculation
uses support of the retarded field and an exact waveguide control.
All assume flat spacetime. The reference is the same separation in
vacuum. The calculations omit gravitational backreaction and the
rest energy of the device.

## 1. Leading QED correction to an axial probe

The [Scharnhorst calculation for oblique incidence](https://arxiv.org/abs/quant-ph/0010055)
uses soft photons and an effective action. The Dec 2026 preprint by
[Robert Bennett, Eqs. 16–24](https://arxiv.org/pdf/2612.24528#page=2)
gives the local formulation for arbitrary field correlators and
nonideal walls. That work limits its prediction to low frequencies.
We use its constitutive law with the tunneling geometry and check the
coefficient against the plate formula.

Use a weak probe in the vacuum away from the surfaces, with wavelength
short compared with the relevant spatial variation scale, and photon
energy well below $m_e c^2$. Define $E_{ij}$ and $B_{ij}$ as the
renormalized field covariances multiplied by $\epsilon_0$ and $1/\mu_0$
respectively. This places them in J/m³. Assume reciprocal static
equilibrium and vanishing symmetrized electric–magnetic cross terms.
Write $\lambda_e=\hbar/(m_e c)$ for the reduced Compton wavelength,
$g=2\alpha^2\lambda_e^4/(45\hbar c)$ and $J$ for a right-angle rotation
in the transverse plane. Linearizing the Euler–Heisenberg interaction
around the background, the scalar trace terms of the electric and
magnetic response cancel in the refractive index. The two polarization
shifts are eigenvalues of

$$
 g[4E_\perp+7B_\perp+J^T(4B_\perp+7E_\perp)J].
$$

Taking half the trace gives the [implemented relation](../../src/casimir_search/em/optics.py)

$$
 \overline{\delta n}=K\,N,\qquad
 N=T_{00}+T_{zz}=\mathrm{tr}(E_\perp+B_\perp),\qquad
 K=\frac{11\alpha^2\lambda_e^4}{45\hbar c}
 =9.1554525\times10^{-30}\ {\rm m^3/J}.
$$

On a rotationally symmetric axis the two eigenvalues coincide. For
helical cases only the polarization average is inferred. No
polarization-specific speed limit follows for a general anisotropic
path. For ideal parallel plates separated by $a$ the normal projection
$N=-\pi^2\hbar c/(180a^4)$ gives
$\delta n=-11\pi^2\alpha^2(\lambda_e/a)^4/8100$.
The tangential result is zero. At 40, 100 and 1000 nm the normal
shifts are −6.200×10⁻²⁷, −1.587×10⁻²⁸ and −1.587×10⁻³².

For an unperturbed straight ray, to first order,

$$
 \frac{\delta v_{\rm phase}}c=-K N,\qquad
 \delta\phi=\frac{\omega K}{c}\int N dz,\qquad
 \Delta t_\phi=\frac{\delta\phi}{\omega}
 =\frac Kc(I_+-I_-).
$$

Each nJ/m² gives $3.0539302\times10^{-47}$ s. Retain the small
correction itself in floating point. Adding it to unity or to the
vacuum flight time first erases it. The derivative of this phase
with respect to frequency has the same value in the leading
nondispersive approximation. It excludes classical waveguide
dispersion, higher derivative corrections and any material path of
the probe. The ratio of delays to advances is exactly the stress
compensation ratio in this approximation. Thus the archived ray
analysis reuses the stress data and cannot independently establish
their correctness.

We integrate a shape-preserving cubic interpolant. The greatest
advance occurs at the greatest ordered drop in its primitive, found
by scanning endpoints and zeros. A fixed length $w$ has stationary
windows where $N(z+w)=N(z)$. Solve each piecewise cubic on the
combined knot grid and include both ends. The sum of clipped negative
contributions can greatly exceed the gain attainable on a single
path. At finite temperature restore $4u_{\rm bb}/3$ for physical
finite segments. Complete thermal entries are differences from the
empty thermal bath. There is no finite physical integral with that
uniform positive background restored over an infinite line.

### A conditional length-independent ceiling

Here is a further consequence of the [static tube sampling inequality](TUNNELS.md#a-conditional-maxwell-bound).
It applies to **any selected interval**, including ones with many
sign changes. It assumes all the local positivity, commutator,
regularity and stationarity hypotheses there. In addition require
the [passive ball comparison](ENCLOSURES.md) for a reciprocal,
nonmagnetic dielectric with nonnegative imaginary-frequency electric
susceptibility or its ideal conductor limit at zero temperature.
At distance at least $d$ from material the electric response contributes
nonnegatively and the magnetic cost in an axial projection is bounded
by the PEC ball. Isotropy at the ball center converts its magnetic
energy-density coefficient to a transverse variance with factor $4/3$.
Round 0.11866279 outward to 0.119. The underlying quadrature and field
hypotheses remain conditional.

Use dimensionless distance in units of $d$ and stress in units of
$\hbar c/d^4$. The inputs are $N\ge-M$, $M=4(0.119)/3$, and the
weaker version of the sampling inequality for a clamped function
supported on width $W$,

$$
 \int g^2 N\,dx\ \ge\ -\frac{W^2}{96\pi^2}\int |g''|^2 dx .
$$

Cover the chosen interval by consecutive transition segments of widths
$h,2h,\ldots,2^{n-1}h,2^{n-1}h,\ldots,2h,h$.
At each internal junction make a compact bump rising on its left
segment as $\sin\theta(t)$ and falling on the right as
$\cos\theta(t)$, where $t$ runs from zero to one on each segment and
$\theta=\pi(3t^2-2t^3)/2$. Value and first derivative match. The
squared bumps sum to one except on the end segments. There their total
missing weight integrates to $h$, costing at most $Mh$.

The squared second derivative integrates to
$J_0=(3\pi^2+81\pi^4/630)/2$ on either unit transition, using
reflection and $\theta''{}^2+\theta'{}^4$ for the sum. A bump over
widths $u,v$ costs at most
$J_0(u+v)^2(u^{-3}+v^{-3})/(96\pi^2)$.
The geometric sum including the equal central widths therefore gives

$$
 -\int N dx\le Mh+\frac{J_0}{96\pi^2 h}
       (40.5-32.5\,2^{1-n}).
$$

For lengths at least 2.75 choose the largest $n$ making
$h=L/[2(2^n-1)]\ge1.375$. Successive denominators differ by at most
a factor of three, so $h<4.125$. Dropping the negative correction
inside parentheses gives a convex function of $h$ below 0.874 at
both extremes. For shorter lengths $ML$ suffices. Rounding up further,

$$
 \boxed{\max(0,-\Delta t_\phi) \ \le\
  0.88 K\hbar/d^3\ \simeq\ 1.33\times10^{-41}\ {\rm s}
  \quad(d=40\,{\rm nm}) .}
$$

The [code](../../src/casimir_search/em/optics.py) also minimizes over
several partitions for a given length. The tests independently check
the curvature norm, the finite geometric sum and the numerical envelope.
This argues against stacking unbounded **phase** advances at fixed
clearance within those assumptions. It is a conditional calculation
at leading order, with no claim of an optimal constant or a theorem
for full interacting QED.

## 2. A beam and an independent classical pulse test

The transverse sensitivity study solves the imaginary-frequency
Maxwell problem on radial grids using angular harmonics 0–5 and 0–9.
It contracts both transverse polarization eigenvalues and checks their
mean against the trace. Average with the normalized intensity of a
Gaussian beam over radii 0–30 nm, $w(z)=w_0\sqrt{1+(z/z_R)^2}$,
$z_R=\pi w_0^2/\lambda$, at $\lambda=0.2$ nm. This corresponds to
about 6.2 keV, 1.21% of the electron rest energy. The axial direction
is held fixed. This is a paraxial sensitivity estimate. It omits
polarization evolution, reflection and ray bending. An ideal reflector
at all frequencies is a mathematical control. Heating, roughness,
microscopic response and fabricability have not been established.

Separately, the [pulse solver](../../src/casimir_search/em/pulse.py)
uses the outgoing free dyadic and real-frequency electric surface
currents for a classical PEC. It contains no Euler–Heisenberg shift.
Use length unit 100 nm, frequency $q=100\,{\rm nm}\,\omega/c$ and
$k=-iq$ with time dependence $e^{-i\omega t}$. The axial transverse
vacuum kernel is $D=e^{-kr}(1+kr+k^2r^2)/(4\pi r^3)$. For the
meridian current matrix $A=V+k^2G$ and transverse source vectors
$a_s,a_d$ compute the transfer $1-a_d^T A^{-1}a_s/D$. The transpose
expresses reciprocity. Sources and receivers are 60 nm outside the
two mouths. Weight the original dipole spectrum by
$\exp[-(q-6)^2/(2\times0.6^2)]$ and Fourier synthesize both signals
including the frequency-dependent free kernel. Compare maxima of the
squared analytic envelopes. Each spectrum is finite, and the peak
depends on source shape and detection. Residual and reciprocity
checks do not rule out mesh errors or poorly resolved resonances.
This ordinary optical calculation operates at about 105 nm carrier
wavelength. Adding the short-ray QED estimate to it would mix two
different optical regimes.

## 3. Signal causality

The causal question is whether changing the source at time zero can
alter a detector at distance $D$ before $D/c$. With local relativistic
microcausality the retarded response is proportional to a commutator
that vanishes for spacelike separation. For causal classical Maxwell
evolution, every additional path that touches a wall with axial
clearance $d$ has length at least $\sqrt{D^2+4d^2}$ by the triangle
inequality after reflecting one endpoint about the tangent plane at
the closest transverse radius. Equivalently minimize the sum of
distances to a point at radius $d$ over its axial coordinate. This
additional delay applies to classical wall scattering. It does not
describe when a pre-existing quantum state first influenced a probe.

An exact control uses the [lowest circular TE mode](https://galileoandeinstein.phys.virginia.edu/Elec_Mag/16_7420/waveguides.pdf#page=38).
Write $a=D/c$ and $b=c j'_{1,1}/d$. Laplace transformation of its
one-dimensional wave equation with cutoff gives
$H(s)=\exp[-a\sqrt{s^2+b^2}]$. The inverse is

$$
 h(t)=\delta(t-a)-\Theta(t-a)\,
 \frac{ab\,J_1(b\sqrt{t^2-a^2})}{\sqrt{t^2-a^2}} .
$$

The response is exactly zero before the vacuum front, with a delayed
tail. Direct Laplace integration at three positive frequencies checks
this expression. The leading low-energy QED model alone has no authority
over the infinite-frequency limit. [Ben-Menahem's two-loop causal
analysis](https://www.sciencedirect.com/science/article/abs/pii/037026939091167A)
finds a luminal front between plates. [Liberati, Sonego and Visser](https://arxiv.org/abs/gr-qc/0107091)
analyze the causal consequences of a proposed modified cone. Neither
is a calculation of the full frequency-dependent retarded QED kernel
for these curved walls. We find no mechanism to transmit information
outside the vacuum light cone.
