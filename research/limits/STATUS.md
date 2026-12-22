# Independent limits study

**force-01** starts from 9df27dd. This is a deterministic check of published
force data, effective theory and matched ideal sectors. The
[run instructions](../../scripts/campaigns/limits/README.md) describe the
tables. See [project status](../../STATUS.md) for execution. No new gauge
configurations enter this analysis.

## Which sign can we measure?

Use \(c=\hbar=1\), signature \(+---\), \(k=(1,0,0,1)\). A static reflection
symmetric state with no energy current has \(N_z=\rho+p_z\). For the
Euclidean convention of [Yanagihara et al.](https://arxiv.org/abs/1803.05656),
use \(-T^E_{44}+T^E_{zz}\). A Lorentz scalar piece proportional to the
metric, including the pure trace anomaly, cancels algebraically. The
anomaly still affects \(\rho\), the tension, scale setting and the
dynamics entering the traceless component. At finite flow time the
difference still needs the correct common matching coefficient, vacuum
subtraction and controlled limits. See [Suzuki](https://arxiv.org/abs/1304.0533).

For a static pair at separation \(R\), let \(V\) include the chosen constant
endpoint energy. Conservation away from sources and virtual work give
\(\int d^2x_\perp\, p_z=-V'(R)\) between the charges and zero outside,
assuming transverse falloff. See [Meyer, equations 8–9](https://arxiv.org/pdf/1008.1178#page=4).
Consequently the integrated null moment inferred from the potential is

\[
M=V-RF,\qquad F=V',\qquad M'=-RF'.
\]

Identifying this with a spatial integral requires consistent subtraction
of endpoint contacts in the energy and force Ward identities and no
additional longitudinal contact stress. A constant shift of \(V\)
changes \(M\). A linear shift drops out. Neither a line integral nor the
value of \(N_z\) at the midpoint follows from these moments.

### A test independent of the endpoint constant

[Bachas concavity](https://doi.org/10.1103/PhysRevD.33.2723) applies to
the appropriate reflection-positive static potential. If the measured
force samples lie on a decreasing continuum force curve, then on a mesh
\(R_i\) with \(D_i=F_i-F_{i+1}\) one obtains

\[
\sum_i R_i D_i \ \leq\ M(R_n)-M(R_0)=\int_{R_0}^{R_n}R\,d(-F)
\ \leq\ \sum_i R_{i+1}D_i .
\]

This follows by bounding the coordinate on each interval of a positive
measure. It needs no smooth fit. If also \(V=\sigma R+\mu+O(1/R)\) with
\(R(F-\sigma)\to0\), then \(M-\mu\leq0\). A positive lower endpoint above
even bounds \(\mu-M(R_0)\) from below. This last result depends on the
chosen asymptotic subtraction. The sign is compatible with ordinary
attraction and extends beyond the regime of a specific string model.
It cannot establish accessible negative energy.

We use the four-dimensional [Lüscher–Weisz force data, Table 4](https://arxiv.org/pdf/hep-lat/0207003#page=18)
at three bare couplings. These are interpolated finite-lattice estimates.
The brackets use central values as exact inputs. The largest possible
standard deviation of each linear endpoint given the printed marginal
errors is bounded by \(\sum_i |w_i|s_i\) by Cauchy–Schwarz. This is no
confidence guarantee. The point at \(r_0\) fixes the units. Compare the
three couplings to expose cutoff sensitivity. Numerical force interpolation,
scale errors and continuum extrapolation remain separate systematic issues.
Setting \(r_0=0.5\) fm is an illustrative convention for pure glue.

### Why quantum fluctuations matter

Two massless transverse Dirichlet fields give
\(R\delta E=\pi[\sum_{j\ge1}j e^{-\epsilon j}-1/\epsilon^2]\).
The sum is \(1/[4\sinh^2(\epsilon/2)]\), giving
\(-\pi/12+\pi\epsilon^2/240+O(\epsilon^4)\) after subtraction.
The direct sum truncates beyond \(50/\epsilon\), bounding the omitted
sum by \(51e^{-50}/\epsilon^2\) by integration. A halved cutoff should
reduce the residual about fourfold before floating-point cancellation.

For \(a=\pi/12\), the leading open-string energy after removing \(\mu\)
is \(E=\sigma R-a/R\). Thus

\[
E/R-F=-2a/R^2.
\]

The classical contribution cancels. In the free worldsheet theory each
oscillator's kinetic and gradient terms add with sine and cosine squares,
giving the same **uniform** correction in the bulk. This effective
one-dimensional result has units of energy per length. A square-root
model \(E=\sigma R\sqrt{1-2a/(\sigma R^2)}\) multiplies the difference
by the reciprocal square root. Use the spread as sensitivity to truncation,
never a rigorous error bar. The assumed \(\sqrt{\sigma}=0.44\) GeV is a
reference parameter. See [string spectrum corrections](https://arxiv.org/abs/hep-th/0406205).

A transverse profile with zero integral can reverse the on-axis sign
without changing this moment. Even a negative integral of the actual
renormalized bulk \(N_z\) at a fixed slice would imply negativity
somewhere on that slice, with no specified duration or width.
**Next test** measure \(\int d^2x_\perp(-T_{44}^E+T_{zz}^E)\) directly at
the midpoint at several \(R\), keeping the covariance. Test
\(-\pi/(6R^2)\) only at large separations. Check the force sum rule
independently. Vary the transverse window, Euclidean propagation time,
box size and lattice spacing at fixed physical flow radius. Extrapolate
to zero flow after the continuum limit. Keep source contacts separate.

## What can be said across fields?

### Established constraints

* The Minkowski [relative entropy argument](https://arxiv.org/abs/1605.08072)
  and [causality argument](https://arxiv.org/abs/1610.05308) support ANEC
  for appropriate relativistic, unitary QFTs and states. In their domain,
  with a complete affine null line, the **full** stress tensor and finite
  signed parts, \(I_+\ge I_-\). Thus \(C\ge1\) if \(I_->0\). There is no
  distance to compensation in this inequality. No automatic transfer to
  prescribed sources, incomplete rays, compact winding rays, a finite
  lattice, or subtraction of two states each satisfying ANEC.
* Timelike energy inequalities exist under specified hypotheses for
  [Dirac](https://arxiv.org/abs/math-ph/0105027) and
  [spin-one](https://arxiv.org/abs/gr-qc/0303106) fields. Null sampling
  on a finite segment alone even fails to give a universal lower bound
  in an example with a [free four-dimensional scalar](https://arxiv.org/abs/gr-qc/0209036).
  No common interacting gauge-theory exponent follows from these results.
* Positivity of the Hamiltonian relative to the vacuum in a fixed theory
  constrains total energy. It leaves local densities and differences
  between distinct source Hamiltonians open. Reflection positivity
  constrains static forces but does not fix a signed local stress insertion.

### Conditional compensation and the price of support

For stationary, isolated, conserved systems in flat space with sufficient
falloff, integrate \(\partial_i(x^k T^{ij})\) to obtain
\(\int T^{kj}\,d^3x=0\) ([Laue theorem](https://arxiv.org/abs/1808.09320)).
In the rest frame, integrating complete parallel null integrals over impact
parameter therefore gives the total energy. Under absolute integrability,
a passive system with positive energy has more total positive weight than
negative weight across this family of rays. The argument permits
compensation on other rays. In weak gravity, the integrated stationary
active source \(\int(\rho+\sum_i p_i)/c^2\) reduces to \(E/c^2\).

If the missing static support satisfies \(\rho_s\ge|p_{z,s}|\), then
\(E_s\ge|\int p_{z,\mathrm{sector}}d^3x|\). This assumes the complete
remaining sector, including ends. In a parallel-plate bulk model
\(p_z=3\rho\), giving at least \(3|E_{\rm bulk}|\) support cost if other
stresses are negligible. For an ideal taut string the compressive support
must carry \(RF\) in energy units. See
[apparatus positivity](https://arxiv.org/abs/2112.08881) and
[gravitational response](https://arxiv.org/abs/0710.3841).
Negative active mass would require failure of relevant premises such as
positive total energy or isolation. In full gravity the
[positive mass theorem](https://arxiv.org/abs/1110.2087) assumes asymptotic
flatness, regular initial data and the dominant energy condition. Losing
a hypothesis gives no construction of negative ADM mass.

### Magnetic confinement and wormholes

For a compact antiperiodic massless Dirac mode the one-dimensional
ground energy is \(-\pi/(6L)\). With \(q=|eB|L^2/(2\pi\hbar)\)
flux quanta, the lowest Landau contribution in \(L^3\) has
\(\rho=-\pi q\hbar c/(6L^4)\) and \(N_z=2\rho\). At fixed B it scales
as \(L^{-2}\), at fixed q as \(L^{-4}\). In SI units the field costs
\(B^2L^3/(2\mu_0)\), or \(3q/\alpha\) times the magnitude of the selected
negative energy. Magnetic pressure cancels magnetic density longitudinally
in the straight uniform field. Transverse stress and return flux still
matter. The ideal plate normal benchmark uses
\(\rho=-\pi^2\hbar c/(720L^4)\) and \(N_z=4\rho\).
Matched lengths in `matched.csv` are dimensional checks only. The
extreme fields and nuclear-scale ideal metals have no established
realization. Higher modes and thermal terms are omitted. See
[spinor plate boundary conditions](https://arxiv.org/abs/1411.2460).

A compact cycle is an imposed assumption. A finite magnet would need
a derivation of the mode spectrum, spin transport, gauge phase, leakage,
mass gap and external stresses. For a static spherical throat with shape
function \(b\), regular redshift and radius \(r_*\), Einstein's equation
requires \(N_r=(b'(r_*)-1)c^4/(8\pi G r_*^2)<0\) at flare-out. A
worldsheet or a sector term cannot establish a geometry. The
[Maldacena–Milekhin–Popov model](https://arxiv.org/abs/1807.04726)
uses a long throat, gravity and massless charged fermions. Even its
[perturbations](https://arxiv.org/abs/2609.33511) couple the fermionic
response back into the geometry. There is no demonstrated self-consistent
wormhole here.

**Novelty assessment.** The Lüscher correction, tension sum rule, positive
mass conditions and fermion mechanism are established or previously
proposed. The force bracket is an elementary diagnostic assembled here
from known results. Priority is unverified. A statistically controlled
four-dimensional null profile including endpoint accounting would go
beyond this comparison. Any apparent ANEC violation should first trigger
a check of state, topology, completeness, subtractions, signs, contact
terms, lattice limits and an independent estimator.
