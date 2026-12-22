# When does the minimum-clearance shell minimize the energy?

[Extended spherical theorem](RADIAL.md) · [Connected walls](CONVEXITY.md)

[Evidence](../../results/electromagnetic/gradient-01/README.md) · [Radial counterexample and certificate](HOLLOW.md) · [Response bounds](MULTIPLIER.md) · [Prior work](PRIOR_WORK.md)

## Proposition and scope

Take a prescribed compact target $V$ of positive volume, with a boundary of measure zero. Use length unit $L$, zero temperature, vacuum, time-independent ideal perfect electric conductors (PEC), no applied field, no imposed charges or trapped flux, and Minkowski space subtraction. Set $\hbar c=1$ in the derivations. The score is a fixed-volume average, including the individual wall terms.

$$
D=\operatorname{int}K_h,\qquad K_h=V\oplus\overline B_h,\qquad
U(\Omega)=|V|^{-1}\int_V\rho_\Omega(x)\,dx,\qquad
\rho_\Omega=\langle T_{00}\rangle_{\rm ren}.
$$

Allow a vacuum domain containing $D$. Every conducting surface must have distance at least $h$ from $V$, with total one-sided area at most $A$. One may equivalently formulate the comparison using sheets $S$ outside the open set $D$, including multiple components and openings. The offset design conducts on **every** component of $\partial D$. Require it to be admissible. The numerical settings use $h=0.35$ and $A=18$. Keeping area exactly 18 defines another problem.

**Original conjecture.** For every such $V$ and $\Omega$, $U(\Omega)\ge U(D)$.

| Assertion | Classification under these hypotheses |
| --- | --- |
| Global uniform-offset principle for arbitrary targets and multiple walls | Refuted by the [connected hollow target](HOLLOW.md) using a radial interval proof |
| Local minimum permitting smooth outward motions with fixed topology | Also refuted in that example. Shrinking just the inner wall suffices. |
| Minimum in the family of concentric spheres around a filled ball | Analytically proved below |
| Every nonzero smooth outward normal velocity costs energy at the filled-ball offset | Analytically proved at first order, assuming the shape derivative exists |
| A local minimum in an entire infinite-dimensional neighborhood of the ball | Open here. Strict directional derivatives alone do not control a uniform remainder. |
| Global minimum for convex targets, or a single connected shell | Open here. The hollow example has two boundary components. |
| Minimum for the 0.30 cube in the previously searched families | Supported by numerical comparisons among the tested members only |

An offset is an obstacle constraint. The trial velocity at a smooth active point is $v_n\ge0$, with $n$ pointing out of the vacuum. On an inner sphere $n$ points **toward** its center. At an active area ceiling there is an additional area variation constraint. The examples below have strict area slack. Local statements use small smooth normal graphs with fixed topology. Adding a surface, joining walls or opening a hole requires a separate comparison.

## Filled ball theorem

Fix $V=\{|x|\le b\}$ and outer radius $R>b$. Use [Saharian, equations 14.15–14.22](https://arxiv.org/pdf/0708.1187#page=59). For $\ell\ge1$ put $m=\ell(\ell+1)$, $\nu=\ell+1/2$ and
$s(x)=\sqrt{\pi x/2}\,I_\nu(x)$, $e(x)=\sqrt{2x/\pi}\,K_\nu(x)$. Both obey $y''=Qy$, $Q=1+m/x^2$, and $s'e-se'=1$. Write

$$
F[y]\left(z\right)=y'(z)^2+(m/z^2-1)y(z)^2,\quad
\rho_R(r)=-\sum_{\ell=1}^\infty {2\ell+1\over 8\pi^2 r^2}
\int_0^\infty \kappa\left({e\over s}+{e'\over s'}\right)(\kappa R)
F[s]\left(\kappa r\right)\,d\kappa.
$$

Derivatives in the ratios act on their arguments. The center uses the regular limit. Large angular orders and imaginary frequencies are suppressed at positive clearance. Equivalently, one can take finite cutoffs in the positive series for $-\rho$ and pass to the interior limit.

**Sign proof.** For either wave, $(y'^2-Qy^2)'=-Q'y^2>0$. For $s$ the primitive on the left tends to zero at zero. For $e$ it tends to zero at infinity. Since $s,s',e>0$ and $e'<0$,

$$
s'/s>\sqrt Q>-e'/e,\qquad
{e\over s}+{e'\over s'}={e\over s}\left(1-{-e'/e\over s'/s}\right)>0.
$$

Also $F[s]>2m s^2/z^2>0$. Thus the interior density is strictly negative. At the center the nonzero dipole limit has the same sign. This gives a sign independently of decimal quadrature.

**Monotonicity proof.** The scaling $\rho_R(r)=R^{-4}f(r/R)$ implies $R\partial_R\rho=-4\rho-r\partial_r\rho$. Hold the target fixed. Integrating by parts, using boundedness at zero,

$$
U(R)=\frac{3}{b^3}\int_0^b r^2\rho_R(r)\,dr,\qquad
R U'(R)=-U(R)-3\rho_R(b)>0.
$$

The unique minimizing radius in the feasible concentric family is $R=b+h$ whenever it fits the budget. The integral of the shape gradient against constant velocity is $U'(R)$. The target and reference surface are rotation invariant. Averaging any continuous linear shape derivative over the rotation group therefore gives

$$
\delta U[v]=\frac{U'(R)}{4\pi R^2}\int_{\partial B_R} v_n\,dS.
$$

Every continuous nonnegative normal velocity that is positive somewhere has strictly positive first variation. This proves an increase along each such differentiable path for sufficiently small positive steps, and a strict local minimum in any fixed finite-dimensional space of smooth normal graphs with differentiability in its coefficients. Indeed the feasible unit directions there form a compact set and the positive linear functional has a positive minimum on it. Motions of zero normal velocity and sequences of narrowing bumps require more information.

**Numerical check.** With $b=(3\cdot0.027/4\pi)^{1/3}$ the [three rules and four outward differences](../../results/electromagnetic/gradient-01/ball.csv) give $b=0.18610514727$, $R=0.53610514727$, $U=-0.56334145692$, $\rho_R(b)=-0.64418243299$, $U'=4.65559558344$, $G=1.28903713694$. The constants beyond the sign and scaling identity are numerical. Equation 14.21 concerns the singular wall limit, outside this interior test.

## Shape derivative for general smooth closed walls

Use the positive imaginary-frequency Maxwell form on $H_0(\mathrm{curl},\Omega)$ with PEC tangential trace. Retain the longitudinal resolvent. For $\kappa>0$ define

$$
A=\operatorname{curl}\operatorname{curl}+\kappa^2 I,\quad R_\Omega=A^{-1},\quad
\Delta_\Omega=R_0-R_\Omega,\quad
f_i^E=\kappa e_i\delta_x,\quad f_i^B=\operatorname{curl}(e_i\delta_x).
$$

Here $e_i$ denotes a Cartesian basis vector. Start with smooth unit-mass mollifiers supported strictly inside $D$. In the Wick convention of the [field solver](METHOD.md), the signed density is the integral with weight $d\kappa/(2\pi)$ of the sum over $i$ of
$\langle f_i^E,\Delta_\Omega f_i^E\rangle-\langle f_i^B,\Delta_\Omega f_i^B\rangle$. These two positive responses enter with opposite signs. The free inverse is independent of wall shape and is subtracted before the coincidence limit. There is no differentiation of the target or of a free singular self term.

**Fixed-frequency derivation.** Work with real data and $q=R_\Omega f$. Write $j=n\times\operatorname{curl}q$, $q_n=n\cdot q$. Deform a smooth point by $s\mapsto s+\epsilon v_n n$. The Eulerian variation $q'$ solves $Aq'=0$ in the original interior. Differentiating $q\cdot\tau=0$ along a transported tangent gives

$$
q'_\parallel=-v_n(\partial_n q)_\parallel-q_n\nabla_\Gamma v_n
=v_n j-\nabla_\Gamma(v_n q_n).
$$

The second identity follows by projecting $\nabla q$ at a PEC trace. In particular the term involving the derivative of the normal against tangential $q$ vanishes. Green's formula, the zero tangential trace of $q$, and surface integration by parts on closed walls give

$$
\begin{aligned}
\delta\langle f,R_\Omega f\rangle
&=\int_{\partial\Omega}j\cdot q'_\parallel\,dS\\
&=\int_{\partial\Omega}v_n\left(|j|^2+q_n\,\operatorname{div}_\Gamma j\right)dS\\
&=\int_{\partial\Omega}v_n\left(|j|^2+\kappa^2|q_n|^2\right)dS.
\end{aligned}
$$

The last step uses $\operatorname{div}_\Gamma(n\times\operatorname{curl}q)=-n\cdot\operatorname{curl}\operatorname{curl}q=\kappa^2q_n$ away from sources. For complex probes use the Hermitian pairing and the real part. Bilinear versions follow by polarization. Define $H(q)=|j|^2+\kappa^2|q_n|^2$. The full result is

$$
G_E(s)=-\frac1{2\pi |V|}\int_V\int_0^\infty\sum_i H(R_\Omega f_i^E)\,d\kappa\,dx,
\quad G_B(s)=+\frac1{2\pi |V|}\int_V\int_0^\infty\sum_i H(R_\Omega f_i^B)\,d\kappa\,dx,
$$

$$
\delta U=\int_{\partial\Omega}G v_n\,dS,\qquad G=G_E+G_B.
$$

**What follows analytically.** Each inverse response is monotone. Electric energy decreases under enlargement and signed magnetic energy increases. The total derivative has no fixed sign in general. At the filled ball $G>0$ everywhere. In the hollow example it is strictly negative on the inner sphere, by radial monotonicity and symmetry. The previous cube evidence for $G>0$ is numerical.

### Hypotheses and limitations

1. Use a fixed-topology, bounded smooth cavity with closed, disjoint wall components, for example $C^3$ with a $C^2$ deformation supported away from the target. For smooth sources the curl-preserving covariant pullback gives a differentiable coercive form on a fixed space for each positive frequency. Inverse differentiation and interior regularity give the Eulerian derivative. Use sufficient boundary regularity for the Green traces in the displayed calculation.
2. Assume the vacuum Wick representation, no occupied static harmonic sector, and regular interior scattering kernels. For exchange of differentiation, integration and point limits require a common integrable majorant for the trace energies after the target integral, also on nearby domains. A sufficient condition is bounded low-frequency trace energies and a polynomial times $\exp(-2\kappa h')$ at large $\kappa$, for some $0<h'<h$. One must control longitudinal and harmonic projections before discarding a low-frequency cutoff. The spherical calculation uses the separated waves directly.
3. The trace derivation is conditional on these regularity and limit hypotheses. The rounded boxes are $C^{1,1}$ across curvature changes. We use the smooth formula as an approximation there. No uniform error theorem is assumed at the joins. A faceted approximation, an open edge or an evolving topology introduces different regularity issues.

### Evaluation and checks

The [dual-source solver](../../src/casimir_search/em/hadamard.py) cancels tangential data for all probe directions in one block solve per frequency and evaluates normal field and tangential curl directly. In the [independent current solver](../../src/casimir_search/em/trace_currents.py) let $T$ extract the tangential trace. The surface operator is $\kappa^2 T R_0 T^*$ and the right side is $\kappa T R_0 f$. The solution $z$ is the induced sheet current divided by $\kappa$, up to an overall sign. The field outside a welded shell containing the sources vanishes by uniqueness. The jump hence determines its interior trace and $H=\kappa^2 |z|^2+|\operatorname{div}_\Gamma z|^2$. Rao–Wilton–Glisson (RWG) currents and charges yield one mean of this quadratic form per triangle. No independent solves per triangle are needed. Both implementations use reciprocity, so the self-probe is its own adjoint.

See the [comparison with direct displacements](../../results/electromagnetic/gradient-01/caps.csv), [transition cuts](../../results/electromagnetic/gradient-01/transitions.svg) and [full maps](../../results/electromagnetic/gradient-01/report.html). The source method failed the boundary test at several curvature joins even with a good interior energy. Preserve those samples for diagnosis.
