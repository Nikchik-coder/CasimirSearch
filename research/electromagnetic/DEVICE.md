# Device concentration under finite response

[Evidence](../../results/electromagnetic/devices-01/README.md) · [Run instructions](../../scripts/campaigns/electromagnetic/README.md#whole-device-optimization) · [Earlier sphere comparison](CELLULAR.md#external-conductors)

## Definitions and units

Work in thermal equilibrium with a neutral, reciprocal, nonmagnetic normal metal and vacuum on either side. Subtract the empty zero-temperature vacuum. The equilibrium free bath stays in the observable. For inside diameter $D$, put $R=1/2$, $r=r_{\rm physical}/D$, $z_n=n\Delta$, $\Delta=2\pi k_BT D/(\hbar c)$. The free density in units of $\hbar c/D^4$ is $u_b=(\pi^2/15)(\Delta/2\pi)^4$, split equally between electric and magnetic parts, with each pressure $u_b/3$. Our null vector has unit time component.

Let $n_c$ be the chamber count per device volume and $B$ a selected ball. Report three positive magnitudes
$$
E_- = n_c \int_B [-u]_+\,dV,\qquad
N_- = n_c \int_B [-(u+p_z)]_+\,dV,\qquad
S_- = E_-/\rho_{\rm device}.
$$
The positive integrals have the opposite clipping sign. Signed core sums retain both signs, e.g. $E_+-E_-$. For independently modeled spheres $n_c=\alpha/(D+2t+2o+g)^3$ with $\alpha=\sqrt2$ in FCC and HCP, $3\sqrt3/4$ in BCC, wall $t$, internal oxide $o$ and gap $g$. Take bulk Al at 2700 kg/m³ and a nominal 3200 kg/m³ oxide scenario. Sum density times exact concentric layer volumes, multiply by $n_c$. Exclude structural supports. The specific objective cancels packing in this limit.

In a sphere let $A=u+p_t$, $B'=p_r-p_t$. For polar cosine $\mu$ the fixed laboratory projection is $A+B'\mu^2$. Integrate the negative intervals on $0\le\mu\le1$ with primitive $A\mu+B'\mu^3/3$. Split radial quadrature at energy and both principal null zeros. As a check the signed null integral is $4/3$ of the signed density integral. Clipping before integrating breaks that equivalence. Unless a mask is supplied explicitly, the spherical search counts the central fraction $\min(0.68,1-60\,{\rm nm}/D)$ of the diameter. The additional 30 nm wall exclusion is a modeling choice. All reported spherical finalists cross zero inside this cut. The non-spherical search uses **signed** integrals on centered balls. The angular mean alone cannot resolve their positive and negative parts separately.

## Radial solver

[Chamber series](../../src/casimir_search/em/chamber.py) · [Direct wave matching](../../scripts/campaigns/electromagnetic/controls/check_voids.py) · [Independent root check](../../scripts/campaigns/electromagnetic/controls/device_audit.py)

For each $\ell\ge1$ put $m=\ell(\ell+1)$ and write $s,e$ for regular and decaying modified Riccati–Bessel functions. Let $h=xs'/s$, $g=-xe'/e$. Use $b,g_R$ for slopes at $zR$, $H,G$ at $x=zr$. For a film introduce the inward load $Y=-y\,r\,f'/f$, with $y=1$ for TE and $1/\epsilon$ for TM. Match the radial wave $f$ and $yf'$ at the boundaries. At radii $A_0<B_0$ in the same medium let $P=s_A e_B/(e_A s_B)$. Propagate the exterior decaying vacuum load through all layers from outside to inside using
$$
Z=P\frac{y g_B-Y_{\rm out}}{y h_B+Y_{\rm out}},\qquad
Y_{\rm in}=y\frac{g_A-h_A Z}{1+Z},\qquad
C=\frac{Y_{\rm in}-g_R}{Y_{\rm in}+b}.
$$
With $\beta=s(x)e(zR)/[e(x)s(zR)]$, the weight per polarization is
$$
W=\frac{\Delta(2\ell+1)\beta}{8\pi^2 r^3(H+G)}.
$$
Prime the sum over $n$ by halving the static weight. For bare normal metal $C_E=0,\ C_M=-\ell/(\ell+1)$ there, where subscripts $E,M$ label TE and TM. An inner dielectric layer modifies the electrostatic term.

$$
\begin{aligned}
u_{\rm el}&=W[C_E x^2-C_M(H^2+m)],\\
u_{\rm mag}&=W[C_M x^2-C_E(H^2+m)],\\
p_r&=-W(C_E+C_M)(H^2-m-x^2),\\
p_t&=-W(C_E+C_M)m.
\end{aligned}
$$

Sum over frequencies and angular momentum, then add the bath. The angular trace gives $u=p_r+2p_t$. Stress conservation gives $(r^3p_r)'=r^2u$ and the mean on a centered ball of radius $r$ equals $3p_r(r)$. For pressure coefficients of $(r/R)^{2j}$, $p_{r,j}=p_{t,j}/(j+1)$. The Wronskian gives $\beta/(H+G)=(R/r)[s(x)/s(zR)]^2/(b+g_R)$. Factoring the leading $x^{\ell+1}$ from $s$ and normalizing at zero gives a regular function whose square is $ {}_1F_2(\ell+1;\ell+3/2,2\ell+2;x^2)$. This supplies the triangular series and the center limit. The verification code instead solves four simultaneous amplitude equations per mode with scaled Bessel functions. A separate direct recurrence evaluates pointwise pressure and energy without the series. All use FP64 and the same optical inputs. Root estimates are numerical, without interval certification.

## Film and process sensitivities

* The [Rakić et al. Lorentz–Drude fit, Tables 1–2](https://faculty.kfupm.edu.sa/EE/msunaidi/EE635%20stuff/Rakic%20paper%20on%20metal%20models%201998.pdf#page=4) is unchanged from [films.py](../../src/casimir_search/em/films.py). Continue the passive poles onto the imaginary axis. The new screen deliberately goes below the earlier 500 nm diameter and 50 nm wall cutoffs.
* [Wilbrandt et al., Coatings 12, 1278 (2022), Table 6](https://www.mdpi.com/2079-6412/12/9/1278) give fits to evaporated planar films. [aluminum.py](../../src/casimir_search/em/aluminum.py) adapts their numerical parameters for four thicknesses, 16.3, 22.4, 29.7 and 37.5 nm, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). In cm⁻¹ use imaginary wavenumber $\nu=z/(2\pi D_{\rm cm})$, Drude denominator $\nu(\nu+2\Gamma_D)$ and bound oscillators $2Jx/\{\pi[x^2+(\nu+\Gamma)^2]\}$. Average the distributed oscillator with the published beta density using Gauss–Jacobi quadrature. The fits cover a limited real-frequency band. Their continuation, transfer to curved films and use at low temperatures introduce uncalibrated uncertainties. All thermal optimizations vary Matsubara spacing and bath with optical data held fixed.
* The liner uses the [ordinary sapphire Sellmeier coefficients](https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/master/database/data/main/Al2O3/nk/Malitson-o.yml) as an isotropic proxy. Replace each resonance term by $A/[1+(\lambda_j z/2\pi D)^2]$. It is a dense-crystal sensitivity test for a potentially amorphous oxide. Hold the clear diameter and metal thickness fixed. Adding oxide increases the outside diameter. No second oxide is assumed on the outer face.
* For a hard-wall hydrodynamic sensitivity take $\beta_H=1.5\times10^6$ m/s as a scenario. The free current has vanishing normal component at both faces, as motivated by [Christensen et al., nonlocal sphere response](https://www.martijnwubs.nl/publications/Christensen_ACS_Nano_8_1745_2014.pdf#page=3). Keep the Rakić bound response $\epsilon_b$ local. The longitudinal inverse length obeys $\beta_H^2 k_L^2=\xi(\xi+\gamma)+\omega_{pf}^2/\epsilon_b$. For a two-face transverse wave the symmetric scaled Dirichlet-to-Neumann matrix has diagonal $(g_A+h_AP,h_B+g_BP)/(1-P)$ and off-diagonal $-\sqrt{P(g_A+h_A)(g_B+h_B)}/(1-P)$. For the longitudinal potential use its own $k_L$ and add $(1,-1)$ to the diagonal for the scalar radial factor. The longitudinal normal field equals $(\epsilon/\epsilon_b-1)E_{T,n}$. Eliminating the potential adds $m(1/\epsilon_b-1/\epsilon)JY_L^{-1}J$ to the TM matrix already scaled by $1/\epsilon$, with $J=\operatorname{diag}(-1,1)$. Terminate by the vacuum load using a Schur complement. TE is unchanged. The first run rejected the independent-face approximation at low frequency. The replacement retains both longitudinal waves and passes a local-limit test. No measured nonlocal parameters for these shells are available.
* A seven-point Gaussian radius ensemble varies the inner wall at fixed outer radius. It represents long-correlated radius error. It omits diffuse scattering, grain boundaries, roughness spectra and correlated inter-cell motion. The separate 27-point manufacturing grid varies diameter by ±6 nm, wall by ±3 nm and external gap by ±10 nm independently. Neither range is a confidence interval.
## Cell geometry and film matching

[Surface definitions](../../src/casimir_search/em/device_geometry.py) · [Galerkin](../../src/casimir_search/em/cell_modes.py) · [QR check](../../src/casimir_search/em/cell_check.py) · [Coated cells](../../src/casimir_search/em/oxide_cell.py)

For a unit direction $p=(x,y,z)$ define a cubic-symmetric radial function
$$
F(p)=1+a(x^4+y^4+z^4-0.6)+b(27x^2y^2z^2-0.25).
$$
The exploratory Sobol family also adds $c(z^2-1/3)$. Place the inner and outer faces at $DF/2$ and $(D+2t)F/2$. These are reference dimensions. The local thickness varies and a radial thickness differs from the thickness along a surface normal. For the liner insert a face at $(D+2o)F/2$ and add $2o$ to the outer diameter. Identical cells have parallel coordinate axes.

The final family has $c=0$. For FCC contact along $(1,1,0)/\sqrt2$ put $s=x^2+y^2$, $v=x^2y^2$. The support to maximize is $F\sqrt{(s+2\sqrt v)/2}$. Its logarithmic derivative in $v$ is at least $1/2-2a/F>0$ for the scanned box $0\le a\le0.18$, $0\le b\le0.13$, since $F\ge 1-0.6a-0.25b$. Hence $x=y$ at a maximizing direction after sign choices. Maximize $\sqrt{s}f(s)$ on $[0,1]$ using the real roots of $f+2sf'=0$ and the endpoint 1, with
$$
f=1+a[s^2/2+(1-s)^2-0.6]+b[27s^2(1-s)/4-0.25].
$$
Call the maximum $h$. Set nearest centers to $h(D+2t+2o)+50$ nm. This gives separating support planes at least 50 nm apart for all 12 nearest neighbors. The next distance is $\sqrt{2}$ times that pitch and exceeds the diameter bound $(1+0.4a+0.75b)(D+2t+2o)$ plus 50 nm for every finalist. For $a=0.09,b=0.0525$, the maximizing direction is exactly the contact axis and $h=0.977875$. The opposite support points align, so the gap is attained. The first screen used a sampled envelope and scaled the nominal gap with it. Its scores are provisional. The refined calculation fixes the absolute gap.

Sharp polyhedra use the reciprocal maximum of normalized supporting planes. Rounded candidates replace the maximum with a power norm of positive parts. For the Weaire–Phelan comparison, assign A15 sites either a cost $1.15\,|p-p_A|^2-w$ or $|p-p_B|^2$, minimize cost and tune $w$ to equalize sampled volumes. This bows the unlike faces and retains planar like faces. The two site types appear with multiplicities 2 and 6. The shape is an approximation without foam area minimization. A shared-wall proxy replaces the nominal repeat scale $D+2t+50$ by $D+t$ and counts all repeat volume outside the void as metal. This can add substantial interstitial mass. No change in electromagnetic boundary response is included in that proxy.

For each positive frequency match tangential electric fields and tangential curls across both interfaces using vector spherical waves $X=s_\ell(x)\hat r\times\nabla_\Omega Y_{\ell m}/(x\sqrt{\ell(\ell+1)})$ and $-\operatorname{curl} X/\kappa$, plus decaying counterparts. Use both solutions inside each finite film. Include the medium wavenumber in the curl trace. Project pulled-back tangential traces against real vector harmonics on a Gauss–Legendre and azimuthal grid. At zero frequency solve the electrostatic problem modulo constants with a neutral metal. An oxide layer also requires dielectric flux continuity. Only diagonal harmonic entries contribute to the centered spherical mean by angular orthogonality. Angularly averaged stress obeys the same pressure identity as radial stress. The thermal rule retains the first four positive terms exactly and uses a discrete Gaussian rule on the remainder up to cutoff.

An independent implementation evaluates scaled Bessel functions, analytic normals and pointwise boundary conditions on a Fibonacci sphere. Overdetermined least squares uses QR. Both paths use the same underlying Maxwell expansion, thermal rule and pressure identity. Their agreement tests the matching algorithm. It cannot catch a shared normalization error. The spherical comparison separately checks the pressure reduction. A finite expansion about the center can fail to converge on a sharp or strongly deformed boundary. Preserve the observed drift and use the smooth candidates for quantitative discussion.

## Periodic calculation

[Translation operators](../../src/casimir_search/em/bloch.py) · [General film scattering](../../src/casimir_search/em/cell_array.py)

At each positive Matsubara frequency use real angular harmonics for scattering and complex double precision for Bloch phases. Translate outgoing to regular vacuum waves by axial projection on a test sphere of radius $0.47S$, then rotate to each lattice vector. Normalize tangential electric amplitudes by the square root of the vacuum self response, proportional to $(zS)^2/(h+g)$ for TE and $hg/(h+g)$ for TM before taking the square root. Check reciprocity before Hermitian averaging. Sum translations with phase $\exp(2\pi i\,k\cdot n)$ for integer primitive translation $n$. Drop only the self vector at the same site. HCP has two sites per primitive cell. Sample each reciprocal coordinate on a uniform grid of $q$ points.

Write $U$ for this Bloch matrix and $T$ for external scattering. If $B$ transmits an internal source outwards and $A$ transmits the returning regular wave inwards, the reflected internal field changes by
$$
A U (I-TU)^{-1} B.
$$
The Brillouin mean of the direct $U$ term on the same site vanishes exactly. Subtract it analytically to remove finite-grid aliases. Compare the first round trip $UTU$ with the full $U(I-TU)^{-1}TU$. Contract the latter with $BKA$, where $K$ is the diagonal pressure kernel. For spheres the independently computed outside coefficient is diagonal. Calibrate each interior transmission product by terminating the exterior directly on a perfectly conducting cap at $S$ so that $U=-I$. This yields the factor $-(1+T)$ times the cap-minus-isolated pressure shift. The deformed calculation retains full conversion between modes. The static electric field is shielded inside the neutral closed normal conductor, and its normal-state magnetic scattering vanishes.

These are truncated approximations to an infinite array. The distance cutoff truncates the translation matrix, while matrix inversion still includes multiple visits. A finite free-standing device would have a different boundary. Only signed spherical core shifts were evaluated this way. An isolated profile cannot give the exact coupled zero surface. The coupled results use the bare response. The oxide experiments use isolated chambers.

## What can be bounded

**Proposed model argument for a finite maximizing size.** Consider isolated spherical films, a fixed positive gap, a bounded thickness interval away from zero and a fixed mask fraction $0<\eta<1$. Assume local nonmagnetic normal media with $\epsilon(i\xi)\ge1$ and $\xi^2(\epsilon-1)\le\Omega^2$ uniformly. These hypotheses hold for the finite oscillator model. The exterior scalar TE load at $R$ minimizes
$$
R\int_R^\infty \left(|f'|^2+[m/r^2+z^2\epsilon]|f|^2\right)\,dr,\qquad f(R)=1 .
$$
For TM divide the derivative and centrifugal terms by $\epsilon$ and leave $z^2$ unweighted. Thus $Y_{\rm TM}\le g_R$ and $Y_{\rm TE}\ge g_R$. Only TE can lower the total density in the radial formula. Testing TE with the vacuum decaying wave, bounded above by $(R/r)^\ell$ because $g\ge\ell$, gives
$$
0\le C_E\le\frac{R^2(\Omega D/c)^2}{(2\ell-1)(2\ell+1)} .
$$
This suppression matters when shrinking the chamber. To see the mode sum is uniform, put $y=r/R\le\eta$. The regular and decaying slopes satisfy $h\ge\ell+1$, $g\ge\ell$ by their recurrences. Thus $\beta/y^{2\ell+1}$ increases with $y$. At $\eta$, the regular ratio is at most $\eta^{\ell+1}$ and the outgoing ratio at most $\exp[-zR(1-\eta)]$ by the positive inverse-power polynomial multiplying the decaying exponential. It follows that
$$
\beta/r^3\le R^{-3}\eta^{\ell-2}\exp[-zR(1-\eta)] .
$$
The remaining factors grow at most polynomially since $h(x)\le\ell+1+x$ by the regular Riccati equation. The angular sum and step-weighted Matsubara sum of this majorant stay bounded as $D\to0$. Consequently the negative part is at most $O(D^{-2})$ per selected vacuum volume, and **at most $O(D)$ per device volume** as $D\to0$, because the mask volume is cubic and a positive external gap caps the count density. This argument also bounds smaller masks. A fixed wall exclusion makes the small-size cutoff even simpler.

For large $D$ use $C_E\le1$ and the same exponential majorant. At positive temperature the normal TE static mode vanishes, and at zero temperature the integral scales at most as $D^{-4}$. The negative score tends to zero at both ends. Continuous optical parameters and a nonzero score somewhere then imply a finite maximizing diameter in this restricted model. The proof gives neither its value nor uniqueness. The compactness argument also works for a finite list of film fits. It does not cover shrinking gaps and thicknesses together, arbitrary connected media, or the nonlocal model.

**Conditional bound with a fixed vacuum exclusion.** Under the positive-resolvent ordering used in the [ball estimate](CLEARANCE.md#a-pointwise-bound-and-a-volume-consequence), place a vacuum ball of radius $\delta$ around each counted point. Outside the ball a local passive dielectric lies between vacuum and imposing PEC everywhere. The electric reaction adds nonnegative energy. Bound the magnitude of the magnetic loss by the sphere-center PEC loss. For a normal nonmagnetic exterior the magnetic static term is zero. At finite temperature the positive-frequency right sum for $x^3 e_1(x)/s_1(x)$ is bounded by the zero-temperature integral because its logarithmic slope times $x$ is $3-g-h\le0$. The [earlier magnetic-only integral](../../results/electromagnetic/clearance-01/bound.csv) then gives the conservative ceiling
$$
E_- \le \frac{|B_{\rm counted}|}{|V_{\rm device}|}\,0.118663\,\hbar c/\delta^4 .
$$
Here $B_{\rm counted}$ is the union of disjoint counted vacuum regions. The ordering assumes the exterior operator adds a positive electric term and that the compared curls can be evaluated after vacuum subtraction. This is a proposed extension under those hypotheses, without independent proof review. For $\delta=30$ nm even the unit-fill bound is about 4632 J/m³. It is far too loose to rank devices. The calculation does not establish a universal bound independent of exclusion, material law or fabrication constraints.
## Connected aluminum host

[Void ports](../../src/casimir_search/em/shared.py) · [Bulk screen](../../scripts/campaigns/electromagnetic/controls/device_web.py) · [Independent check](../../scripts/campaigns/electromagnetic/controls/web_check.py)

Repeat an FCC array of spherical voids inside a continuous metal with pitch $D+w$. The minimum metal thickness between adjacent cavities is $w$. The metal mass per m³ is $2700[1-(\pi\sqrt2/6)(D/(D+w))^3]$ kg. This fills the interstices. There is no prescribed air gap. Keep this experiment distinct from isolated-shell packing and from the geometric shared-wall proxy.

The single-void reference uses the decaying wave in infinite metal. Let $b,g$ be the two positive vacuum slopes at the interface, $a,v$ their metal counterparts and $y$ as in the radial match. Match a unit internal outgoing wave and an external regular wave independently. In the exterior tangential electric normalization set $s=1$ for TE and $s=-v/a$ for TM. The exterior scattering amplitude and transmission product are
$$
T=s\,\frac{ya-b}{b+yv},\qquad AB=s\,\frac{y(b+g)(a+v)}{(b+yv)^2}.
$$
Translate between sites in metal, using $\kappa_m=\sqrt{\epsilon}\kappa$ both in the addition theorem and the amplitude normalization. For these voids $T$ is positive. Average $U\sqrt{T}(I-\sqrt{T}U\sqrt{T})^{-1}\sqrt{T}U$ over Bloch phases, then contract with the pressure kernel times $AB$. The electric static mode remains shielded and the normal magnetic static scattering vanishes. The 34 nm web gives a positive net shift from the infinite-metal reference. At fixed pitch it weakens the negative field integral. Most of the device gain comes from pitch and surrounding each cavity with more metal.

The grid chooses each central ball using the first zero of the isolated bulk solution. The coupled comparison freezes it. The additional check integrates the angular mean directly at 24 radial nodes with scaled Bessel functions and retains all positive Matsubara terms to cutoff 23 for the 335 nm control. The volume and pressure branches use different implementations. Their periodic corrections share the translation code. This check provides no independent solver for the entire solid. No oxide, thermal contraction, access channels or mechanical stability model is included here.
