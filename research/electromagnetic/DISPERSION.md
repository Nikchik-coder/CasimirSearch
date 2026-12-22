# Dispersive and thermal controls

[Tables and main findings](../../results/electromagnetic/clearance-01/README.md) · [PEC clearance and distance bound](CLEARANCE.md)

## Local stress between two planar interfaces

Use [Sopova and Ford, equations 5–13](https://arxiv.org/pdf/quant-ph/0504143#page=3). Let the plane separation be $g$. Write $z=\xi g/c$, $q^2=z^2+k_\parallel^2g^2$, $s=z_{\rm probe}/g$. For real reflection amplitudes at imaginary frequency put $D_j=1-r_j^2e^{-2q}$. The boundary-induced gap energy density and normal stress in units of $\hbar c/g^4$ are

$$
\begin{aligned}
A&=-\sum_j r_j^2e^{-2q}/D_j,\quad B=\sum_j r_j/D_j,\\
u&=\frac1{2\pi^2}\int_0^\infty dz\int_z^\infty dq
[z^2A+(q^2-z^2)B e^{-q}\cosh(q(2s-1))],\\
p_z&=\frac1{2\pi^2}\int_0^\infty dz\int_z^\infty dq\,q^2 A,\quad p_x=p_y=(u-p_z)/2 .
\end{aligned}
$$

The average of the last hyperbolic factor on a centered fraction $f=0.30$ is $\sinh(qf)/(qf)$. Perfect reflectors give $B=0$ and $u=-\pi^2/720$ at zero temperature. Local dielectric dispersion breaks the cancellation. A positive contribution near an interface can outweigh the negative uniform part even at the center. A sharp dielectric boundary can still have a divergent near field.

Set $\theta=k_BTg/(\hbar c)$. Replace $\int dz$ by $2\pi\theta\sum_{n\ge0}'$ at $z=2\pi n\theta$ with half weight at zero. Boundary-induced terms subtract the free bath at that temperature. For a comparison to the zero-temperature vacuum add $\pi^2\theta^4/15$ and one third of that to the pressures. The bath cancels in a load calculation with equal exterior temperature. In particular at large separation Drude has only the TM static term, giving $-\zeta(3)\theta/(8\pi)$ in the normal stress, half the PEC value. These limits and the optically thick film limit are [unit tests](../../tests/test_films.py).

## Response models

[Implementation](../../src/casimir_search/em/films.py) uses the oscillator fits to published optical data in [Rakić et al., Applied Optics 37, Tables 1–2](https://faculty.kfupm.edu.sa/EE/msunaidi/EE635%20stuff/Rakic%20paper%20on%20metal%20models%201998.pdf#page=4), [DOI](https://doi.org/10.1364/AO.37.005271). For Au, Ag and Al use the Lorentz–Drude fit, evaluated at imaginary angular frequency with $x=\hbar\xi$ in eV,

$$
\epsilon(i\xi)=1+\frac{f_0 E_p^2}{x(x+\Gamma_0)}
+\sum_j\frac{f_j E_p^2}{E_j^2+x^2+\Gamma_j x}.
$$

The comparison Drude and plasma models keep only the gold free-electron strength, setting damping to zero for plasma. With $q_m^2=q^2+(\epsilon-1)z^2$ use $r_s=(q-q_m)/(q+q_m)$ and $r_p=(q-q_m/\epsilon)/(q+q_m/\epsilon)$. A freestanding film of thickness $t$ multiplies each amplitude by $(1-e^{-2q_mt/g})/(1-r_j^2e^{-2q_mt/g})$ by summing internal reflections. Zero in the thickness column denotes bulk. The illustrative nonlocal Drude comparison uses [the hard-wall hydrodynamic model, equation 3](https://arxiv.org/pdf/quant-ph/0509190#page=2) with assumed $\beta=1.08\times10^6$ m/s. Replace $q_m/\epsilon$ by $q_m/\epsilon+(1-1/\epsilon)(q^2-z^2)/q_l$ for TM, where $q_l^2=q^2-z^2+(\xi^2+\Gamma_0\xi/\hbar+f_0E_p^2/\hbar^2)g^2/\beta^2$ with consistent energy units.

These are fit-based sensitivity predictions. The optical coefficients are held fixed across temperatures. Grain structure, purity, temperature-dependent damping, substrates and roughness have not been calibrated. The finite optical band requires extrapolation at either end of the imaginary-frequency integral. In particular a 10 nm gap samples very high frequencies and large transverse momenta. At long wavelengths the extrapolated static response, dissipation and bath become consequential. The nonlocal calculation only tests a single planar bulk model. The absence of sign changes in a finite grid does not exclude other behavior.

## Transfer to curved walls

For the [radial medium solver](../../src/casimir_search/em/radial_medium.py) use identical homogeneous nonmagnetic media at $r<a$ and $r>R$. The central vacuum annulus contains the same thin hollow target. The interface areas obey the same ceiling. This bulk model idealizes an optically thick wall and does not impose a material mass budget.

In the notation of [the PEC Green function](RADIAL.md), denote the positive regular and decaying logarithmic derivatives at $a$ by $h,j$, at $R$ by $b,g$. In the medium let $H,G$ denote the regular inner and decaying outer slopes at arguments multiplied by $\sqrt\epsilon$. Continuity of tangential electric and magnetic fields imposes continuity of the reduced wave and its derivative for TE, or derivative divided by permittivity for TM. With $y=1$ or $1/\epsilon$ respectively, multiply the Dirichlet reflections $\alpha_D,\beta_D$ by

$$
\frac{yH-h}{yH+j},\qquad \frac{yG-g}{yG+b}.
$$

The determinants and point-splitting operators in the vacuum are unchanged. Identical vacuum on both sides gives zero. PEC gives factors 1 for TE and $-h/j,-g/b$ for TM. In the static Drude limit $k_m=0$, the TE numerator vanishes. Use the neutral $\ell\ge1$ sector throughout. The thermal substitution above now uses $L$ in place of $g$. In the sphere tables the nm column specifies $L$, while in the planar tables it specifies the actual gap.

The numerical checks use both Green subtraction orders. Direct volume averages agree with endpoint radial pressures via conservation. At fixed physical gap as radii increase to 64 and 65 gap lengths the largest absolute differences from the corresponding plane across tested models are $2.1\times10^{-6}$ for the zero-temperature midpoint energy and $2.7\times10^{-5}$ at 300 K. This is a finite-radius limit check, with common material input. It does not independently validate the optical fits.

The [SI table](../../results/electromagnetic/clearance-01/physical.csv) re-evaluates each grid leader at two resolutions. It gives the negative part of the target integral, its equivalent mass magnitude $J_2/c^2$, signed energy, spatial means of principal pressures and mean local radial and tangential null stresses. The tensor is static with $T_{ij}=p_t\delta_{ij}+(p_r-p_t)n_in_j$. The path column is one finite radial transit through the target in dimensionless units. Reported interface changes subtract the adjacent isolated wall analytically before integrating. The last two columns integrate **scalar radial tractions** $-4\pi a^2\Delta p_r$ and $4\pi R^2\Delta p_r$ on the gap faces in SI units. Zero with no inner wall means no pair contribution. Vector resultant on a complete concentric shell is zero. Absolute self stresses, the material side, supports, gravity and the complete apparatus energy remain outside this calculation.
