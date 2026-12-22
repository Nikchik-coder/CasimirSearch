# Can longitudinal tension exceed the local energy density?

[Run manifest](../../results/ym/flux-01/manifest.json) · [Interactive comparison](../../results/ym/flux-01/report.html) · [Campaign scripts](../../scripts/campaigns/ym/) · [Independent force analysis](../limits/STATUS.md)

**flux-01 is a finite-lattice pilot.** A negative local null estimator appears reproducibly for some Wilson operators. Preparation, time, flow and resolution tests leave the physical sign open. The measured energy density at the reference midpoint is positive. We do not have a continuum stress tensor or an accessible negative ray.

## Numerical experiment and references

- [Yanagihara et al.](https://arxiv.org/pdf/1803.05656) approximate the static pair with a Wilson loop, measure the local tensor with gradient flow, and find near equality of the temporal and longitudinal Euclidean components. Their continuum analysis uses spacings down to 0.029 fm. [Nonzero-temperature measurements](https://arxiv.org/abs/1912.04641) address a different ensemble. Our isotropic periodic lattices are small enough that wraparound and thermal effects must be checked.
- The [effective string coupling proposed by Meyer](https://arxiv.org/pdf/1008.1178) motivates measuring the transverse integral. The leading open-string correction predicts a deficit in energy per length relative to tension. Neither that term nor the string width fixes a local sign. The [independent derivation](../limits/STATUS.md) also tests force data from separate ensembles.
- [Early Yang–Mills mirrors](https://arxiv.org/abs/1805.11887) used two spatial dimensions. We follow the four-dimensional [SU(3) Wilson plaquette construction and massive fit](https://arxiv.org/pdf/2302.00376) with explicit choices below. The [finite-temperature extension](https://arxiv.org/abs/2412.20794) varies the temporal size. We make no temperature scan here.
- The additional diagnostics here are the paired source-width test of the null difference, its exact rotation control and a covariance-preserving core versus exterior split. These are exploratory checks of established methods. Priority has not been established for them. No demonstrated local continuum violation or new boundary state follows.

## Ensemble

Use pure SU(3), periodic four-dimensional sites, Wilson action
\(S=\sum_p\beta_p(1-\operatorname{ReTr}U_p/3)\).
No dynamical quarks. A source is an external static fundamental pair. The [lattice](../../src/casimir_search/ym/lattice.py) updates even and odd sites separately for each direction. For a link U and its weighted sum of staples A the conditional density is proportional to
\(\exp[(\beta/3)\operatorname{ReTr}UA^\dagger]\).
Three embedded SU(2) heatbaths successively refresh color pairs 01, 02, 12. In the frame of the projected staple, the quaternion scalar has density proportional to \(\sqrt{1-x^2}\exp(hx)\). For \(h\ge1\) draw \(h(1-x)\) from a gamma law of shape 3/2 and accept with probability \(\sqrt{(1+x)/2}\) on support. Use uniform rejection at smaller h. Counters separate update, site and draw within a seeded chain. A sweep is eight parallel half-lattice updates. No gauge fixing or dynamical fermion determinant.

The C++ and CUDA targets share [FP64 site arithmetic](../../src/casimir_search/ym/kernels.cu). Agreement between them checks portability. Independent NumPy rolls test the clover operator and the last configuration from each main ensemble. With \(M=UA^\dagger,\ f=\mathrm{ReTr} M,\ H=(M-M^\dagger)/(2i)\), integrating the group Laplacian by parts gives

\[
 \tfrac43\langle f\rangle =
 \tfrac{\beta}{6}\left\langle\mathrm{Tr}H^2-(\mathrm{Tr}H)^2/3\right\rangle .
\]

This uses \(\mathrm{Tr}(t^at^b)=\delta^{ab}/2\) and only active links. [Terminal ratios](../../results/ym/flux-01/identity.csv) range from 0.9950 to 1.0033. Those are single-field spatial checks with correlated links. They cannot establish thermalization. Haar variance at β=0, gauge covariance, unitarity, rotations and flow step refinement have separate [tests](../../tests/test_ym.py).

## Local stress and direction

At the center time slice take the conditional mean of a flowed insertion as \(\langle WH\rangle/\langle W\rangle-\langle H\rangle\), with W the normalized real rectangular trace. Average all translations and twelve ordered choices of time and longitudinal axes. Only spatial links of W receive stout steps of size 0.12. Time links remain unsmeared. Unsmeared square loops on this isotropic lattice exchange t and z exactly in the average, forcing the central \(N_z\) to vanish. A smeared square can violate that identity at finite duration. Neither is by itself a measurement at infinite duration.

Use [Wilson flow](https://arxiv.org/pdf/1006.4518) with third-order steps of 0.05 in \(t/a^2\), an order-14 exponential polynomial and a four-plaquette clover. Our [matching](../../src/casimir_search/ym/stress.py) uses the [small-flow expansion](https://arxiv.org/abs/1304.0533) and [one-loop coefficients, equations 3–5](https://arxiv.org/pdf/1312.7492#page=2). For \(H_{\mu\nu}=\sum_{\rho,a}G^a_{\mu\rho}G^a_{\nu\rho}\) and \(E=\mathrm{tr}(H)/4\),

\[
 T^E_{\mu\nu}(t)=
 \frac{\Delta H_{\mu\nu}-\delta_{\mu\nu}\Delta E}{\alpha_U}
 +\frac{\delta_{\mu\nu}\Delta E}{4\alpha_E},\quad
 \rho=-T^E_{44},\quad p_i=T^E_{ii},\quad
 N_i=\rho+p_i=\frac{\Delta H_{ii}-\Delta H_{44}}{\alpha_U}.
\]

Time reflection sets the mean energy current to zero. A real classical longitudinal electric field gives imaginary Euclidean \(G_{4z}\), positive density, negative longitudinal pressure and zero \(N_z\) in the traceless limit. This tests the sign independently of the interaction data. Mechanical tensile stress uses the opposite sign from spatial pressure. The explicit trace term cancels from every null projection. Confinement still changes the tensor being measured. The kernels form all ten independent entries. The archive keeps symmetry-reduced diagonal profiles on the axis and on the transverse axes at the midpoint. Reflection symmetries kill the other mean components there. It contains no arbitrary off-axis stress map.

We use the [Necco–Sommer interpolation](https://arxiv.org/pdf/hep-lat/0108008#page=5) with \(r_0=0.5\) fm, and a two-loop asymptotic running approximation at \(1/\sqrt{8t}\) with \(\Lambda_{\overline{MS}}r_0=0.602\). Vary this input by ±0.048 in the [sensitivity table](../../results/ym/flux-01/transverse.csv). This is only one matching uncertainty. The continuum limit at fixed physical t must precede the small-flow extrapolation. We have neither. A conservative overlap flag rejects distance to the loop at or below \(\sqrt{8t}\). A numerical pass does not exclude tails or smearing of the source. The 0.093 and 0.136 fm lattices do not imply convergence at fixed physical geometry.

## Statistical interpretation

Use consecutive, non-overlapping blocks. Compute ratios of means and leave one full block out for every correlated observable, including the denominator. The reference block spans 32 saved measurements or 128 sweeps. Retain 16 and 64 for sensitivity. Errors describe statistical scatter, without independent topological autocorrelation control or correction for selecting from many configurations. The exploratory display case was selected after inspecting the pilot. Withhold Wilson ratios when the denominator fails a five-standard-error check. The raw flagged rows are retained for diagnosis. We estimate the transverse integral from complete plane averages of W and H at fixed longitudinal position and time, multiplied before averaging over those coordinates. The central site plus four nearest transverse neighbors define the core. Subtract these sites inside each resample. This does not measure propagation down the string.

The [force comparison](../../results/ym/flux-01/force.csv) uses \(V_{\rm eff}(R)=-\log[W(R,6)/W(R,4)]/2\) in lattice units and the secant \([V_{\rm eff}(6)-V_{\rm eff}(2)]/4\). Compare this with the negative plane integral of \(p_z\) at R=4, T=6. Only a true static derivative and a continuum, renormalized stress should agree by the [longitudinal force sum rule](https://arxiv.org/pdf/1008.1178#page=4). The broad stencil, unequal excitation contamination, matching and finite volume all enter the observed discrepancy. Do not normalize the stress to force agreement.

## Chromometallic controls

Place mirrors normal to z. Enhance xy, xt and yt plaquettes based on each wall by λ=8. The idealized variant freezes links tangent to each wall to identity. This realizes flat tangential connection with **trivial holonomy** on the periodic wall. The two definitions need not agree with an extrapolated large-λ ensemble in a finite box. The paper's description of plaquettes touching a mirror is interpreted here as tangential world-volume plaquettes. Normal plaquettes retain their bulk weight. Frozen links remain fixed under flow, while the finite-λ measurement uses ordinary Wilson flow. Near-wall composite operators can require separate renormalization.

Average over the three equivalent tangential time choices. With \(P=\mathrm{ReTr}U_p/3\), the bare area observable is \(a^3 e=\beta L(\overline P_{\parallel}-\overline P_{\perp})\), the difference of temporal and spatial sums after averaging. Keep the vacuum, single and double results. Define the interaction as pair minus both isolated walls plus vacuum. The local profile shifts the same isolated response to each wall, preserving its covariance. The area fit uses diagonal pair variances plus common variance \(4v_1+v_0\) in every entry. Test the Bessel sum of equation 7 with free amplitude in both periodic gaps, removing two isolated length-L gaps, optionally allowing a constant offset. The mass scan is a diagnostic of model failure. It does not measure a new particle.

## Decisions and next experiments

1. Use a variational basis of independently smeared operators with mixed endpoints. Extend time and measure a plateau with the same physical smearing width. Match at least three spacings, flow radii, physical volumes and charge separations. Use smaller force stencils and test the force relation first. The largest pilot lattice took about 64 ms per ordinary saved configuration. Cost grows at least as the four-volume at fixed steps. A 48⁴ run scales by 81 in sites before extra flow and source work. At that naive rate 1,000 saves would take about 86 minutes on one card. Benchmark in chunks first. A full single 48⁴ FP64 gauge field takes 2.85 GiB before copies. Current scratch arrays would exceed the pilot pool.
2. Resolve a longer string and the transverse integral with correlated sampling and variance reduction. Test \(R^{-2}\) only in the long-string regime. Measure endpoints and physical sources separately before discussing compensation along a ray. A negative source-subtracted number is outside a direct test of the complete-system ANEC assumptions.
3. For mirrors enlarge the normal box, scan λ and holonomies, and set matched lattice spacing before extending to 3 fm. Check the summed energy versus an independent free-energy or force measurement. Curved, perforated and multiple mirrors are deferred. A static fundamental pair is already a physically motivated pure-gauge test. Hadronic interfaces, backgrounds, domain walls and dynamical quarks have not been simulated. Introducing propagating quarks needs a separate determinant, solver and cost study.
