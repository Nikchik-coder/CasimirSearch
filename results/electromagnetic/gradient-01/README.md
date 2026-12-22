# Where the minimum-clearance rule fails

[Interactive atlas](report.html) · [Conjecture and shape derivative](../../../research/electromagnetic/OFFSET.md) · [Counterexample proof](../../../research/electromagnetic/HOLLOW.md) · [Stronger bound](../../../research/electromagnetic/MULTIPLIER.md) · [Literature](../../../research/electromagnetic/PRIOR_WORK.md) · [Manifest](manifest.json)

**The uniform offset fails for a connected hollow target with two conducting walls.** The inner wall adds a positive energy cost. Even a small reduction of its radius improves the objective. For the original 0.30 L cube, the uniform offset remains the strongest supported design at about −0.471. The two comparisons use different targets.

Assume neutral ideal conductors, stationary electromagnetic vacuum, zero temperature and only free-space subtraction. All designs have minimum clearance 0.35 L and one-sided area at most 18 L². Densities use ℏc/L⁴, uniform-motion derivatives ℏc/L⁵ and gradient per wall area ℏc/L⁷. The signed target-volume mean is the sole objective in this study. No complete-ray quantity was measured.

## 1. Counterexample with and without a topology change

The target is the spherical layer between 0.400000 and 0.413001521 L, of volume 0.027 L³. The offset has an inner radius of 0.05 L and an outer radius of 0.763001521 L. Its total area is 7.34720 L². Keep the outer sphere and the target fixed.

![Inner wall penalty](hollow.svg)

| Inner radius / L | Mean U | Change from the offset |
| ---: | ---: | ---: |
| 0.050 | −0.269310782 | 0 |
| 0.049 | −0.269485188 | −0.000174407 |
| 0.025 | −0.271875758 | −0.002564976 |
| Removed | −0.272236326 | −0.002925544 |

**Computer-assisted proof under the stated model.** The [integer intervals](proof.csv) and [tail estimates](../../../research/electromagnetic/HOLLOW.md) give strict positivity for the pointwise density increment and its derivative with respect to inner radius throughout the layer. The vacuum outward normal on the inner sphere points inward radially. The result refutes both the unrestricted global claim and its fixed-topology local version. The same proof covers certain disconnected targets and two skins joined by a narrow neck. The certificate covers signs. Decimal magnitudes use FP64 quadrature.

**Numerical verification.** The independently computed cost of the inner sphere is the offset mean minus the outer-only mean. Pairing is essential because the panel approximation changes the absolute cavity radius.

| Formulation | Resolution | Inner wall cost | Unit outward derivative at inner wall |
| --- | --- | ---: | ---: |
| [Radial waves](hollow.csv) | 28 modes, 144 nodes, 10 radii | +0.0029255445 | −0.178046 at step 10⁻⁵ |
| Dual sources | 12 | +0.0029254228 | −0.178371 |
| Dual sources | 18 | +0.0029255443 | −0.178270 |
| Surface currents | 320 triangles per sphere | +0.0028452488 | −0.169550 at step 10⁻³ |
| Surface currents | 1,280 triangles per sphere | +0.0029053817 | −0.173186 at step 10⁻³ |

The last two partial-wave rules change the absolute mean by less than 2 × 10⁻¹⁰. The fine panel cost differs from the wave cost by 0.69%, the coarser one by 2.74%. The fine panel absolute mean is −0.266028. Discretization differences are diagnostics, without a statistical confidence interpretation. At matched step 10⁻³ the wave slope is −0.174407. The smaller steps 10⁻⁴ and 10⁻⁵ give −0.177356 and −0.178046. The improvement in magnitude on removal is **1.0863% for this target**.

**Mechanism.** The fine source solution assigns +0.01175072 electric and −0.00882518 magnetic to adding the inner wall. The electric cost wins. In the independent wave polarization basis the TE and TM increments are −0.00403179 and +0.00695733. These two decompositions group the same fields differently. The radial Green jump fixes the sign. See the [discrepancy with the printed two-shell display](../../../research/electromagnetic/HOLLOW.md).

The [two-layer scan](layers.csv) used 36 disconnected cases, each with three quadrature rules. All showed a positive addition cost, from 0.00004947 to 0.02996311. These wider cases provide numerical evidence beyond the certificate rectangle.

## 2. Filled sphere and general gradient checks

**Analytic result.** For a filled ball, $R U'(R)=-U-3\rho_R(b)>0$. The smallest concentric sphere wins in its family. Rotational symmetry gives a strictly positive first derivative for every continuous nonzero outward normal velocity. The [proof](../../../research/electromagnetic/OFFSET.md) distinguishes this result from a global minimum among arbitrary shells.

| Check | Result |
| --- | ---: |
| Target radius and wall radius | 0.1861051473 and 0.5361051473 |
| Mean and target boundary density | −0.563341457 and −0.644182433 |
| Radial derivative and constant gradient | +4.655595583 and +1.289037137 |
| Source derivative at n = 14 and 22 | +4.656416 and +4.656036 |
| Current derivative at n = 12 and 18 | +4.624948 and +4.642321 |

The fine current and source derivatives differ from the analytical slope by 0.285% and 0.0095%. The [wave table](ball.csv) retains finite differences at four amplitudes. Interior gradients use all six dipole right sides for every probe in a single factorization per frequency, with no per-facet deformation solves.

### Local displacements on the cube

The [archived experiments](../shells-01/sensitivity.csv) moved the radius along rays. We integrated the product of G, the cubic cap, its radial-to-normal projection, and facet area. The [paired export](caps.csv) distinguishes original runs at 98 sites from refined controls at six symmetry representatives. Half-step extrapolation uses twice the smaller secant minus the larger secant. Errors below are absolute relative discrepancies, averaged over sites with their original multiplicity. The three angular widths correspond to profile parameters 0.14, 0.07 and 0.035.

| Reference | Peak radial step(s) / L | Mean discrepancy of n = 18 current gradient | Largest |
| --- | --- | ---: | ---: |
| All 98 original wide caps | 0.005 | 0.75% | 5.44% |
| 30.7° extrapolated | 0.005, 0.0025 | 0.58% | 0.84% |
| 21.6° extrapolated | 0.0025, 0.00125 | 0.69% | 1.92% |
| 15.2° extrapolated | 0.0025, 0.00125 | 0.51% | 1.48% |

All 98 wide-cap signs agree. The coarser n = 12 current gradient differs by 1.29% on average from the refined wide-cap slopes. Direct panel secants have larger worst-case differences of 7.16%, 9.89% and 15.37% with shrinking support. Remaining uncertainty is greatest for highly localized field estimates.

![Face to edge and edge to corner sections](transitions.svg)

The [facet samples](transitions.csv) near two sections show the rise toward cylindrical edges and fall toward spherical corners. The electric and magnetic slopes separately are much larger than their difference. Values across a curvature change are resolution dependent.

### Where the second formulation failed

The external dual-source solution reproduces the cube interior mean near −0.470915. Its direct **boundary** traces are unstable on several piecewise-smooth surfaces. On the cube its minimum G goes from −0.079 to −7.044 with refinement, and its mean wide-cap discrepancy grows from 17.8% to 55.8%. On the rod the minimum goes from −21 to −853. Those negative samples lack support from current reconstructions or the cube displacement tests. We exclude these source maps from inference and keep them in the archive. For smooth spheres the same source calculation is accurate. The origin of the instability still needs diagnosis.

## 3. Other geometries

[Map summary](maps.csv) · [Interactive atlas](report.html). Open the HTML file in a browser locally. Drag to rotate, switch among total, electric and magnetic gradients, and hover for a facet reading. Each plot uses its own color range.

All nine earlier targets have positive sampled total G at both current resolutions. For the 0.30 cube the fine range is +0.496 to +1.169. On the 0.90 cube the minimum changes from +0.0078 to +0.0215, then +0.0236 on a denser target rule. Neither positivity everywhere nor strict local optimality follows from finite sampling.

The 10:1:1 ellipsoid and ring torus also had positive fine current gradients. The torus has major radius 0.69 L and target tube radius $\sqrt{0.027/(2\pi^2\,0.69)}$ L. Equal volume and clearance give a fine current mean of −0.66582 and a source estimate of −0.68622. This is a different target from the filled ball or cube. The source minimum on the ring switches sign between resolutions. For the elongated target the fine current and source means are −0.54628 and −0.57792. Keep these exploratory cases unresolved in magnitude. The ellipsoid and box meshes use supporting planes or whole-triangle distance checks. The torus uses a lower projection and upper convex interpolation for cylindrical radius on each triangle. Inner sphere facets are inscribed and outer ones circumscribed.

## 4. Lower bound for the original 0.30 cube

**Analytic inequality, numerical evaluation.** A spatial matrix multiplier converts the incident data of the electric probes into magnetic data on every permitted conductor. Minimum-energy extension and the curl product rule impose a cost on magnetic suppression. See the [derivation](../../../research/electromagnetic/MULTIPLIER.md).

| Constraint | [Dual sources](dual-6.csv) | [Surface currents](mesh-6.csv) |
| --- | ---: | ---: |
| Magnetic term alone | −1.734179 | −1.719537 |
| Previous signed spatial relaxation | −1.656309 | −1.642574 |
| Added electric cost at common clearance | −1.074327 | −1.065864 |
| Pointwise clearance | −1.050919 | −1.042676 |
| Pointwise plus spectral comparison | **−1.050240** | **−1.042002** |

The 5³ to 6³ changes are 0.00037 and 0.00037. Inter-method spread is about 0.00824. The source clipping correction is 3.4 × 10⁻¹¹ and the integrated skew diagnostic is 0.000286. The faceted result applies to a slightly enlarged surrogate. No continuum error certificate supports a rigorous decimal bound. Fixed cross-frequency ratios 0.95, 0.85 and 0.70 gave weaker estimates. The remaining distance to the offset score is about 0.58. There is no reason to assume the relaxed floor is attainable.

## 5. Reproduction and next tests

The [campaign instructions](../../../scripts/campaigns/electromagnetic/README.md#uniform-offset-principle) describe replay. The [manifest](manifest.json) records revisions, frequency and sampling rules, errors and device assignments. Two CPU controls and 70 GPU cases completed. Three two-H100 runs occupied 281 wall seconds combined, or 0.156 allocated GPU-hours. Each GPU used a 24 GiB pool cap, one CPU thread and a 16 GiB process data cap. Peak sampled device memory stayed below 8.4 GiB. No stochastic search or previous subset or panel-count sweep ran.

The most informative next question is whether convexity or the absence of a sealed internal void suffices to restore the principle. Check a single connected conductor as a narrow passage opens to an internal cavity, control the topology limit and repeat with a stable independent boundary-trace method. An independent audit of the radial sign and the interval proof should precede any priority claim.
