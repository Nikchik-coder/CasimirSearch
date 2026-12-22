# How closely should a conducting shell follow its target?

[Interactive 3D sensitivity map](report.html) · [Derivation and geometry](../../../research/electromagnetic/ENCLOSURES.md) · [Matched comparisons](paired.csv) · [Equal-volume results](equal_volume.csv)

**For the fixed 0.30 L cube, the uniform offset remains the strongest supported design.** It has six flat regions joined by cylindrical edges and spherical corners, at distance 0.35 L from the target throughout. The mean is about **−0.471 ℏc/L⁴**. We found no verified improvement. This is numerical evidence for a design rule within the sampled families. The global minimum is unknown.

To open the interactive map from the checkout, run `google-chrome results/electromagnetic/shells-01/report.html`. The standalone file also works offline. A repository preview may display source code.

## Evidence for the benchmark

All comparisons use ideal conducting sheets at zero temperature, the same L, and only the free-space subtraction. This series permits up to 18 L² counted once. The offset uses 4.058584 L². The [fixed area series](../mechanism-01/README.md) remains separate. Every mesh undergoes a full triangle clearance check. The maximum measured area in this series was 16.030 L².

| Closed shell around the 0.30 L cube | Analytic control | Dual sources n=18 | Dual sources n=22 | RWG n=18 |
| --- | ---: | ---: | ---: | ---: |
| Uniform offset | — | −0.470757 | −0.470912 | −0.467496 |
| Circumscribing sphere | −0.325609 | −0.325608 | −0.325609 | −0.326153 |
| Unit cube | −0.310313 | −0.310299 | −0.310310 | −0.310189 |

At the original n=18 source benchmark the gain in magnitude is **44.58% over the sphere and 51.70% over the cube**. The highest-order [source check](local-01/scores.csv) on the same shape gives −0.470915. The n=14, 16, 18, 20 and 22 source estimates span about 0.00024. They oscillate with resolution. The n=18 current mesh needed a 0.276% radial enlargement to clear the cube and differs from the highest-order estimate by 0.00342. Flipping its diagonals gives −0.46487. Read these differences as empirical error indicators. The extra digits identify runs and paired differences.

Changing n=18 frequency quadrature from 28 nodes through 40/L to 40 nodes through 48/L shifted the mean by less than 2×10⁻¹¹. Increasing the target rule from 5³ to 7³ shifted it by 6.4×10⁻⁸. Source depth matters more. The electric-source formulation failed the cube control at −0.536162 and is excluded. Its [scores](sources-01/scores.csv) remain available. The [analytic controls](controls.csv) cross at cube side 0.32898343 L, with a separate [radial check](radial.csv). The cube control uses an accelerated version of the same image series as the earlier study.

## What makes the offset stronger?

The sphere is closest at the cube's corners. Flat walls leave extra space around edges and corners. The uniform offset uses the allowed distance in all directions. Both electric and magnetic responses grow in magnitude. The magnetic change dominates.

| n=18 dual sources | Electric | Magnetic | Total | Least mean null |
| --- | ---: | ---: | ---: | ---: |
| Offset | +1.263111 | −1.733868 | −0.470757 | −0.627676 |
| Sphere | +0.804705 | −1.130313 | −0.325608 | −0.434145 |
| Cube | +1.034638 | −1.344937 | −0.310299 | −0.413732 |

Relative to the sphere the magnetic term falls by 0.603555 while the electric term rises by 0.458406. About 96% of the net difference comes from quadrature nodes with κL below 5. This fraction groups nodes from a global rule and is approximate. [Weighted node contributions](check-01/spectra.csv) sum to each signed mean. [Band totals](bands.csv) use the same nodes. The plot removes the quadrature weights.

![Electric, magnetic and total spectral changes against the sphere and cube](spectrum.svg)

At the highest-order check, the offset has averaged covariant stress diagonal (−0.470915, −0.156972, −0.156972, −0.156972), with spatial off-diagonal entries below 2×10⁻¹⁴. Flux is zero and tracelessness is built into the static reconstruction. Isotropy provides an additional check. With k⁰ = 1 the mean null contraction is −0.627886. This finite-volume observable does not assess complete rays or gravitational backreaction.

The center, face center, edge center and corner densities are −0.38678, −0.46149, −0.57479 and −0.73993. All weighted samples are negative. The 6³ interior rule has range −0.67168 to −0.39889 and spatial standard deviation 0.05142. The four additional diagnostics carry zero weight. The [field file](check-01/offset-dual18.npz) contains individual probe tensors, weights and electric and magnetic terms for the n=18 comparison.

## Can any tested displacement help?

All 98 individually tested 0.005 L radial bumps raised the mean. Six symmetry classes were repeated in both formulations with two amplitudes and three angular widths. The narrowest support still gives a positive cost. At fixed width, edge midpoints cost more than face centers. This is a derivative along a finite cap profile. Changing the width also changes the area displaced.

![One-sided response at the six symmetry classes and three angular widths](sensitivity.svg)

[Site data](sensitivity.csv) include coordinates, the direct n=10 difference quotient, and higher-resolution values for each representative. The extrapolated slope is twice the half-amplitude quotient minus the full one. Spread is the largest change from the full-amplitude source quotient under mesh, source resolution or step variation. The wide cap used 0.005 and 0.0025 L. Narrower caps used 0.0025 and 0.00125 L. These finite directions cannot prove local optimality against every possible variation.

[Superellipsoids, localized pits, curvature changes and corrugations](check-01/scores.csv) also lost. Among equal-axis p-balls the best tested value was −0.441871 at p=3. Values for p=4, 6, 8, 10 and 12 were −0.406304, −0.356207, −0.336440, −0.327125 and −0.322034. The sweep extended through 16, 24 and 32.

We screened 1,512 non-parent proposals across 15 independent groups with scrambled Sobol, differential evolution and CMA-ES. Each group retained independent face/edge/corner controls, a signed implicit field and asymmetric cubic B-splines with 125 coefficients. The freeform searches are star-shaped and finite. They permit nonconvexity but cannot discover arbitrary topology. Additional topology tests are below.

**The most promising apparent gain came from a mesh artifact.** At n=18, independently correcting the faceted clearance made A-zones-cma1.1 appear better by 0.000299. Holding the parent expansion fixed made it worse by 0.002156. The analytic surface solver found a loss of 0.002160, stable under more accurate integration. Paired drift was 0.000039. A-spline-cma2.1 lost by 0.001861 and 0.001869 respectively.

For each of the [22 paired challengers](paired.csv), spread is the range of common-scale n=12 and 18 mesh differences, the second solver check and the higher-accuracy source difference when available. Require a consistent sign and the smallest absolute difference larger than this range. The parent leads in 21 comparisons. One 0.10 L seam challenger remains unresolved. The original individually corrected scores stay in the table for diagnosing sign reversals. These sensitivities exclude errors shared by the methods.

## Does the design rule transfer?

![Equal volume targets and three larger cubes with validation by both methods](targets.svg)

The [target searches](targets-01/scores.csv) favored the uniform offset for each of the four cube sizes and five other shapes. Changing a target changes the objective. The 0.027 L³ sphere reached **−0.563341** versus the 0.30 L cube's −0.470757. Independent spherical partial waves give [−0.563341457](limits.csv). The mesh gives −0.560652. The equal-volume ellipsoid is second in mean magnitude at −0.546734 with a mesh result of −0.540756. The rod and cube reverse order between methods. Their ordering is unresolved.

The **ellipsoid** gives the strongest mean null violation among these equal-volume offsets. Its spatial stress diagonal is (+0.07741, −0.26694, −0.35720). Along the shortest axis the contraction reaches −0.90394, versus −0.75112 for the ball. The mesh gives −0.89357 versus −0.74754. This is a distinct consequence of anisotropic stress. The optimization minimized mean density. [Separate rankings](equal_volume.csv) list both observables.

## Access and disconnected conductors

| Geometry | RWG n=18 | Linear flux n=16 |
| --- | ---: | ---: |
| Closed | −0.467496 | −0.463502 |
| Port diameter 0.05 | −0.467315 | −0.463379 |
| Port diameter 0.10 | −0.466365 | −0.462570 |
| Port diameter 0.20 | −0.460502 | −0.456940 |
| Six patches, gap 0.10 | −0.059949 | −0.068574 |
| Six patches, gap 0.05 | −0.107530 | −0.119440 |
| Six patches, gap 0.02 | −0.149781 | −0.168099 |
| Diagnostic gap 0.01 | −0.168902 | −0.192944 |

[Small cap remeshing](verify-01/scores.csv) restored the expected ordering after a [global remesh](cuts-01/scores.csv) changed the chord correction with port diameter. The 0.05 L bore retained about 99.96% of the matched mesh magnitude. The 0.01 L seam remains ineligible because edge refinement changes the result substantially. The current spaces share a kernel. No independent open-boundary formulation has verified these small differences.

The [topology pilots](bridges-01/scores.csv) included a genus-one handle and two offset external plates covering opposing holes. At n=16 RWG their means were −0.465790 and −0.464850 versus −0.466025 for the closed parent. Neither current space supported an advantage. Handle dimensions vary with grid size, limiting this to a screen. We stopped the many-body branch there and reused the completed equal-area evidence without repeating subset or count sweeps.

## How far from a fundamental limit?

The [operator argument](../../../research/electromagnetic/ENCLOSURES.md) bounds the electric and magnetic responses separately. A centered-ball comparison gives a loose floor of −7.91. Retaining the target geometry gives a magnetic-only estimate near −1.734. Including off-diagonal correlations in a relaxed response problem gives **−1.65631** with n=22 sources and **−1.64257** with n=18 panels. At n=18 the source result moves from −1.65593 to −1.65599 as the volume rule increases from 4³ to 6³. The finest source clipping correction was 3.4×10⁻¹¹ and integrated skew norm 0.000286.

The relaxation allows independent responses at each frequency. Its numerical value is neither a certified continuum bound nor a demonstrated feasible design. The substantial gap to −0.471 motivates enforcing common geometry and passive response across frequencies. A direct shape derivative using boundary traces would also test the face and edge contrast below the smallest sampled scale.

## Reproduction and audit

[Commands and file schema](../../../scripts/campaigns/electromagnetic/README.md#clearance-matched-shells) · [Analytic control code](../../../scripts/campaigns/electromagnetic/controls/controls.py) · [Tests](../../../tests/test_shell_archive.py)

Two H100s completed 2,816 distinct cached solves over 2,820 requests in nine runs. Allocation was 0.580 GPU-hours with 0.490 worker-hours inside the evaluations. Peak sampled memory was 8,291 and 8,383 MiB. CPU versus GPU pointwise calibration differed by at most 4.3×10⁻¹⁵. Every cached objective was recomputed from its stored FP64 fields and weights. Duplicate checks across independent runs count separately. All runs exited successfully.

| Run | Evidence |
| --- | --- |
| [shells-01](shells-01/manifest.json) | Rounded family, four target sizes |
| [sources-01](sources-01/manifest.json) | Two source representations and control failure |
| [cuts-01](cuts-01/manifest.json) | Fixed cuts and independently refitted geometries |
| [verify-01](verify-01/manifest.json) | Source, integration, triangulation, port and edge diagnostics |
| [check-01](check-01/manifest.json) | 98 sites, superellipsoids and spectral contrasts |
| [free-01](free-01/manifest.json) | Seven independent searches, seeds 72001–72007 |
| [targets-01](targets-01/manifest.json) | Eight additional targets, seeds 72008–72015 |
| [bridges-01](bridges-01/manifest.json) | Common expansion, topology and operator comparisons |
| [local-01](local-01/manifest.json) | Smaller caps, n=20 and n=22 references |
