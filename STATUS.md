# CasimirSearch progress

Updated 2026-12-21. [Research objective and formulation](README.md) ·
[Repository map](MAP.md) · [3D study log](research/shapes_3d/STATUS.md)

## Research objectives

| Objective | Status | Next test |
| --- | --- | --- |
| Negative vacuum energy density | Both fixed validation pairs meet the 2% target at high resolution. Flat plates led the first matched comparison. | Check general, independently varied surfaces and quantify errors before search. |
| Null energy condition violation | CPU and two H100s agree for the scalar model. The candidate complete-ray integrals are positive. | Test the electromagnetic tensor independently. |
| Spatial scalability | The matched curved control gives about 85% negative volume by interpolated crossings. Raw midpoint counts still vary. | Resolve the transition using fresh probes before changing the target size. |

## Phase 3

Cluster CPU run `waves-01` completed all 24 fixed-phase checks at three
resolutions on `c97bb65`. The finite plates still differ from the
periodic reference. Next, `deform-01` compares the independent-sheet
factorization against the full matrix, then checks rankings on 37 fixed
designs. No adaptive optimizer is scheduled.

## Phase 2

**Run `quadrature-01` completed.** [Results](results/electromagnetic/quadrature-01/README.md) ·
[Interactive report](results/electromagnetic/quadrature-01/report.html) ·
[Study log](research/electromagnetic/STATUS.md). The cluster finished
235 FP64 solves and eight boundary scans. No jobs remain active.
The original [convergence study](results/electromagnetic/convergence-01/README.md)
documented the 4,000-face failure.

| Geometry | 2,000 → 4,000, original quadrature | 2,000 → 4,000, revised quadrature | 9,216 → 12,544, revised and graded |
| --- | ---: | ---: | ---: |
| Flat plates | 5.79% | 4.99% | 0.13% |
| Original curved pair | 17.89% | 14.81% | 0.54% |
| Unit spherical shell | 0.41% | 0.42% | Not run |

The last two steps also meet the 2% mean criterion for both validation
pairs on uniform meshes. On an independent closed box the maximum
relative error was 0.046% over 64 probes. Open-rim errors and shape
changes can still affect the answer.

In the separate [matched benchmark](results/electromagnetic/quadrature-01/matched.csv),
flat plates had 6.67 times the magnitude of the negative signed mean
of one equal-area paraboloid pair. This is a fixed control comparison.
Electromagnetic optimization has not started.

## Phase 1

[Nine CPU maps](results/electromagnetic/compare.html) compare vacuum
density and null stress across meshes. The [refined shell and plate tests](results/electromagnetic/pec-refine-01/README.md)
reached about 1.2% difference from the smooth sphere center value and
8.7% from the infinite-plate limit. All CPU and GPU jobs finished.

The [two-device scalar pilot](results/shapes_3d/gpu-pilot-01/README.md)
completed in 52 seconds. The search used 1,246 evaluations. All 24 rechecks
confirmed the CPU finalist rankings. The [electromagnetic study](research/electromagnetic/STATUS.md)
comes before any larger optimizer run.
See the [study log](research/shapes_3d/STATUS.md) for run IDs and settings.

## Evidence and limits

- [Electromagnetic CPU checks](results/electromagnetic/pec-check-01/README.md)
  show appreciable mesh dependence. The curved pair's mean energy changes
  sign under refinement. No electromagnetic ranking is supported.
- The [supplied study](results/shapes_3d/pilot/README.md) and CPU replay
  give an aligned ellipsoid mean 17.7% more negative than the height-tuned
  aligned spheres. This compares **minimal-coupling null stress** at fixed
  volume and clearance. Both shape parameters reached their allowed limits.
- A [second discretization](results/shapes_3d/cpu-check-01/README.md)
  reproduces the ranking. The conformal mean changes sign when the bodies
  interact. The pair terms alone suffice in the tested aligned geometry.
- The [aperture benchmark](research/apertures/STATUS.md) is a separate
  proposed cross-check. Its original inputs are still missing.

## Next decisions

1. Check the matched curved sign crossings with new samples and validate
   the general solver on independent, asymmetric nets. The fine solve
   currently requires exact reflection.
2. Benchmark a search resolution against those fine controls and decide
   how much estimated error is tolerable for ranking. Keep volume as a
   diagnostic until sign stability is established.
3. Test material response and robustness to fabrication constraints.
   No global optimum, physical lower bound or novelty claim has been established.
