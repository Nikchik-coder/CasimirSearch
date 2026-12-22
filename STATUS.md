# CasimirSearch progress

Updated 2026-12-22. [Research objective and formulation](README.md) ·
[Repository map](MAP.md) · [3D study log](research/shapes_3d/STATUS.md)

## Research objectives

| Objective | Status | Next test |
| --- | --- | --- |
| Negative vacuum energy density | Seven shallow depressions beat the flat pair on both energy metrics in the PEC model. | Independently compute the isolated open-boundary term. |
| Null energy condition violation | Flat plates had the most negative mean null stress across 45 fixed designs. | Compare other directions and geometries separately from complete-ray integrals. |
| Spatial scalability | The best depression and flat pair both had negative density at all 8,000 sampled midpoints. | Vary the target size while controlling clearance. |

## Phase 4

Run `evolve-01` passed the 32-case withheld test. All three top-five sets
matched at 4,096 and 12,544 faces. The worst top-five mean error scaled by
the fine winner was 0.198%. The two-device search started from `2c47b1a`
with two scrambles, ten DE populations and four CMA-ES starts. All 16,096
proposals, ten controls and 60 two-mesh comparisons completed. Trial 14012
led at 12,544 faces and 10³ points. Recheck five finalists and three
controls at 20³ with the [second edge basis](src/casimir_search/bdm.py)
before assessing the small difference from the Phase 3 depression.
Verification began from `1c8ab35`. Both 20³ baselines reproduced the
Phase 3 means. Trial 14020 leads the 48-node check by a narrow margin.
The independent current basis reversed the comparison against Phase 3
on its coarser mesh. The paired margin is unresolved. A writer error
stopped verification when five perturbations were matched to eight rows.
Recover the five cached solves and complete the other perturbation sign.

## Phase 3

**Runs `deform-01` and `waves-01` completed.** [Results](results/electromagnetic/deform-01/README.md) ·
[Interactive rankings](results/electromagnetic/deform-01/report.html) ·
[Separate leaderboards](results/electromagnetic/deform-01/extended.csv) ·
[Cost projections](results/electromagnetic/deform-01/costs.csv).
All CPU and device workers have stopped. No electromagnetic optimizer ran.

- Independent sheets with 25 coefficients each reproduced the Phase 2
  mirror results. All 45 signed means changed by less than 2% on the
  last mesh step. The separate one-period force comparison shows a
  significant finite-domain discrepancy.
- A 0.03-deep depression opposite a flat sheet gave a **1.77% more
  negative mean** on the 20³ grid. Flat plates gave stronger null stress
  violation. The difference between depths 0.03 and 0.04 is unresolved.
- The [additional depth checks](results/electromagnetic/deform-01/holdout.csv)
  exposed a wrong winner and a reversal against flat at 2,304 faces.
  At 4,096 faces the three top-five sets and winners agreed with the
  12,544-face calculations. Future screens should use 4,096 faces.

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
Phase 2 used prescribed shapes only.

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
  sign under refinement. These early meshes do not support a ranking.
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

1. Check the isolated depression with an independent open-surface
   discretization. Its contribution drives the gain over flat.
2. Test a constraint-preserving sampler on new asymmetric nets.
   Reconfirm close rankings before the proposed 4,096 Sobol, 10,000
   differential evolution and 2,000 CMA-ES evaluations. Projected cost
   with 50 fine rechecks is 2.37 hours on both devices, plus overhead
   and five independent checks. No new allocation is scheduled.
3. Examine material response and robustness to fabrication constraints.
   No global optimum, physical lower bound or novelty claim has been established.
