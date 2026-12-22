# CasimirSearch progress

Updated 2026-12-22. [Research objective and formulation](README.md) ·
[Repository map](MAP.md) · [3D study log](research/shapes_3d/STATUS.md)

## Phase 5

Run `topology-01` started on revision `302e397`. Both H100s passed the
three-body calibration with maximum pointwise error 1.14e-15. It compares 25 fixed symmetry and profile controls
with two independent MAP-Elites campaigns. Each campaign screens 256
layouts at total area 18 and clearance at least 0.35. Seeds 510041
and 510088 optimize mean density and least mean null stress respectively.
The two-device FP64 run includes CPU calibration, adaptive promotions,
isolated sheets, a second basis and 20³ paired checks. Stop within
30 minutes, with a durable cache after each batch.

## Research objectives

| Objective | Status | Next test |
| --- | --- | --- |
| Negative vacuum energy density | A 0.034-deep depression leads numerically. Its 1.788% gain over flat survives the checks. The extra 0.01943% over Phase 3 is unresolved. | Cross-check the open-rim field with a separate solver. |
| Null energy condition violation | Flat plates led all 16,106 screens on the least mean null stress. | Run a dedicated null-stress search separately from complete-ray integrals. |
| Spatial scalability | The eight designs in verification had negative density at all 8,000 sampled midpoints. | Vary target size while controlling clearance. |

## Phase 4

**Run `evolve-01` completed.** [Research report](results/electromagnetic/evolve-01/README.md) ·
[Interactive dashboard](results/electromagnetic/evolve-01/report.html) ·
[Leaderboards](results/electromagnetic/evolve-01/leaderboards.csv) ·
[Paired comparisons](results/electromagnetic/evolve-01/comparisons.csv) ·
[Geometry archive](results/electromagnetic/evolve-01/coefficients.json).

The two H100s completed 16,380 distinct solves including the 32-case gate,
10 controls, 16,096 proposals, two meshes for 60 geometries, the five
finalists and three paired controls, plus ten local perturbations.
A checkpoint alignment fix recovered the final stage. No jobs remain active.

Both scrambles found a shallow depression facing a flat sheet. Trial
14020 gave −0.01182124342 at 20³ points and 48 frequency nodes. The
[second current basis](src/casimir_search/bdm.py) confirmed the advantage
over flat plates and changed the sign of the smaller Phase 3 comparison
on its coarse mesh. Keep all near-ties. The 4,096-face ranking passed on
the holdout but changed within the leading group. Re-rank a broader sample
at 9,216 faces or higher and check the isolated-sheet contribution before
expanding to more bodies and topology changes.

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
