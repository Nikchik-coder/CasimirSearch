# CasimirSearch progress

Updated 2026-12-21. [Research objective and formulation](README.md) ·
[Repository map](MAP.md) · [3D study log](research/shapes_3d/STATUS.md)

## Research objectives

| Objective | Status | Next test |
| --- | --- | --- |
| Negative vacuum energy density | FP64 electromagnetic fields agree across CPU and both H100s. Plate mesh refinement still fails. | Isolate current-basis and quadrature errors on a single boundary. |
| Null energy condition violation | CPU and two H100s agree for the scalar model. The candidate complete-ray integrals are positive. | Test the electromagnetic tensor independently. |
| Spatial scalability | At 4,000 faces the curved pair has 95% negative samples on a 40³ grid. The fraction depends on resolution. | Vary the target dimensions at fixed clearance and material budget. Record the volume below a specified density threshold. |

## Phase 2

**Optimization remains on hold.** The [convergence study](results/electromagnetic/convergence-01/README.md)
and [interactive charts](results/electromagnetic/convergence-01/report.html)
cover CPU references, both H100s, independent refinement and the fixed-surface
control. Runs `convergence-cpu-01` and `convergence-gpu-01` finished successfully.
No jobs are active.

| Last mesh step | Mean-density change | Below 2% |
| --- | ---: | --- |
| Flat plates | 5.79% | No |
| Unit spherical shell | 0.41% | Yes |
| Curved plates | 17.89% | No |

At fixed physical support, splitting the original 400 triangles into 1,600
flipped 608 of 1,000 signs in the curved case. About 98.7% of the mean
shift is attributable to the isolated-boundary terms. The [study log](research/electromagnetic/STATUS.md)
sets out the next checks before a fair shape comparison.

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

1. Improve integration for nearby triangles and independently check a
   finite geometry before connecting electromagnetic results to search.
2. Establish resolution and uncertainty requirements for the target
   energy and spatial extent. Then vary body count, shape and topology.
3. Test material response and robustness to fabrication constraints.
   No global optimum, physical lower bound or novelty claim has been established.
