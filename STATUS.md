# CasimirSearch progress

Updated 2026-12-21. [Research objective and formulation](README.md) ·
[Repository map](MAP.md) · [3D study log](research/shapes_3d/STATUS.md)

## Research objectives

| Objective | Status | Next test |
| --- | --- | --- |
| Negative vacuum energy density | A CPU prototype evaluates the electromagnetic stress tensor. | Check the center of a conducting shell and refine finite plates. |
| Null energy condition violation | CPU and two H100s agree for the scalar model. The candidate complete-ray integrals are positive. | Test the electromagnetic tensor independently. |
| Spatial scalability | Open. The pilot used one target cylinder. | Vary the target dimensions at fixed clearance and material budget. Record the volume below a specified density threshold. |

## Current work

The [two-device scalar pilot](results/shapes_3d/gpu-pilot-01/README.md)
completed in 52 seconds. The 1,246 evaluations and 24 rechecks match
the CPU finalist rankings. The [electromagnetic study](research/electromagnetic/STATUS.md) comes before any larger optimizer run.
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

1. Check whether the ranking survives changes to the shape bounds,
   minimum thickness and available surface area.
2. Establish independent energy-density and spatial-extent measurements
   before comparing toroids, curved shells and perforated bodies.
3. Test material response and electromagnetic fields separately. No global
   optimum, physical lower bound or novelty claim has been established.
