# Electromagnetic solver status

Updated 2026-12-21. [Project status](../../STATUS.md) · [Campaign](../../scripts/campaigns/electromagnetic/README.md) · [Equations](METHOD.md) · [Map viewer](../../results/electromagnetic/compare.html)

## Phase 2 validation

[Results and diagnostics](../../results/electromagnetic/convergence-01/README.md) ·
[Interactive charts](../../results/electromagnetic/convergence-01/report.html) ·
[Per-series decisions](../../results/electromagnetic/convergence-01/status.json)

All CPU and GPU jobs finished. No search was launched.

- `convergence-cpu-01` passed 34 reference checks. `convergence-gpu-01`
  matched the CPU pointwise on both H100s at 250 and 500 triangles.
  The six benchmarks and 48 additional device cases ran on `5ed3cb6`.
- On `2b3d191`, warm timings gave 23.2–24.6× speedups per GPU over a
  single CPU thread at 500 faces. Nine additional fine cases and nine
  controlled geometry solves confirmed that the plate estimates remain
  sensitive to the surface discretization.
- Increasing the face count from 2,000 to 4,000 changed the flat, shell
  and curved means by 5.79%, 0.41% and 17.89% respectively. Only the shell
  meets the 2% target for this step. The final frequency and target-grid
  steps pass for all three geometries.
- Splitting coarse triangles without changing the boundary reversed the
  curved-pair mean. The sum of the isolated-body fields explains 98.7% of
  that step. This makes the isolated surface the next numerical priority.
  Neither the existence nor the extent of the continuum negative region
  is settled.

## Phase 1 cluster CPU results

[Run pec-check-01](../../results/electromagnetic/pec-check-01/README.md)
completed ten reference checks and five maps. The 320-face shell was 4.6%
from the published center value. The curved pair's target mean changed
sign under refinement. The [follow-up](../../results/electromagnetic/pec-refine-01/README.md)
completed four more maps. The 1,280-face shell reached about 1.2% difference.
The wider plate pair reached 8.7% difference from the infinite-plane value.
Redistributing 1,024 triangles changed the curved pair's negative fraction
from 60% to 100%. All nine maps are archived. No runs remain active.

## Before optimization

1. Hold one faceted surface and the probes fixed. Change the adjacent-panel
   quadrature while keeping the current basis fixed. Independently estimate
   discretization error with a second method for the same finite boundary.
2. Repeat mesh and target-grid tests. Require less than 2% mean variation
   on successive refinements for **both** the flat and curved cases.
   Check the uncertainty of negative volume separately near zero crossings.
3. For the eventual experiment, define equal material and clearance
   constraints before scoring candidates. The current zero-thickness
   model has no material volume parameter. Equal projected footprint alone
   leaves curved surfaces with a different area. Fix the target, available
   surface material, bounding volume and clearance for every control.
4. Only then compare flat plates with two 5 × 5 spline nets with 50 height
   variables. Benchmark a feasible search budget before using differential
   evolution and CMA-ES. The proposed 10,000 evaluations and 100 refined
   finalists are planning targets. Extra bodies, holes and topology changes
   follow a verified two-surface result.
