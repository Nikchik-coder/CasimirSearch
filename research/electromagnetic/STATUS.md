# Electromagnetic solver status

Updated 2026-12-21. [Project status](../../STATUS.md) · [Campaign](../../scripts/campaigns/electromagnetic/README.md) · [Equations](METHOD.md) · [Map viewer](../../results/electromagnetic/compare.html)

The dense CPU prototype models disjoint, perfectly conducting sheets and
shells at zero temperature. Local unit tests cover mesh input, rotation,
scaling, force versus energy derivative, trace, sphere refinement and map
output. Keep optimization off until the relevant observables pass independent
numerical checks.

## Phase 2 validation

Run `convergence-cpu-01` passed all 34 checks on revision `5ed3cb6`.
Both H100s agreed with the six CPU cases point by point. Run
`convergence-gpu-01` completed all 48 additional FP64 cases.
The curved-pair mean shifted about 18% from 2,000 to 4,000 triangles.
The [next check](../../scripts/campaigns/electromagnetic/diagnose.py) splits
triangles on the same physical surface, then moves the added vertices onto
the original spline. It also checks the fine meshes on denser target grids.

 The [study script](../../scripts/campaigns/electromagnetic/phase2.py)
varies face count, frequency order, grid and cutoff independently. The primary
quantity is the signed target mean. Also track the negative part of the integral
and the volume below zero. No optimization while results are mesh-sensitive.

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

1. Improve quadrature between adjacent triangles. Check results with an
   independent implementation at the same finite geometry.
2. Refine the target grid, frequency order and cutoff separately. Hold the
   physical surfaces and target volume fixed when comparing meshes.
3. Quantify uncertainty in the sign and extent of each region. Validate
   device agreement before moving the electromagnetic solve to GPUs.
