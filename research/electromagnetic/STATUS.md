# Electromagnetic solver status

Updated 2026-12-21. [Project status](../../STATUS.md) · [Campaign](../../scripts/campaigns/electromagnetic/README.md)

The dense CPU prototype models disjoint, perfectly conducting sheets and
shells at zero temperature. Local unit tests cover mesh input, rotation,
scaling, force versus energy derivative, trace, sphere refinement and map
output. Keep optimization off until the relevant observables pass independent
numerical checks.

## Cluster CPU results

[Run pec-check-01](../../results/electromagnetic/pec-check-01/README.md)
completed ten reference checks and five maps. The 320-face shell was 4.6%
from the published center value. The curved pair's target mean changed
sign under refinement. Next, sample a finer shell, concentrate triangles
near the target and vary plate width to study edge effects.
