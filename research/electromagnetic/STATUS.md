# Electromagnetic solver status

Updated 2026-12-21. [Project status](../../STATUS.md) · [Campaign](../../scripts/campaigns/electromagnetic/README.md)

The dense CPU prototype models disjoint, perfectly conducting sheets and
shells at zero temperature. Local unit tests cover mesh input, rotation,
scaling, force versus energy derivative, trace, sphere refinement and map
output. The first cluster study will check a spherical shell and finite
square plates under mesh and frequency refinement. Keep optimization off
until the relevant observables pass independent numerical checks.

The sign of the central density was sensitive to coarse discretization in
development. Do not rank designs by a single mesh or treat sampled sign
flags as proof of a physical effect.
