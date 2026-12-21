# 3D null stress study

Updated 2026-12-21. [Project status](../../STATUS.md) · [Methods](PLAN.md) ·
[Campaign commands](../../scripts/campaigns/shapes_3d/README.md)

## Completed runs

CPU replay, independent checks and both matched searches are complete.
Further optimization is deferred while the electromagnetic model is tested.

## CPU replay

`cpu-replay-01` ran the [reproduction script](../../scripts/campaigns/shapes_3d/reproduce.sh)
on the workstation with Python 3.14.0, NumPy 2.5.5 and SciPy 1.18.1.
This ran during integration, before commit `846e32c`. The output is under
`runs/shapes_3d/cpu-replay-01/`. The [original tables](../../results/shapes_3d/pilot/README.md)
remain separate.

- The 659 sector and 588 paired evaluations reproduced both coarse minima.
  All paired scores matched to absolute tolerance 1e-12. In the first search,
  the two mirrored height assignments tied to roundoff. Different choices
  for the starting assignment preceded 280 differing evolution scores.
  Reproduction of the minimum does not imply identical search trajectories.
- The four refined minimal means and complete-ray integrals matched to
  absolute tolerance 1e-12. The two aligned means were −0.001751897 for
  ellipsoids and −0.001487981 for spheres. Both full rays stayed positive.
- The aligned 192-node surface check gave −0.001751026 for ellipsoids.
  It uses a different discretization of the same scalar model.

## Cluster CPU verification

[Run cpu-check-01](../../results/shapes_3d/cpu-check-01/README.md) completed
on source `846e32c`. Both 320-node surface comparisons preserved the ranking.
The aligned ellipsoid advantage was 17.73%. All 63 subsets at 96 and 144
nodes confirmed that pair terms suffice to reverse the conformal mean.
The original search reached both shape bounds. Global optimality remains open.

## Matched CPU searches

The [two cluster workers](../../results/shapes_3d/cpu-match-01/README.md) for `cpu-match-01` completed all four validation
levels on source `f858a67`. The 64-node searches recorded 659 sector and
587 paired evaluations including controls. Both ranked the same regular
design families as the supplied coarser study. The paired finalist's
144-node mean was −0.00175224, close to the separately height-tuned
ellipsoid control. The corresponding sphere mean was −0.00148801.

## Two-H100 search

[Run gpu-pilot-01](../../results/shapes_3d/gpu-pilot-01/README.md) completed
on source `8af1ce5` in 52 seconds including smoke checks and validation.
Both workers exited successfully. No restart checkpoints. All 24 rechecks
agree with the CPU stress and ray results within 3.86 × 10⁻¹⁶ absolute.
Both candidate complete-ray integrals are positive.
