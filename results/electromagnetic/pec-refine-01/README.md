# Finer shell and graded surface meshes

Source `7e71789`, 2026-12-21. Four deterministic cluster CPU runs finished
successfully with Python 3.12.14, NumPy 2.5.5 and SciPy 1.18.1. Each had
one BLAS thread, a 6 GiB address-space limit and a 180-second timeout.
No random seeds or checkpoints. Reproduce with the last four
[resolution commands](../../../scripts/campaigns/electromagnetic/README.md#resolution-checks).
Each linked folder contains the full static tensor map, integrated estimates
and net forces. [Compare the maps offline](../compare.html).

All four runs use float64, order 20 and cutoff 24 in the
[perfect-conductor model](../../../research/electromagnetic/METHOD.md).
The shell target has 343 samples inside a cube of side 0.6. Both pairs
have 125 samples in a cube of side 0.3. The plates have unit gap.
Force is on the first body in the positive z direction. The density
and force units are ℏc/L⁴ and ℏc/L² respectively.

| Run | Faces | Grading | Center density | Mean density | Center z-null stress | Force |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Shell 02](shell-map-02/) | 1,280 | — | −0.038541 | −0.049605 | −0.051388 | 0 |
| [Plates 03, width 3](plates-map-03/) | 1,024 | 1.6 | −0.011230 | −0.010705 | −0.038316 | 0.24938 |
| [Plates 04, width 5](plates-map-04/) | 1,024 | 2.4 | −0.012510 | −0.011800 | −0.049735 | 0.79503 |
| [Bowls 03](bowls-map-03/) | 1,024 | 1.6 | −0.001675 | −0.000982 | −0.011730 | 0.07552 |

## What the checks tell us

The shell center is about 1.2% more negative than the published rounded
value of −0.0381 for a smooth unit shell
([Saharian, Eq. 8.32](https://arxiv.org/pdf/hep-th/0002239#page=30)).
This improves on 4.6% with 320 faces. The cube mean changed by 3.5%.

The wider plate case has about 8.7% less center density magnitude than
the [infinite-plane reference](https://doi.org/10.1103/PhysRev.184.1272)
of π²/720. The finite plate edges, mesh stretching and quadrature all
affect this comparison. Both width and grading changed together, so
the change in density cannot be assigned to edge effects alone.

The curved pair uses the same [control nets](../../../scripts/campaigns/electromagnetic/configs/bowls.json)
as the [first two maps](../pec-check-01/README.md). Changing only the
distribution of 1,024 triangles changed the negative fraction from 60%
to 100%. The estimated mean changed in magnitude by about 70%.
These data do not establish a converged negative volume. Before a search,
check close-panel quadrature, vary mesh and target-grid resolution separately
and compare to an independent field calculation.
