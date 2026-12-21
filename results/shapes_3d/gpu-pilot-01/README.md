# Two-device scalar pilot

Run `gpu-pilot-01`, source `8af1ce5`, 2026-12-21 from 17:10:48 to 17:11:40 UTC.
Both H100 80 GB workers exited successfully within the shared 15-minute
limit. They used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, CuPy 13.6.0,
float64, one BLAS thread and an 8 GiB CuPy pool limit each. The
[launcher](../../../scripts/campaigns/shapes_3d/two_gpu.sh) ran device
checks, search and validation without restart checkpoints. The largest
absolute stress difference in either device check was 7.40 × 10⁻¹⁸.

[Winners](winners.csv) includes height tuning, 256 Sobol samples and seven
generations of 36 plus the initial population per family, at 64 nodes per
body. [Checks](checks.csv) retains controls and finalists across four grids.
Here are the minimal-coupling scores on the 144-node grid.

| Family | Seed | Evaluations | Sphere mean | Candidate mean | Candidate complete ray |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sector | 41 | 659 | −0.00147060 | −0.00173470 | +0.00110342 |
| Paired | 88 | 587 | −0.00148801 | −0.00175224 | +0.00108550 |

Across the 24 rows, all stress and ray values agree with the
[matched CPU results](../cpu-match-01/README.md) to within 3.86 × 10⁻¹⁶
absolute. The independent sphere relative-error diagnostic differs by up
to 4.11 × 10⁻¹⁴. The CPU sector winner was recorded during evolution and
the GPU winner during height tuning. Their coordinates differ by less than
9 × 10⁻¹⁵. This comparison checks device agreement in the scalar model.
It provides no electromagnetic validation or controlled speed comparison.
