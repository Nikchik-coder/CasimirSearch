# CPU reference for the two-device search

Run `cpu-match-01`, 2026-12-21. Source `f858a67`, packaged with `0768ccf`.
Python 3.10.12 with NumPy 2.2.6 and SciPy 1.15.2, float64. Two cluster
CPU workers ran the [matched CPU commands](../../../scripts/campaigns/shapes_3d/README.md#matched-cpu-run-and-result-tables)
using the temporary environment described in the [CPU checks](../cpu-check-01/README.md).
Each worker used one BLAS thread, 6 GiB of host address space at most,
a 600-second search limit and a 300-second validation limit.

[Winners](winners.csv) records the minimum at 64 nodes per body.
[Checks](checks.csv) contains the independently height-tuned sphere and
ellipsoid controls and the selected candidate on each of four grids.
The minimal means and ray integrals below are from the shared 144-node
validation grid and use the [study normalization](../../../research/shapes_3d/PLAN.md).

| Family | Seed | Evaluations | Sphere mean | Candidate mean | Candidate full ray |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sector | 41 | 659 | −0.00147060 | −0.00173470 | +0.00110342 |
| Paired | 88 | 587 | −0.00148801 | −0.00175224 | +0.00108550 |

There were 256 Sobol and 288 differential evolution evaluations per family,
plus the structured controls. Height tuning used one fewer evaluation in
the paired run than in the 24-node pilot. On the final validation grid
both selected designs scored within 4 × 10⁻⁹ of their respective tuned
ellipsoid controls. The data do not establish an additional advantage
from varying all 30 coordinates within these families.
