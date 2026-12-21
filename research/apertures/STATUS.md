# Perforated plate benchmark

Updated 2026-12-21. [Repository map](../../MAP.md) · [3D study](../shapes_3d/PLAN.md)

## Live and queued

No local run or queued job. The original `casimir_apertures.py`,
`Casimir-stack-pilot.csv` and `Casimir-stack-plan.md` were unavailable at
setup. The excerpt below preserves the initial project brief.

## Reference calculation

[Graham and Olum, section VII](https://arxiv.org/pdf/hep-th/0506136#page=11)
give a scalar single-plate benchmark in three spatial dimensions. For a ray
normal to the plate through the center of a circular hole of radius d, the
integral over **both sides** multiplied by d³ is approximately 0.00163
for Dirichlet and 0.00210 for Neumann boundary conditions. They also
estimate the two-plate limits at small and large separation.

## Reported pilot excerpt

These nine dimensionless full-ray values were transcribed from the brief.
The reported 51 CPU calculations and 1.1% single-plate discrepancy have
not been reproduced here. The original normalization, boundary condition
and numerical settings still need confirmation.

| Gap / hole radius | 4 plates | 8 plates | 16 plates |
| ---: | ---: | ---: | ---: |
| 0.4 | 0.002045 | 0.002103 | 0.002206 |
| 0.7 | 0.002055 | 0.002350 | 0.002938 |
| 2.0 | 0.003969 | 0.007054 | 0.013224 |

For the 8-to-16 step the mean increment per plate is
`(0.013224 - 0.007054) / 8` at gap ratio 2.0 and
`(0.002206 - 0.002103) / 8` at 0.4. Their ratio is about 59.9 from the
rounded entries. This arithmetic does not establish a large-stack trend.

## Next steps

1. Recover the inputs and method if available. Match the single-plate field,
   boundary condition, radius convention, ray normalization and integration range.
2. Vary the discretization and integration cutoffs independently to investigate
   the reported discrepancy. Record both positive and negative contributions.
3. Reproduce the small stacks with error estimates before extending the plate
   count. Keep the question of novelty open pending a literature review.
