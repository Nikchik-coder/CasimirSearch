# When one sheet curves away from the target

[Explore the shapes and scores](report.html) · [Study progress](../../../research/electromagnetic/STATUS.md) · [Previous matched controls](../quadrature-01/README.md)

**A shallow depression in one sheet beat the flat pair on the two
energy scores in this numerical model.** Flat sheets retained the
strongest volume-averaged null-stress violation. The new comparison
keeps each sheet's area and the minimum clearance fixed. The previous
6.67× result concerned one specific mirrored paraboloid pair.

At 12,544 triangles and 10³ probes, seven of the 44 deformations
outperformed flat plates on mean density and negative-energy magnitude.
All seven were smooth depressions opposite a flat sheet. Their peak
depths ranged from 0.01 to 0.07 in units of the minimum gap. The tested depths of
0.08 and above lost the advantage. At 0.03 and 0.04, the signed means
differ by just 0.030% of the flat magnitude. That separation is too small
to resolve a unique best depth with these checks.

| Selected design | Mean density | Gain over flat | Rank by mean |
| --- | ---: | ---: | ---: |
| Depression 0.03 | −0.01181728 | +1.747% | 1 |
| Depression 0.04 | −0.01181383 | +1.718% | 2 |
| Depression 0.07 | −0.01166170 | +0.408% | 7 |
| Flat | −0.01161432 | 0 | 8 |
| Depression 0.08 | −0.01157594 | −0.330% | 9 |

The table shows numerical scores. A claim of physical superiority
requires an independent calculation of the open-boundary field.

## Does the lead survive numerical changes?

The original 37 cases included three depression depths. Only 0.03 beat
flat plates for mean density and negative-energy magnitude. The score
changes below use that *same* shape, even in the follow-up. At all 8,000
midpoints both fields were negative. The two energy metrics therefore
give exactly the same percentage change on this pair. The null-stress
ranking goes the other way.

| 12,544 faces, 20³ points | Flat | Depression 0.03 |
| --- | ---: | ---: |
| Signed mean | −0.01161364 | −0.01181899 |
| Integrated negative magnitude | 0.000313568 | 0.000319113 |
| Negative volume | 0.027 | 0.027 |
| Least mean null stress | −0.03895965 | −0.03558611 |

| Surface and grid | Mean-density gain over flat |
| --- | ---: |
| 9,216 graded, 10³ | 1.761% |
| 12,544 graded, 10³ | 1.747% |
| 12,544 uniform, 10³ | 1.782% |
| 12,544 graded, 20³ | 1.768% |

On the graded 10³ mesh step, the depression changed by 0.121% and
the flat pair by 0.134%. Successive changes do not bound total error.
At 6,400 triangles the **difference** in means changed by
less than $2\times10^{-9}$ when separately reversing one sheet's
triangulation diagonal, raising probe degree from 5 to 8, raising
panel order from 6 to 7, or extending the frequency cutoff and order
from 32 to 48 together. The 4,096-face cases also isolate the change
from 16 to 32 frequencies at a fixed 10³ grid.

### Why the interaction alone would miss this result

Subtract the reference mean from the dented mean. Repeating the lower
sheet in isolation separates its contribution. The unchanged upper
sheet cancels in this difference. The rest is the change in the
interaction contribution to the local mean.

| Cells per side | Lower sheet alone | Change in interaction | Full pair |
| --- | ---: | ---: | ---: |
| 40 | −0.00117032 | +0.00096330 | −0.00020702 |
| 44 | −0.00116884 | +0.00096345 | −0.00020540 |

About 82% of the isolated change cancels. This is a useful diagnostic
for a future independent calculation. The shape advantage depends on
the contribution of a single curved open boundary. Agreement between
calculations using the same current basis cannot independently
establish that contribution.

## Solver and force checks

- The direct matrix, block Cholesky, reversed order, reflection and
  applicable parity checks agree within $2.3\times10^{-15}$ on the five CPU
  controls. Both devices repeated those fields. Across 121 CPU/device
  comparisons the largest absolute discrepancy was below
  $1.08\times10^{-14}$. Six previous fine mirror means were recovered
  within $6.6\times10^{-15}$.
- The asymmetric mixed, offset and two-wave controls changed by less
  than 0.6% on each of the last two mean-density steps. The largest
  vacuum stress-divergence residual among the 37 finest controls was
  $8.64\times10^{-8}$ in units of $\hbar c/L^5$ at the four test sites.
- The separate [corrugation test](waves.csv) recovered the expected
  sign for the mixed energy and normal-force coefficients. At amplitude
  0.03 the respective ratios to the
  [periodic reference](https://arxiv.org/pdf/cond-mat/0211193) rose
  from 66.1% and 66.9% to 76.4% and 78.2% across 8 to 16 cells per
  side. A finite square spanning one period has edges. A wider-domain
  limit at fixed wavelength and finer discretization would be needed
  to attribute the discrepancy quantitatively.

## Can coarse meshes guide a search?

**Use 4,096 triangles for screening.** Among the original 37 cases,
2,304 triangles recovered all three top-five sets. The eight extra
depression depths made the test harder. At 2,304 triangles the energy
ranking selected 0.04 over 0.03 and placed 0.08 just ahead of flat.
The fine calculation reversed both comparisons. A Spearman coefficient
above 0.999 did not prevent these errors.

| Triangles | Frequencies | Target | Median per H100 | Mean-density decision |
| ---: | ---: | ---: | ---: | --- |
| 576 | 16 | 6³ | 0.215 s | Missed one of the original top five |
| 1,024 | 16 | 6³ | 0.27 s | Missed one of the original top five |
| 2,304 | 16 | 6³ | 0.50–0.51 s | Failed on the extended set |
| 4,096 | 16 | 6³ | 0.93 s | Passed on both sets |
| 9,216 | 32 | 10³ | 8.60–8.66 s | First fine check |
| 12,544 | 32 | 10³ | 14.93–15.03 s | Reference |

Screen versus fine comparisons deliberately test the whole evaluation
budget. Both fine meshes use identical probe and frequency rules.
The additional 16 depth screens used CPU workers. All other rankings
use the GPU fields. Maximum relative error among the 4,096-face top
five on the extended set was 0.178% for both energy scores and 0.145%
for mean null stress. All 45 signed means changed by less than 2%
on the last mesh step. The mixed 0.30 case had zero negative magnitude
on the earlier fine mesh and a tiny nonzero value on the last one.
Its relative step is undefined.

**Estimated wall time for a future two-device run is 2.37 hours**
at 4,096 faces per screen. The cost model uses per-device mean
geometry and solver times, even work division and no overlap between
stages. The four stages would take about 34 minutes for 4,096 Sobol
designs, 82 minutes for 10,000 differential evolution evaluations,
16 minutes for 2,000 CMA-ES evaluations and 10 minutes for 50 designs
on both fine meshes. Treat this as one optimization budget with three
measurements per trial. Running separate optimizers for each objective
would cost more. The estimate excludes optimizer and scheduling overhead
and five independent checks, for which a second method is still needed.

This evidence supports screening the tested families. A new search
should retain the flat control, include held-out asymmetric nets in its
ranking checks and re-evaluate close candidates on both fine meshes.
The solver accepts 50 coefficients. A sampling scheme must enforce the
continuous envelope and exact contact conditions. Unconstrained random
heights will generally miss the required gap.

## What was held fixed

Both perfect conductors fit inside a 3 × 3 × 1.6 box. Each has smooth
area 9. The minimum sheet separation is 1, the target is a central
cube of side 0.30 and the minimum distance from the cube to the union
of the sheets is 0.35. This definition permits one surface to recede
while the other maintains the clearance. The depression faces a flat
upper sheet. The lower surface reaches the original separation at the
rim and moves away from the target near the axis. The result therefore
addresses a fixed *minimum* gap. Holding the local or mean gap fixed
would pose a different question.

Write $L$ for the unit gap. Densities and null stress use $\hbar c/L^4$,
integrated energy uses $\hbar c/L$ and volumes use $L^3$. All surfaces
are ideal zero-thickness PEC sheets at zero temperature. There is no
description of a real metal at short distances or an absolute bound.

## How to reproduce

The [commands](../../../scripts/campaigns/electromagnetic/README.md#independent-sheet-comparisons)
cover the two CPU runs, device stages and export. Substitute new run IDs.
The [method](../../../research/electromagnetic/METHOD.md#independent-sheets)
defines each shape, the contact witnesses, the area solve, the null
direction and all three [ranking criteria](../../../research/electromagnetic/METHOD.md#three-rankings).
The [viewer](report.html) works offline. Select the original set or
include the extra depth controls, change the score and select a row to
rotate the corresponding geometry.

| Evidence | Content |
| --- | --- |
| [runs.csv](runs.csv) | Device assignments, revisions, projected widths, triangulated areas, conservation and cross-solver checks, scores and timings |
| [leaders.csv](leaders.csv) | Three separate rankings for the original 37 cases |
| [extended.csv](extended.csv) | Same rankings with eight additional fixed depths |
| [depth_check.csv](depth_check.csv) · [holdout.csv](holdout.csv) | Eight extra profiles screened at two resolutions and ranking checks on all 45 |
| [rankings.csv](rankings.csv) | Top-five overlap, rank correlation, reversals versus flat and score errors |
| [sensitivity.csv](sensitivity.csv) | Additional mesh, quadrature, isolated-body, target and depth tests |
| [timings.csv](timings.csv) · [costs.csv](costs.csv) | Measured seconds per case and projected two-device budgets |
| [waves.csv](waves.csv) | Finite one-period interaction tests, excluded from the local energy rankings |

The numerical inputs are deterministic. No seeds, adaptive search or
checkpoints were used. The runs used Python 3.12.14, NumPy 2.5.5,
SciPy 1.18.1 and CuPy 13.6.0 on two H100s. CPU reference jobs ran
on the same node. One BLAS thread per worker, one process per GPU
and a 24 GiB CuPy pool per device. The device program used 13 minutes and
3 seconds of a shared 30-minute deadline, including pauses. The highest
sampled device usage was 19,599 MiB. All output fields are FP64.

| Run or stage | Source | Details |
| --- | --- | --- |
| `waves-01` | `c97bb65` | 24 CPU interaction and force solves |
| `deform-01` CPU | `8aec895` | Five algebra checks and 111 screens |
| Device check, verify, screen, medium | `91ef86b` | Five initial cases per device, 15 refined controls, 148 screens |
| Fine | `090507b` | Remaining 64 cases after a device-idle check interrupted the transition from medium to fine |
| Sensitivity | `f751e6b` | 26 targeted checks and 16 solves across eight extra depths |
| Extra CPU screens | `13afb29` | 16 runs on the eight additional depths at 2,304 and 4,096 triangles |

All stages finished. The main tables were exported with `6113ce9`.
The cost model also requires agreement on the winner on both sets.
The launcher change separated the fine stage and
allowed utilization readings to settle. It preserved the original
deadline and numerical solver. Full probe arrays, manifests and raw
device logs remain in the private run folders.
