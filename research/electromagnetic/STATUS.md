# Electromagnetic solver status

Updated 2026-12-21. [Project status](../../STATUS.md) · [Campaign](../../scripts/campaigns/electromagnetic/README.md) · [Equations](METHOD.md) · [Map viewer](../../results/electromagnetic/compare.html)

## Phase 3

Cluster CPU run `waves-01` completed all 24 fixed-phase checks at three
resolutions on `c97bb65`. The finite plates still differ from the
periodic reference. In `deform-01`, the CPU control cases agreed pointwise
to 2.3 × 10⁻¹⁵ or better after changing factorization, reflecting the
geometry or reversing body order. The 111 CPU screens finished. Both devices passed the five CPU checks.
The six archived mirror means agree to better than 7 × 10⁻¹⁵. The fine
sweep is in progress. A shallow depression leads the coarse energy
rankings. The fixed follow-up will check whether the lead survives changes
in quadrature, diagonal orientation and spatial sampling. No adaptive
optimizer is scheduled.

## Phase 2 panel and mesh validation

[Run quadrature-01](../../results/electromagnetic/quadrature-01/README.md) ·
[Offline report](../../results/electromagnetic/quadrature-01/report.html) ·
[Reproduction](../../scripts/campaigns/electromagnetic/README.md#panel-convergence-and-mirror-refinement)

All CPU and device stages completed. Both H100s passed the pointwise
checks against the direct CPU solution. No optimizer was launched.

- At fixed support, more accurate panel and probe integration changed
  one 200-face curved sheet's mean by 1.34%. Refining the current
  discretization on the same facets changed it by 37.0%. The new
  [closed-box reference](METHOD.md#closed-conducting-box) independently
  tested a finite geometry to 0.046% maximum pointwise relative error.
- With reflection symmetry, the two finest steps on both uniform and
  center-graded meshes passed the 2% criterion for both original plate
  examples. The last graded step at 12,544 triangles was 0.13% for flat
  and 0.54% for curved plates. At 40³ midpoints the curved field was
  negative everywhere sampled. The targeted scan found 92 positive
  samples out of 400 on the top face, with a matching bottom face.
- The [fixed spline benchmark](../../results/electromagnetic/quadrature-01/matched.csv)
  matches smooth area, clearance, bounding volume and minimum gap.
  At 20³ points flat plates gave −0.01161364 and the paraboloids
  −0.00174056. Their respective final graded mesh changes at 10³ were
  0.13% and 0.76%. [Interpolating the signs](../../results/electromagnetic/quadrature-01/matched_signs.csv)
  reduces the grid dependence of the curved volume estimate.

## Initial Phase 2 validation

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
  that step. This motivated the fixed-basis tests above.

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

1. Sample the matched paraboloid's sign transition directly. Require
   agreement across surface meshes and target grids before using negative
   volume to rank candidates. Check an independent open-boundary model.
2. Validate independently varied 5 × 5 spline nets with the general solver.
   It currently supports 4,096 triangles. The larger mirrored solve cannot
   be applied to 50 independent heights. Benchmark a practical screening
   resolution and verify finalists against a finer general solve.
3. Keep the benchmark area, bounding box, clearance and gap fixed. Define a
   feasible material model before interpreting an area constraint as
   physical volume. The flat control remains the reference.
4. Benchmark the cost of differential evolution followed by CMA-ES before
   sizing the proposed 10,000 evaluations and 100 finalist checks. Introduce
   extra bodies, holes and topology changes after the two-surface experiment.
