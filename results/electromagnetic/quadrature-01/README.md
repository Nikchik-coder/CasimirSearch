# Phase 2 · Resolving the surface mesh error

[Interactive report](report.html) · [All solves](runs.csv) · [Step comparisons](steps.csv) · [Matched controls](matched.csv) · [Reproduction](../../../scripts/campaigns/electromagnetic/README.md#panel-convergence-and-mirror-refinement)

**The signed mean meets the 2% refinement target on both fine plate
meshes.** The curved validation pair still has a thin region where the
sign is sensitive to resolution. We use a separate area-matched experiment
to compare two fixed geometries.

## First comparison at equal sheet area

**Flat plates gave a 6.67 times larger magnitude of the negative signed
mean than this one curved control.** The curved sheets are paraboloids
with a corner rise of 0.3. We prescribed both geometries before solving
their fields. This single comparison leaves open whether a different
curved shape can outperform the flats.

| Geometry | Signed mean | Integrated negative energy | Negative volume | Negative midpoints |
| --- | ---: | ---: | ---: | ---: |
| Flat | −0.01161364 | −0.000313568 | 0.027000 | 100% |
| Paraboloid | −0.00174056 | −0.000049598 | 0.023328 | 86.4% |

These rows use 12,544 triangles, grading 1.6 and 20³ points. The
density, energy and volume units are ℏc/L⁴, ℏc/L and L³ respectively.
The mean includes both signs. The integrated negative energy sums only
the negative part. Its magnitude ratio is 6.32.

The [two 5 × 5 spline nets](../../../research/electromagnetic/METHOD.md#matched-spline-controls)
have sheet area 9 each, gap at least 1, clearance 0.35 from the centered
cube of side 0.3, and the same allowed bounding volume. Holding smooth
area fixed reduces projected width from 3 to 2.980119. The finest graded
facets approximate the curved sheet area as 8.999952. Equal area is a
proxy for a common thickness. The solver has ideal, zero-thickness
boundaries and no material dispersion.

At 10³ samples the last graded mesh steps were 0.13% and 0.76%.
On the uniform curved mesh, the first step was 2.87% and the last was
1.41%. The curved mean changed 0.86% when doubling the final target
grid to 20³. These checks cover one symmetric benchmark and give no
accuracy guarantee for independent height changes.

| Matched curved control | Negative midpoints | Linear crossing estimate | Cubic crossing estimate |
| --- | ---: | ---: | ---: |
| 10³ | 80.0% | 84.34% | 85.01% |
| 20³ | 86.4% | 85.07% | 85.10% |

The [sign estimates](matched_signs.csv) use the saved field at each
transverse position. Interpolate density along z with straight segments
or a shape-preserving cubic (PCHIP), then sum lengths below zero. Extend
the outermost sample's sign through each unsampled half-cell. At 10³
all points in the outer layer are positive and the next layer is entirely
negative. At 20³ the next layer contains both signs. This explains why
whole-cell counts change considerably. Both interpolants reuse the same
data. Check new samples at the crossings before using volume as a score.

**The remaining sections analyze the earlier validation shapes.** The
original curved pair uses different control points and clearance from the
matched paraboloids above.

## Why the coarser estimates changed sign

With one 200-triangle curved sheet and 1,000 fixed probes, the original
mean was +0.00345363. Replacing the singular and nearby matrix blocks
and using seven probe nodes per triangle gave +0.00340736. The change
was 1.34%. Dividing each of those same facets into four and adding the
corresponding edge currents changed the latter estimate to +0.00214625,
a further 37.0%. The tested integration choices explain only a small
part of the shift on this coarse mesh.

For a separate quadrature check, hold all 280 edge unknowns fixed and use
degree-eight probe integration. Subdividing only the matrix integration
grid once and twice gives +0.00342049 and +0.00341111. These approach
+0.00340690 from the order-eight pair rules. This independently changes the
integration procedure on the same triangles. Both estimates use the same
linear edge basis.

The [paired control](subdivision.csv) shows 600 of 1,000 signs flipped
even after the quadrature change. Keeping the surface fixed and changing 400 triangles to
1,600 shifts the full mean from +0.00160247 to −0.00094285. Resampling
the smooth spline at 1,600 faces changes it again to −0.00096546. The
isolated-body sum accounts for about 99% of the fixed-surface step.
The [original experiment](../convergence-01/README.md) used the legacy
rules.

## Which refinements pass

We use the absolute change divided by the magnitude of the previous
signed mean. These are steps between discrete solutions. They provide no
bound on the remaining error. The flat and original curved validation
geometries here have different clearances and surface areas.

| Plates and parameter grid | 6,400 faces | 9,216 faces | 12,544 faces | Last two changes |
| --- | ---: | ---: | ---: | ---: |
| Flat, uniform | −0.01152928 | −0.01158251 | −0.01161004 | 0.46%, 0.24% |
| Flat, graded | −0.01157202 | −0.01159873 | −0.01161432 | 0.23%, 0.13% |
| Curved, uniform | −0.00124917 | −0.00126588 | −0.00127482 | 1.34%, 0.71% |
| Curved, graded | −0.00125268 | −0.00126389 | −0.00127067 | 0.89%, 0.54% |

All rows use the same 10³ midpoint grid. With the new integration,
2,000 → 4,000 triangles still gave 4.99% and 14.81% for flat and curved
plates. Merely upgrading quadrature would have left both cases below
the required resolution. At 12,544 faces the two grid distributions
differ by 0.04% and 0.33%, respectively. On the graded mesh, increasing
pair order from six to seven changed both means by less than 0.001%.

## Sampling close to zero

At 12,544 triangles, the curved mean changed from −0.00126495 on 20³
points to −0.00126352 on 40³ points. Every one of the latter 64,000 values
was negative. The outermost midpoints are at |z| = 0.14625. The target
ends at |z| = 0.15. See the [midpoint profiles](profiles.csv).

The [column scan](columns.csv) sampled 20 × 20 transverse midpoints
and 27 nonuniform heights on the positive half of the same cube. Mirror
symmetry gives the negative half. Seventeen heights span 0.1425 to 0.15.
At 12,544 faces on the graded mesh, **92 of 400 samples were positive
at z = 0.15**. The [outer layers](outer_layers.csv) show the range of
densities at each height.

| Curved validation mesh | Positive samples at the face | Estimated negative fraction |
| --- | ---: | ---: |
| 4,096 graded | 400 / 400 | 98.963% |
| 9,216 graded | 144 / 400 | 99.836% |
| 12,544 graded | 92 / 400 | 99.908% |
| 12,544 uniform | 116 / 400 | 99.889% |

We interpolate the sign crossing linearly between sampled heights. The
`both` and `either` columns count intervals with both or at least one
endpoint negative. At the finest graded resolution they span 99.863%
to 99.934%. This range assumes no hidden reversals within a step. It
omits transverse and mesh error. The area flagged on the face changes
markedly under refinement. The data do not establish that the thin
positive layer persists in the continuum.

At 12,544 triangles with 10 × 10 columns, increasing the frequency order
from 32 to 64 moved the interpolated fraction by 0.00020 percentage points.
Increasing cutoff 32 to 48 at order 64 changed it by less than 0.000001
percentage points. These are local sensitivity checks at fixed transverse
sampling.

## Independent finite-geometry reference

The [unit cube](box.csv) has an independent image sum for the same
geometry. On a centered cube of side 0.3 with 4³ probes, the reference
mean is −0.30736275. At 3,888 triangles the primary rule gives
−0.30725572. Maximum pointwise relative error fell from 0.135% with the
original rule to 0.046%. The image calculation uses neither current
unknowns nor surface quadrature. See the [derivation](../../../research/electromagnetic/METHOD.md#closed-conducting-box).
This checks a closed conductor. Independent validation of open curved
surfaces remains a separate problem.

## Reproduction and audit

Run ID `quadrature-01`, 2026-12-21. Use the [campaign commands](../../../scripts/campaigns/electromagnetic/README.md#panel-convergence-and-mirror-refinement)
with a fresh ID. The [case definitions](../../../scripts/campaigns/electromagnetic/panel_study.py)
and [control nets](../../../scripts/campaigns/electromagnetic/configs/bowls.json)
specify deterministic inputs. No random seeds, optimizer or restart
checkpoints. Run revisions were `1dc00d6` for direct solves, `5693c10` for
mirror refinement, `365bb27` for the targeted scan, `1d29985` for the
matched controls and audit, and `3327624` for axial interpolation.

- Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, CuPy 13.6.0. All calculations
  used FP64. CPU references ran with one BLAS thread per worker. Two
  H100s ran disjoint cases with one host thread and a 24 GiB CuPy pool
  each. The elapsed window from first to last GPU stage was 14 min 47 s,
  including gaps. Sampled peak usage was 18,895 MiB on each device.
- The [run table](runs.csv) contains 235 solves, including CPU checks,
  repeats and controls. The eight column scans are separate. Across
  24 GPU comparisons to direct CPU solves the largest absolute difference
  among all tensor entries and both signed field contributions was
  3.03 × 10⁻¹⁴. Four 4,096-face mirror repeats agreed with the direct
  GPU path to 3.08 × 10⁻¹⁴. Timings include setup and can include first-use
  compilation. See [warm timings](../convergence-01/warm.csv) for speedups.
- Unless varied, use 32 Gauss frequency nodes to cutoff 32. In the table
  `faces` describes the whole scene and `solved_faces` the selected bodies.
  The unit sphere uses a cube of side 0.6. Plate targets have side 0.3.
  `full` uses sixth-order pair integration out to 1.5 mean longest edges
  and degree-five probes. `higher` changes the pair order to seven.
  `matrix` retains degree-two probes. `probe5` and `probe8` change probes
  alone. The isolated `near4`, `near6`, `near8` and `wide` controls use
  degree-eight probes. The latter expands the neighbor radius to 2.25.
  `split1` and `split2` subdivide the integration grid alone.
- The [audit](../../../scripts/campaigns/electromagnetic/pack_panels.py)
  verifies field components, trace, CPU and mirror comparisons and
  recomputes all three metrics from raw samples. The step column uses
  the earlier estimate as denominator. Only compare signs pointwise
  on identical target grids. The raw tensors and hardware logs remain
  outside Git.
