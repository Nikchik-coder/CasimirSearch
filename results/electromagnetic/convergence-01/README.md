# Phase 2 · Validation before shape search

**The plate solutions miss the 2% mesh target.** The curved pair changes
sign under subdivision of exactly the same faceted geometry. Optimizing
this model now could reward a numerical error.

[Offline comparison](report.html) · [Convergence table](convergence.csv) ·
[Last-step decisions](status.json) · [Reproduction](../../../scripts/campaigns/electromagnetic/README.md#phase-2-validation)

## What changes under mesh refinement

The primary comparison varies the total number of triangles through
250, 500, 1,000, 2,000 and 4,000. The target cube, 10³ midpoint samples,
32 frequency nodes and cutoff 32 stay fixed within each series. Step size
is the absolute change divided by the magnitude of the previous estimate.
The table reports 4,000-face estimates and the change from 2,000 faces.

| Geometry | Signed mean | Mean step | Integrated negative energy | Negative volume | Target volume |
| --- | ---: | ---: | ---: | ---: | ---: |
| Square plates | −0.01132286 | 5.79% | −0.000305717 | 0.027 | 0.027 |
| Unit spherical shell | −0.04935862 | 0.41% | −0.01066146 | 0.216 | 0.216 |
| Curved pair | −0.00118957 | 17.89% | −0.000032118 | 0.027 | 0.027 |

The same mesh step on 20³ points was 5.86%, 0.41% and 18.14% respectively.
Repeating the curved-pair step at frequency order 64 gave 17.89%. On a
separate graded grid, the step from 2,304 to 4,096 triangles still gave
4.82%. Increasing frequency order or sample count alone did not remove
the surface dependence.

The flat and curved cases use the same cube but have different clearances
and surface areas. These are validation examples. **The values cannot be
used to rank the designs under equal constraints.**

## Separating numerical error from a change in shape

For the curved pair we solved the same 1,000 probes three times.
First we used the original planar facets. Next we split each facet at its
three edge midpoints with no change to physical support. Finally we evaluated
the same additional parameter points on the smooth B-spline, moving the
new vertices by at most 0.003718 length units.

| Case | Mean density | Negative samples | Sum of isolated means | Interaction |
| --- | ---: | ---: | ---: | ---: |
| 400 original facets | +0.00171555 | 192 | +0.00690725 | −0.00519170 |
| 1,600 facets, fixed surface | −0.00089143 | 800 | +0.00433492 | −0.00522635 |
| 1,600 facets, resampled spline | −0.00091320 | 800 | +0.00436490 | −0.00527810 |

**608 of 1,000 signs flipped without moving the surface.** The mean shift
from subdivision was −0.002607. The additional shift from moving vertices
was −0.00002177. In the first step, about 98.7% of the signed shift came
from the sum of the isolated-surface contributions. We computed these
by solving each boundary separately. The interaction column is the full
mean minus that sum. The design objective uses the full mean.

The [subdivision controls](subdivision.csv) include two more triplets
starting from 1,024 triangles. The fixed-surface step flipped 200 signs in
each. See [layer means](layers.csv) for the corresponding spatial changes.
This identifies sensitivity to the field discretization. It does not yet
separate errors in the current basis, near-panel quadrature and field
evaluation, or fix the sign of the continuum result.

## Why the negative volume needs a separate check

At 4,000 triangles, changing the curved-pair target grid from 20³ to 40³
changed the mean by only 0.133%, yet the estimated negative fraction fell
from 99.9% to 95%. At 40³, all 3,200 positive samples lie in the two
outermost z layers at ±0.14625. The 10³ grid stops at ±0.135 and samples
no positive cells. The [z profiles](profiles.csv) give layer minima, maxima,
means and negative fractions. The fine grid resolves a sign transition in
the discrete calculation. The surface dependence prevents a physical
claim about the width or existence of that transition.

## Reference tests and edge effects

All [34 CPU checks](references.csv) passed. Empty space returns zero by
construction. The single-plane mode integral has equal and opposite
electric and magnetic terms. We checked each term against its closed form,
and the two-plane integral against −π²/720 at three locations in a unit
gap. These analytic checks use the ideal modes from
[Sopova and Ford, Eqs. 52–57](https://arxiv.org/pdf/quant-ph/0204125#page=14).
They are separate from the finite-mesh tests. The full-tensor and batched
paths agreed on the same small mesh. Two rescalings obeyed the inverse
fourth-power law. Exterior samples at radii 1.5, 2 and 3 along the three
positive axes were positive on both shell meshes, consistent with
[Saharian, section 9](https://arxiv.org/pdf/hep-th/0002239#page=34).

For a direct [finite-width check](width.csv) we held the gap at 1 and
kept the same triangle spacing as we extended the plates. For the single
plate we sampled 0.5 units away. Each value below is a center measurement.

| Width | Single plate, pitch 0.125 | Pair, pitch 0.125 | Gap to infinite pair | Gap at pitch 0.25 |
| --- | ---: | ---: | ---: | ---: |
| 2 | +0.0011263 | −0.0080181 | 41.51% | 60.05% |
| 3 | +0.0004032 | −0.0113844 | 16.95% | 34.37% |
| 4 | +0.0002330 | −0.0124346 | 9.29% | 26.46% |

Moving the edges outward reduces the discrepancy at either pitch. At fixed
width, changing pitch also matters. Both effects are plausible contributors
to the earlier 8.7% discrepancy at width 5 with a different graded mesh.
This experiment does not apportion that earlier discrepancy precisely.

## CPU and two H100s

We compared all 16 tensor components and the two signed field contributions
at 1,000 probes for each of six CPU cases on each GPU. The maximum absolute
difference was 3.01 × 10⁻¹⁴. [Initial timings](initial.csv) include some
first-use overhead. [Warm timings](warm.csv) use one untimed run at the
actual size followed by three timed runs per worker. The table gives
medians for 500 triangles and 32 frequency nodes.

| Geometry | CPU, one thread | H100 0 | H100 1 | CPU time / GPU time |
| --- | ---: | ---: | ---: | ---: |
| Flat | 6.680 s | 0.275 s | 0.279 s | 24.3× / 24.0× |
| Shell | 7.170 s | 0.292 s | 0.300 s | 24.6× / 23.9× |
| Curved | 6.523 s | 0.276 s | 0.281 s | 23.6× / 23.2× |

The two GPUs ran independent cases. Each time covers one complete batched
field call with synchronization, matrix assembly, transfers and integration.
The timer excludes shape generation, file writes, force calculations and
optimizer overhead. Three CPU workers ran concurrently with one BLAS thread
each for warm timings. Speedups compare single workers. No scaling estimate
for a whole optimizer follows from these small cases.

## Provenance

Cluster runs on 2026-12-21 used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1
and CuPy 13.6.0 with FP64. The inputs are deterministic. No restart
checkpoints or optimization were used. CPU and GPU IDs were
`convergence-cpu-01` and `convergence-gpu-01`. References, the six initial
cases and 48 additional device cases ran on `5ed3cb6`. Timings, nine
fixed-facet comparisons and nine fine cases ran on `2b3d191`. The
[packaging script](../../../scripts/campaigns/electromagnetic/pack_phase2.py)
on `62f1e03` checked the raw samples and produced the tables. Shared baseline
rows repeat across series in the convergence CSV.

The two H100s used one host thread and a 24 GiB CuPy pool per device. The
first benchmark started at 17:37:56 UTC and the last diagnostics finished
at 17:42:42 UTC. Observed peak device memory was 11,105 MiB on card 0 and
9,271 MiB on card 1 with 500 ms polling. These sampled peaks can miss short
allocations. CPU reference processes had an 8 GiB address-space cap each.
The [method notes](../../../research/electromagnetic/METHOD.md) define units,
geometry and signed metrics.
