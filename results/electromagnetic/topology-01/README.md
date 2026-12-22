# Phase 5 · Changing the number of conducting boundaries

[Interactive comparison](report.html) · [Study protocol](../../../research/electromagnetic/TOPOLOGY.md) · [Reproduction](../../../scripts/campaigns/electromagnetic/README.md#multiple-conductors)

## Main finding

**A six-body enclosure with 0.10 rim gaps led both objectives.**
At 20³ points and 48 frequencies, its mean density was **−0.10208603**
in ℏc/L⁴. The magnitude was **5.10×** that of the best tested pair,
**8.64×** the matched Phase 4 winner and **8.80×** the matched flat pair.
The least mean null stress was **−0.16435327**, or **4.22×** the
magnitude for parallel flat plates. All 8,000 sampled midpoints had
negative density, yielding an integrated negative magnitude of
0.00275632 ℏc/L. The model describes a prescribed region in a stationary
vacuum. It supplies no evidence for a complete-ray violation or propulsion.

This design arose in a **fixed follow-up** after two searches favored
lateral walls. It consists of two squares of side √6.28 at z = ±0.5,
two 2.6 × 0.8 side walls at x = ±0.5 and two 0.8 × 0.8 end walls
at y = ±0.5. All are centered in their planes. The unconnected faces
leave openings around the rims. Their areas add to 18. The central
cube has side 0.30 and the closest surface is 0.35 away.
The shortest rim gap is a tenth of the opposing-face spacing.
Keeping each conductor a full unit away from every other one
would exclude this configuration.

The best two-body follow-up was a pair of identical compact
depressions of radius 0.55 and depth 0.135 each, with profile
parameter q = 2. Its mean density was −0.02001624, with a least
mean null stress of −0.03648162. The strongest two-body null
stress was still the flat pair. The two leaders are both on a
boundary of a sweep, at the smallest gap and largest total depth
respectively. The question of outperforming **any** two-sheet
configuration remains open.

## Two independent evolutionary searches

We ran 256 proposals for mean density (A) and 256 for least mean null
stress (B). These are separate MAP-Elites archives with different seeds
and selection pressures. Both include seven common anchors. The two
searches sampled the same families. Each had a 32-member initial batch
and seven subsequent batches. The archive had 61 occupied cells for A
and 60 for B. The discrepancy rule retained 210 and 196 contenders
respectively. Across both campaigns, 45 mutations added a body and
76 removed one. All inputs are available even if displaced from a cell.

Both searches favored a channel formed from two main plates and two
side walls. A165 led A on its fine density checks (−0.04792577).
B196 led B on fine null stress (−0.09968021). After pooling finalists,
B supplied **both** leaders. The screened density leader B192 lost
to B100 under refinement. Close ranks are provisional. Selection and
the mesh rules are documented in the [protocol](../../../research/electromagnetic/TOPOLOGY.md#solver-and-selection).

| Main run · 20³ probes | Bodies | Mean density | Least mean null stress |
| --- | ---: | ---: | ---: |
| Flat | 2 | −0.01160257 | −0.03893049 |
| Trial 14020 | 2 | −0.01181123 | −0.03513006 |
| A106 | 2 | −0.01768502 | −0.02475328 |
| B100 | 4 | −0.04847515 | −0.09764192 |
| B196 | 4 | −0.04652756 | −0.10004947 |

B100 has a total depression depth of 0.00204, side walls of height 0.76
and length 2.14737, and wall distances of 0.50018 and 0.50016 from the
center. B196 has a total depth of 0.01175 and shorter side walls of
length 1.50726. The target rule used 10,000 faces for the plate controls
and A106, 10,336 for B100 and 9,764 for B196. Trial 14020 is recomputed
on the same rule as the new designs. Its earlier Phase 4 value used
12,544 faces.

### Results by family

Each entry is the best screen score within the indicated family, including
the fixed controls. Columns may refer to different designs. These data
show where promising shapes came from. They do not establish an ordering
under refinement. The families received different numbers of trials
and had different attainable clearances.

| Family | Requests | Mean density | Least mean null stress |
| --- | ---: | ---: | ---: |
| Spline pairs | 6 | −0.011949 | −0.038909 |
| Compact dishes | 46 | −0.017594 | −0.038670 |
| Plates with one or two walls | 160 | −0.046790 | −0.097505 |
| Triangular enclosures | 19 | −0.015837 | −0.029801 |
| Open boxes | 34 | −0.000957 | −0.001771 |
| Disjoint cube faces | 14 | −0.004824 | −0.006437 |
| Spherical sectors | 114 | +0.000046 | −0.004033 |
| Nested layers | 68 | −0.010122 | −0.028929 |
| Perforated layers | 76 | +0.000788 | −0.023766 |

## Why the apparent symmetry breaking changed

Phase 4 required a contact point at the upper center. That excluded
sharing a centered depression between sheets. In Phase 5, a minimum
clearance of 0.35 suffices. The common unit gap persists at the edges.
Swapping sheets preserved both mean scores in the screen to the
2 × 10⁻¹⁰ check tolerance. For every comparison below, 46 cells per
side, 10³ midpoints and 32 frequency nodes were held fixed.

| Split of total depth | Phase 4 spline | Centered compact dish | Offset dish |
| --- | ---: | ---: | ---: |
| 100 / 0 | −0.01180051 | −0.01302691 | −0.01088776 |
| 75 / 25 | −0.01191236 | −0.01321558 | −0.01089709 |
| 50 / 50 | −0.01194944 | −0.01327814 | −0.01090018 |

Splitting the previous winning net equally improved the magnitude by
1.26%. In the [isolated calculations](contributions.csv), the separate
sheet means summed to −0.00070432 for the one-sided shape and
−0.00085969 for the split. The interaction became slightly less
negative, changing from −0.01109618 to −0.01108975. That canceled
4.14% of the isolated change. The equal split also led the centered
compact comparison by 1.93%. With an offset that keeps both sheets
at exact clearance, the advantage shrank to 0.11%. This small
difference needs an independent check. The offset also changes the
position and width, so it cannot isolate the clearance effect alone.

With a single compact depression at the reference depth 0.034,
radius 0.95 and central curvature 0.145, the mean was −0.01302691.
Varying one physical parameter at a time gave the following fine means.

| Parameter varied | Settings | Mean density in the same order |
| --- | --- | --- |
| Depth | 0.02, 0.05, 0.08 | −0.01274556, −0.01324780, −0.01343535 |
| Support radius | 0.60, 0.80, 1.15 | −0.01398966, −0.01340884, −0.01272615 |
| Curvature | 0.04, 0.22, 0.28 | −0.01272218, −0.01324955, −0.01343080 |

The preferred direction in these small sweeps was deeper, narrower
and more sharply curved. None of the three one-dimensional sweeps
establishes an optimum. The [full scores](scores.csv) include
the corresponding null projections, negative magnitudes and volumes.

## Follow-up · placement, end walls and stronger pairs

The [51 fixed controls](channel/layouts.json) were chosen after looking
at the main screen. The follow-up included 18 combinations of body
count and gap, seven lateral offsets, six wall lengths and 20 centered
pairs. The latter broadened the radius and depth range to avoid a
comparison against weak two-body references.

| Follow-up · 20³ midpoints | Minimum gap | Mean density | Least mean null stress |
| --- | ---: | ---: | ---: |
| Two equal depressions | 1.00 | −0.02001624 | −0.03648162 |
| Four faces, remote walls | 1.00 | −0.01084860 | −0.03343464 |
| Four faces | 0.12 | −0.04783736 | −0.09454533 |
| Five faces | 0.12 | −0.06815273 | −0.12086424 |
| Six faces | 0.12 | −0.08928014 | −0.14725032 |
| Six faces | 0.10 | −0.10208603 | −0.16435327 |

At fixed 0.12 rim gap, adding the first and then the second end face
increased the density magnitude by about 0.0203 and 0.0211. To hold
total area fixed, the main plates shrink with each addition. When the
four-body side walls moved outward to a unit gap, the magnitude dropped
below the flat-pair value. That control kept the plate dimensions and
wall sizes fixed. It changes the distance of the walls from the cube
as well as their distance from the rims. It tests a particular placement,
without ruling out all widely separated layouts.

On the [fine grid](channel/scores.csv), increasing the gap to 0.30
made the four-, five- and six-body means **positive**. At the smallest
gap the three corresponding means were −0.05384, −0.07720 and
−0.10147. In this series, changing the rim gap shortens the vertical
walls, reduces any end faces and reallocates material to the main plates.
The sign change cannot be attributed to gap alone.

### Why the six-face result is negative

On the same fine meshes, the individual terms for the six-body leader
were +0.00055014 per horizontal plate, +0.01383898 per side wall and
+0.00793242 per end wall. The [sum of isolated contributions](channel/contributions.csv)
was **+0.04464308**. The residual when all surfaces interact was
**−0.14610877**, bringing the full density to **−0.10146570**.
This residual includes every scattering order. It does not isolate a
six-body irreducible term. The two-dish comparison differed in sign
structure. The isolated dishes summed to −0.01029656 and the
interaction added −0.00969038.

The earlier [closed unit cube](../quadrature-01/README.md#independent-finite-geometry-reference)
is useful context. Its mean was even more negative under a different
constraint set. It has welded edges, area 6, no access gaps and a 4³
target grid. Its image sum cannot validate the open six-body result.
The present leader is specific to the separated, area-18 comparison.

## Numerical reliability

The leading six-body design and two-dish comparator kept their order
on **all eleven matched rules**. The magnitude ratio ranged from 4.95
to 5.27. The density advantage ranged from 0.07882 to 0.08568,
a spread of 0.00687 against a target-grid difference of 0.08207.
This is the observed sensitivity across the tested rules. It is not
a bound on a shared systematic error. The null-stress advantage over
the flat pair persisted across their five common rules, with magnitude
ratios from 4.12 to 4.35.

| Check | Six faces | Two dishes | Six-face least mean null |
| --- | ---: | ---: | ---: |
| 46 cells, 10³, order 32 | −0.10146570 | −0.01998694 | −0.16357217 |
| 50 cells, 10³, order 32 | −0.10200749 | −0.01999519 | −0.16424119 |
| 54 cells, 10³, order 32 | −0.10245753 | −0.02000178 | −0.16480266 |
| 50 cells redistributed, 10³, order 32 | −0.10345492 | −0.02000546 | −0.16599983 |
| 50 cells, 10³, order and cutoff 48 | −0.10200750 | −0.01999515 | −0.16424119 |
| 50 cells, 20³, order and cutoff 48 | −0.10208603 | −0.02001624 | −0.16435327 |
| BDM1 refined, 10³, order 32 | −0.10574730 | −0.02006396 | −0.16989450 |

The [mesh-only study](resolution/scores.csv) held the target grid and
frequency rule fixed. The six-body mesh grew from 8,272 through 9,968
to 11,516 triangles. Its signed mean changed by 0.534% and 0.441%.
The two-body steps were 0.041% and 0.033%. All four layouts passed the
2% successive-step criterion. On the 50-cell geometry, increasing
frequency order and cutoff changed the six-body density by less than
0.00001%, then doubling the spatial grid changed it by 0.077%.

Redistributing nodes toward the rims shifted the six-body mean by
1.42%. The finer BDM1 estimate used 3,588 faces and differed by
3.7% from the standard 50-cell, 10³ mean. It used the same Green
function and panel quadrature. This supports a large difference between
the layouts. The absolute density still has several-percent method
sensitivity. Extra digits in the tables are for reproduction.
A fully independent calculation for disconnected open PEC surfaces
remains outstanding.

## Evidence and reproduction

Runs completed on 2026-12-22 in FP64 on two H100s. Use the
[launcher and export commands](../../../scripts/campaigns/electromagnetic/README.md#multiple-conductors)
and the [layout and sampling definitions](../../../research/electromagnetic/TOPOLOGY.md).
The active attempts occupied about 0.755 allocated GPU-hours, including
0.684 in field evaluations. Elapsed time including gaps between launches
was 23 minutes 50 seconds. Peak sampled usage was 17,383 MiB on the
busier card. The three-body pointwise calibration differed from the
cluster CPU by at most 1.14 × 10⁻¹⁵ over both devices and both bases.

| Run | Revisions | Field solves | Evidence |
| --- | --- | ---: | --- |
| topology-01 | `302e397`, `fc56d9d` | 641 | [Settings](summary.json) · [Layouts](layouts.json) · [Archives](archives.json) · [Scores](scores.csv) · [Isolation](contributions.csv) |
| channel-01 | `88176fa` | 153 | [Settings](channel/summary.json) · [Layouts](channel/layouts.json) · [Scores](channel/scores.csv) · [Isolation](channel/contributions.csv) |
| resolution-01 | `fa3fb10` | 20 | [Settings](resolution/summary.json) · [Layouts](resolution/layouts.json) · [Scores](resolution/scores.csv) |

The searches used seeds 510041 and 510088. The main table contains
649 requests, eight served by shared cache keys. Three attempts
stopped at the single-conductor 4,096-face guard. Raising this limit
to 4,232 for the isolated sheet preserved the paired mesh. All
612 completed solves were recovered. The two follow-ups were fixed
experiments. All three archives passed cache replay on the cluster.

## Next experiments

1. Reproduce the six surfaces with an independent open-boundary
   calculation. Compare finite conductivity, wall thickness and rounded
   edges at a fixed accessible aperture.
2. Vary wall height, span and position independently with strict,
   matched inter-body gaps. Include broader two-sheet profiles,
   and evolve the six-face family for each objective separately.
3. Before allowing topology mutations from [implicit solids](../../../src/casimir_search/em/levelset.py),
   enforce feature size, area and full-surface clearance after remeshing.
   The prototype passed geometry tests and was excluded from these scores.
