# Electromagnetic solver status

Updated 2026-12-22. [Project status](../../STATUS.md) · [Campaign](../../scripts/campaigns/electromagnetic/README.md) · [Equations](METHOD.md) · [Map viewer](../../results/electromagnetic/compare.html)

## Light propagation

**light-01 completed from 068be73.** [Measurements](../../results/electromagnetic/light-01/README.md) · [Interactive comparison](../../results/electromagnetic/light-01/report.html) · [Manifest](../../results/electromagnetic/light-01/manifest.json) · [Open checks](../../results/electromagnetic/light-01/open.json)

A 121.59 nm ideal repeating pitch gave a local phase advance of
5.90 × 10⁻⁴⁴ s and a net delay of 2.99 × 10⁻⁴⁴ s per period. Both
finite models agree on a delay, with unresolved local magnitudes.
All four classical pulse peaks arrived later than in free vacuum.
No evidence for faster-than-light information transfer.

CPU light-rays-01, light-beam-01, light-pitch-01, light-pulse-01,
light-check-02 and light-open-01 completed. Preserve light-check-01
for the relative quadrature tolerance failure. Portable data
a8fbb1e and 196671a. No GPU launches. Next check the conditional
phase ceiling independently and resolve the finite corrugations
with a conforming mesh.

## Smooth tunnels

**tunnels-01 completed from 1fa99e3.** [Measurements](../../results/electromagnetic/tunnels-01/README.md) · [Interactive trajectory map](../../results/electromagnetic/tunnels-01/report.html) · [Fits](../../results/electromagnetic/tunnels-01/fits.csv) · [Run record](../../results/electromagnetic/tunnels-01/manifest.json)

In an ideal periodic guide C reached 1.001343 at a 10 nJ/m² floor.
A different, 2% modulation in a 32-period open PEC tunnel gave 2.21.
The added pitches match the periodic prediction within 0.4%, with a
large positive contribution from the ends. Independent volume and
surface estimates still disagree on the finite ratio. The Al ripple
lost the negative interval. No negative complete ray survived checks.

CPU tunnel-grid-01, tunnel-pair-01, tunnel-modes-01, tunnel-weak-01,
tunnel-limit-01, tunnel-coated-01 and tunnel-ends-01 complete. GPU
tunnel-search-01, tunnel-refine-01 and tunnel-twist-01 complete in
268 manifest seconds per card. Allocation closed. Portable measurements
1f51eb7 and 044fb17. Next check the curvature coefficients analytically
and resolve the entrances on a conforming independent mesh.

## Accessible null stress

**passages-01 complete from abba4d6.** [Report](../../results/electromagnetic/passages-01/README.md) · [Interactive cutaway](../../results/electromagnetic/passages-01/report.html) · [Five leaderboards](../../results/electromagnetic/passages-01/leaders.csv) · [Run record](../../results/electromagnetic/passages-01/manifest.json)

Both formulations find a negative central interval at 80 nm aperture.
The drilled sphere leads the 100 nm average at −0.43 to −0.51 J/m³.
The strongest local profiles have unresolved ordering. Every complete
axial integral is positive at zero temperature. Chaining to 64 cells
adds separated negative intervals and larger positive contributions.

CPU passage-scan-01, passage-chains-01, passage-evolve-01,
passage-check-01, passage-limit-01, passage-area-01 and passage-peak-01
completed. GPU passage-surface-01, passage-de-01 and passage-field-01
completed in 136 manifest seconds per card. Allocation closed. The
archive retains the initial periodic endpoint estimates alongside the
wrapped correction. The next comparison should reduce interface
staircasing and integrate off-axis rays at fixed clearance.

## Whole-device optimization

**devices-01 complete from 5445656.** [Report](../../results/electromagnetic/devices-01/README.md) · [Interactive comparison](../../results/electromagnetic/devices-01/report.html) · [Leaderboards](../../results/electromagnetic/devices-01/leaders.csv) · [Run record](../../results/electromagnetic/devices-01/manifest.json)

The three supplied independent sphere magnitudes reproduce as 2.05855,
2.14582 and 2.82287 mJ/m³. The strongest 300 K separate-shell FCC
projection at fixed 50 nm gap gives −2.9270 mJ/m³ in selected 140 nm
cores. It gains about 3% over the best tested periodic sphere by packing
more cells. Retain the 34 and 35 nm nominal walls together. A measured
planar film fit with a modeled 2 nm oxide gives −1.6705 versus −1.6251
mJ/m³ for paired independent freeform and spherical cells.

A separate connected Al block with 335 nm spherical voids, 34 nm webs
and 123.67 nm cores gives −5.6546 mJ/m³ at about 1204 kg Al/m³. Coupling
weakens its magnitude by 0.99%. No negative total energy is inferred.

CPU device-check-01, device-search-01, device-final-02, device-audit-01,
device-material-02, device-array-01, device-coating-01, device-web-01 and
device-web-check-01 completed. The control-only rerun and rejected
longitudinal approximation remain recorded. GPU device-lattice-01,
device-cells-01 and device-free-01 finished 543 cases in 195 seconds
per card. Both cards returned to idle. The allocation is closed. Next
check coated connected voids at matched metal mass and minimum thickness
using measured process-specific optical data.

## Cellular structures

[Results](../../results/electromagnetic/cells-01/README.md) · [3D dashboard](../../results/electromagnetic/cells-01/report.html) · [Device projections](../../results/electromagnetic/cells-01/devices.csv)

**cells-01 complete for the screened grid.** At 300 K a 500 nm Al
chamber with 50 nm walls has a modeled −0.100114 J/m³ central mean
at 150 nm diameter. Increasing the mask to 300 nm gives +0.088421.
The smaller cores of a projected 1 m FCC array sum to −0.911 mJ,
excluding the rest of the device. Ideal closed cells scale linearly.
Openings weakened central negativity in all nine tested networks.

cellular-01 retained 36 cases and three failed attempts at a disordered
pair. cellular-02 completed 62 corrected cases. cell-cpu-01 added 60.
Both cards are idle. The manifests total 90 active seconds per card,
0.050 GPU-hours. The allocation has ended. irregular-01 and irregular-02
added 36 source checks. Keep the failed meshes and partial export.

laminates-01, voids-01, void-check-01, nitride-01, assemblies-01 and
exterior-01 finished. The 1,575-design grid gave 196 nondominated
entries. The next check is a coupled 3D pair with measured optical
data, oxide and supports. Full apparatus energy remains open.

## Variable clearance and accessible energy

[Results](../../results/electromagnetic/clearance-01/README.md) · [Interactive explorer](../../results/electromagnetic/clearance-01/report.html) · [Artifact checks](../../results/electromagnetic/clearance-01/floor.csv)

Completed clearance-01, transition-01, capacity-01, threshold-01 and
profiles-01. The ideal cube mean is unbounded below as clearance
vanishes. At positive clearance the new distance bound flags 13
underresolved GPU cases. In the hollow layer at h=0.20, a=0.490 beats
both endpoint designs by over 5%. interior-02 and interior-audit-01
agree. Preserve the failed interior-01. dipole-cross-01 and bound-01
passed. The small-body sign changes at h≈0.266444575.

gap-01 and gap-check-01 finished 288 cases in 411 recorded seconds
per GPU. No jobs remain. plates-01, bulk-01, thermal-01 and physical-01
show that material and temperature alter the ranking. The tested
room-temperature metal cases have positive means. Resolve h≤0.10
freeform and h≤0.15 bowl disagreements before expanding topology.

## Strong hollow shell and convexity

CPU pressure-01 and family-01 certified 20.57991% on removal, 19.53359%
on halving and a positive derivative across all feasible concentric layers
at the original clearance. Both interval replays matched byte for byte.
Scaled strong-02 supersedes overflow in strong-01. The dipole sign
transition in green-01 lies between 1.356896909 and 1.356896910.
All 90 cases of convex-01 and bowl-01 passed replay. Both Maxwell
formulations favor a recess for the open bowl. All eleven convex controls
had positive sampled gradients. General convex optimality remains open.
The 220 seconds per GPU allocation is closed. Next vary clearance.

## Uniform-offset principle

[Report](../../results/electromagnetic/gradient-01/README.md) · [Boundary atlas](../../results/electromagnetic/gradient-01/report.html) · [Shape derivative](../../research/electromagnetic/OFFSET.md) · [Sign certificate](../../research/electromagnetic/HOLLOW.md) · [Lower bound](../../research/electromagnetic/MULTIPLIER.md)

**The uniform offset fails for a hollow target.** The computer-assisted
sign proof shows that shrinking the inner conductor improves the mean
even without a topology change. Removing it changes −0.269311 to
−0.272236 for the same connected spherical layer. A filled ball has a
positive first derivative for every nonzero outward normal velocity.

CPU `annulus-01` and `hollow-01` and the two-card `gradient-01`,
`currents-01` and `multiplier-01` runs finished. The 70 GPU cases
used 0.156 allocated GPU-hours. No jobs remain. All nine original
targets have positive sampled current gradients. The current method
recovered all 98 bump signs. Keep the failed source traces at curvature
joins. The cube lower estimate tightened from −1.656 to −1.050 with
uncertified numerical integration. Next audit the spherical sign and
test convex targets and single connected shells separately.

## Clearance-matched shells

[Report](../../results/electromagnetic/shells-01/README.md) · [Interactive map](../../results/electromagnetic/shells-01/report.html) · [Operator comparison](../../research/electromagnetic/ENCLOSURES.md)

Completed `controls-01` and `limits-01` on CPU. All nine two-GPU runs from
`shells-01` through `local-01` passed field replay, covering 2,816 solves
and 0.580 GPU-hours. No jobs remain. At fixed 0.30 L cube, the uniform
offset is still the leader at approximately −0.471. The n=22 source estimate
is −0.470915. The n=18 mesh gives −0.467496. No challenger survived
paired checks in `bridges-01`. One 0.10 L seam comparison is unresolved.
Keep the failed electric dipole control and the 0.01 L seam diagnostic.

`check-01` and `local-01` found a positive cost for every sampled outward
bump. `free-01` and `targets-01` screened 1,512 proposals. At equal
volume, sphere leads on mean energy and ellipsoid on null violation.
The earlier operator estimate near −1.66 is superseded by the
comparison above. Global optimality for the cube remains open.

## Phase 6

[Report](../../results/electromagnetic/mechanism-01/README.md) · [Explorer](../../results/electromagnetic/mechanism-01/report.html)

All eight GPU runs through `focus-01` and CPU run `closed-01` finished.
The archive passed replay after fixing cache-hit accounting. Adjacent pairs
dominate. Higher orders offset 11–13% of the pair magnitude. Count gains
beyond six are unresolved. Keep the 0.01 seam diagnostic. Comparing
−0.18827 against −0.19874 shows residual disagreement after edge refinement.
The 18 L² equality series is complete.

## Phase 5

**All three runs completed.** [Report](../../results/electromagnetic/topology-01/README.md) ·
[Interactive comparison](../../results/electromagnetic/topology-01/report.html) ·
[Protocol](../../research/electromagnetic/TOPOLOGY.md) ·
[Paired checks](../../results/electromagnetic/topology-01/resolution/scores.csv)

- `topology-01` completed 641 distinct solves. Campaign A minimized
  mean density and B minimized least mean null stress. Both favored
  four bodies. The old center-contact requirement had excluded a
  symmetric split that improved on the Phase 4 net by 1.26% on the
  fine mesh. A single-body face-limit fix recovered 612 cached solves.
- `channel-01` completed 153 solves. The six-body layout with 0.10
  rim gaps led both objectives. Its density magnitude was 5.10 times
  that of the strongest tested pair. A four-body control with strict
  unit separation lost its advantage.
- `resolution-01` completed 20 paired checks. The final mesh-only
  step changed the six-body mean by 0.44%. The second current basis
  gave a value about 3.7% more negative. Check the separated rims
  using a different kernel implementation before inferring an absolute
  limit. The level-set prototype has geometry tests only.

Both H100s returned to idle. The 814 field solves took 0.755 allocated
GPU-hours across attempts. No jobs remain active.

## Phase 4 evolution

[Results and next experiments](../../results/electromagnetic/evolve-01/README.md) ·
[Interactive maps and search history](../../results/electromagnetic/evolve-01/report.html) ·
[Ranking tables](../../results/electromagnetic/evolve-01/leaderboards.csv) ·
[Method](METHOD.md#evolution-of-two-sheets)

Run `evolve-01` completed all five stages. Both scrambles settled near
a depression of depth 0.034 in the lower sheet with the upper sheet
flat. The projected widths of the two sheets adjust independently as
their smooth areas remain fixed. All five stage E finalists remain
numerically close. Keep the extra cross-check and Phase 3 controls.

- The 32-case gate passed. Across the 60 refined geometries, the
  4,096-face top five had zero overlap with the fine top five.
  The 9,216-face and 12,544-face lists agreed on all five. Avoid
  selecting a single coarse winner within this narrow basin.
- The final 48-node mean for trial 14020 was −0.01182124342.
  The [paired differences](../../results/electromagnetic/evolve-01/comparisons.csv)
  support an advantage over flat plates, but the improvement over
  Phase 3 remains unresolved. Flat plates led the null-stress score.
- [Isolation tests](../../results/electromagnetic/evolve-01/contributions.csv)
  show 97.9–99.6% cancellation of the change in the lower sheet between
  the two depths. A different linear current space and assembly method
  shifted the small residual. Both methods share the Green function and
  panel integration. Prioritize a separate open-boundary solver and
  re-ranking close proposals before expanding to additional bodies.
- The first perturbation write failed when it matched five results
  to eight rows. Commit `15bfa73` corrected the
  alignment and resumed from cached evidence. The archived results
  include both perturbation signs and timing for all attempts.
- Exact CPU replay differed across machines at trial 18. The archived
  [coefficient array](../../results/electromagnetic/evolve-01/screened.npz)
  preserves every input and allows direct validation against the original
  cache keys.

## Phase 3 independent sheets

[Full results](../../results/electromagnetic/deform-01/README.md) ·
[Interactive explorer](../../results/electromagnetic/deform-01/report.html) ·
[Inputs and equations](METHOD.md#independent-sheets) ·
[Reproduction](../../scripts/campaigns/electromagnetic/README.md#independent-sheet-comparisons)

All stages completed. No GPU or CPU jobs remain. No optimizer was run.

- `waves-01` finished 24 CPU interaction and force solves. The one-period
  squares reached 76% and 78% of the respective periodic mixed coefficients
  at smaller amplitude on the last mesh. Finite-width convergence is open.
- `deform-01` passed five pointwise CPU comparisons and 121 CPU/device
  comparisons. All six archived mirror means were recovered. The two
  independent meshes can carry different numbers of unknowns. Tests check
  local stress divergence, force balance, reflection and order invariance.
- [The 37 original designs](../../results/electromagnetic/deform-01/leaders.csv)
  comprise flat plates and 12 deformation families at three heights.
  The three asymmetric refinement controls moved less than 0.6% on each
  of the last two mean-density steps. The idle guard stopped the transition
  to fine cases once. All subsequent launches used the same deadline.
- [Extra depth tests](../../results/electromagnetic/deform-01/extended.csv)
  brought the comparison to 45. The 0.03 depression led both energy
  scores. Its gain against flat changed from 1.747% to 1.768% when
  increasing sampling from 10³ to 20³ on the finest graded surface.
  About 82% of the isolated sheet's change cancels with the interaction.
  The field calculation needs an independent check of that isolated term.
- [Screening tests](../../results/electromagnetic/deform-01/holdout.csv)
  support 4,096 faces for these inputs, with about 0.93 seconds per H100.
  The 2,304-face screen loses the 0.03 versus 0.04 ordering. Keep both
  depths as controls. The best null-stress geometry remains flat.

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
