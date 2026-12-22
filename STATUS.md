# CasimirSearch progress

Updated 2026-12-22. [Research objective and formulation](README.md) ·
[Repository map](MAP.md) · [3D study log](research/shapes_3d/STATUS.md)

## Beyond electromagnetism

Three independent branches from 9df27dd. Cluster controls
fermions/landau-cpu-01, fermions/landau-gpu-01 and limits/force-01
finished on e2c1cfc. All 48 independent zero-temperature comparisons
passed. 13,464 FP64 cases on one H100. No inference about unbounded
space from the compact spectrum.
fermions/flat-01 and ym/cpu-01 completed on 7e3707a. ym/probe-01
stopped before compiling the CUDA module because of a non-ASCII
comment under the cluster locale. Keep this failure. ym/probe-02 passed with the revised source on fdda808. Maximum
CPU to GPU error 3.56e-15, 48 measurements per pilot chain.
ym/walls-01 completed 12,800 configurations and ym/flux-01 finished
5,632 measurements on a1414c6. Cold and hot starts both show a
negative midpoint estimator at R=T=4. An unsmeared square must
give zero by symmetry. ym/audit-01 completed
3,328 measurements across three source widths on 89a22da.
ym/pack-01 and ym/reduce-01 passed on ad2bfcf. Portable evidence
8a46e6c. ym/checks-01 on 2228c62 completed. The exterior sign is
unresolved in the reference measurement. The mirror series cannot
identify a mass. Evidence aa55a5e. ym/ward-01 completed on 9477def.
[Link checks](results/ym/flux-01/identity.csv) and [force comparison](results/ym/flux-01/force.csv)
are archived in a4c58af. Research stopped at the user's request. No
jobs remain queued or running. The static limit is unresolved.

## Light propagation

**light-01 completed from 068be73.** [Measurements](results/electromagnetic/light-01/README.md) · [Interactive comparison](results/electromagnetic/light-01/report.html) · [Manifest](results/electromagnetic/light-01/manifest.json) · [Open checks](results/electromagnetic/light-01/open.json)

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

**tunnels-01 completed from 1fa99e3.** [Measurements](results/electromagnetic/tunnels-01/README.md) · [Interactive trajectory map](results/electromagnetic/tunnels-01/report.html) · [Fits](results/electromagnetic/tunnels-01/fits.csv) · [Run record](results/electromagnetic/tunnels-01/manifest.json)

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

**passages-01 complete from abba4d6.** [Report](results/electromagnetic/passages-01/README.md) · [Interactive cutaway](results/electromagnetic/passages-01/report.html) · [Five leaderboards](results/electromagnetic/passages-01/leaders.csv) · [Run record](results/electromagnetic/passages-01/manifest.json)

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

**devices-01 complete from 5445656.** [Report](results/electromagnetic/devices-01/README.md) · [Interactive comparison](results/electromagnetic/devices-01/report.html) · [Leaderboards](results/electromagnetic/devices-01/leaders.csv) · [Run record](results/electromagnetic/devices-01/manifest.json)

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

[Results](results/electromagnetic/cells-01/README.md) · [3D dashboard](results/electromagnetic/cells-01/report.html) · [Device projections](results/electromagnetic/cells-01/devices.csv)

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

[Results](results/electromagnetic/clearance-01/README.md) · [Interactive explorer](results/electromagnetic/clearance-01/report.html) · [Artifact checks](results/electromagnetic/clearance-01/floor.csv)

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

[Report](results/electromagnetic/gradient-01/README.md) · [Boundary atlas](results/electromagnetic/gradient-01/report.html) · [Shape derivative](research/electromagnetic/OFFSET.md) · [Sign certificate](research/electromagnetic/HOLLOW.md) · [Lower bound](research/electromagnetic/MULTIPLIER.md)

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

[Report](results/electromagnetic/shells-01/README.md) · [Interactive map](results/electromagnetic/shells-01/report.html) · [Operator comparison](research/electromagnetic/ENCLOSURES.md)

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

[Report](results/electromagnetic/mechanism-01/README.md) · [Explorer](results/electromagnetic/mechanism-01/report.html)

All eight GPU runs through `focus-01` and CPU run `closed-01` finished.
The archive passed replay after fixing cache-hit accounting. Adjacent pairs
dominate. Higher orders offset 11–13% of the pair magnitude. Count gains
beyond six are unresolved. Keep the 0.01 seam diagnostic. Comparing
−0.18827 against −0.19874 shows residual disagreement after edge refinement.
The 18 L² equality series is complete.

## Phase 5

**All three runs completed.** [Report](results/electromagnetic/topology-01/README.md) ·
[Interactive comparison](results/electromagnetic/topology-01/report.html) ·
[Protocol](research/electromagnetic/TOPOLOGY.md) ·
[Paired checks](results/electromagnetic/topology-01/resolution/scores.csv)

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

## Research objectives

| Objective | Status | Next test |
| --- | --- | --- |
| Negative vacuum energy density | Six separated faces gave −0.10208603. This is 5.10× the magnitude for the best tested pair in the same 0.30 cube. | Check the open seams independently and fix the separation convention before expanding the search. |
| Null energy condition violation | The six-body design led at −0.16435327, 4.22× the flat pair magnitude. | Test other directions and complete rays through actual openings separately. |
| Spatial scalability | The eleven Phase 5 target-grid layouts had negative density at all 8,000 sampled midpoints. | Vary target size while controlling clearance. |

## Phase 4

**Run `evolve-01` completed.** [Research report](results/electromagnetic/evolve-01/README.md) ·
[Interactive dashboard](results/electromagnetic/evolve-01/report.html) ·
[Leaderboards](results/electromagnetic/evolve-01/leaderboards.csv) ·
[Paired comparisons](results/electromagnetic/evolve-01/comparisons.csv) ·
[Geometry archive](results/electromagnetic/evolve-01/coefficients.json).

The two H100s completed 16,380 distinct solves including the 32-case gate,
10 controls, 16,096 proposals, two meshes for 60 geometries, the five
finalists and three paired controls, plus ten local perturbations.
A checkpoint alignment fix recovered the final stage. No jobs remain active.

Both scrambles found a shallow depression facing a flat sheet. Trial
14020 gave −0.01182124342 at 20³ points and 48 frequency nodes. The
[second current basis](src/casimir_search/bdm.py) confirmed the advantage
over flat plates and changed the sign of the smaller Phase 3 comparison
on its coarse mesh. Keep all near-ties. The 4,096-face ranking passed on
the holdout but changed within the leading group. Re-rank a broader sample
at 9,216 faces or higher and check the isolated-sheet contribution before
expanding to more bodies and topology changes.

## Phase 3

**Runs `deform-01` and `waves-01` completed.** [Results](results/electromagnetic/deform-01/README.md) ·
[Interactive rankings](results/electromagnetic/deform-01/report.html) ·
[Separate leaderboards](results/electromagnetic/deform-01/extended.csv) ·
[Cost projections](results/electromagnetic/deform-01/costs.csv).
All CPU and device workers have stopped. No electromagnetic optimizer ran.

- Independent sheets with 25 coefficients each reproduced the Phase 2
  mirror results. All 45 signed means changed by less than 2% on the
  last mesh step. The separate one-period force comparison shows a
  significant finite-domain discrepancy.
- A 0.03-deep depression opposite a flat sheet gave a **1.77% more
  negative mean** on the 20³ grid. Flat plates gave stronger null stress
  violation. The difference between depths 0.03 and 0.04 is unresolved.
- The [additional depth checks](results/electromagnetic/deform-01/holdout.csv)
  exposed a wrong winner and a reversal against flat at 2,304 faces.
  At 4,096 faces the three top-five sets and winners agreed with the
  12,544-face calculations. Future screens should use 4,096 faces.

## Phase 2

**Run `quadrature-01` completed.** [Results](results/electromagnetic/quadrature-01/README.md) ·
[Interactive report](results/electromagnetic/quadrature-01/report.html) ·
[Study log](research/electromagnetic/STATUS.md). The cluster finished
235 FP64 solves and eight boundary scans. No jobs remain active.
The original [convergence study](results/electromagnetic/convergence-01/README.md)
documented the 4,000-face failure.

| Geometry | 2,000 → 4,000, original quadrature | 2,000 → 4,000, revised quadrature | 9,216 → 12,544, revised and graded |
| --- | ---: | ---: | ---: |
| Flat plates | 5.79% | 4.99% | 0.13% |
| Original curved pair | 17.89% | 14.81% | 0.54% |
| Unit spherical shell | 0.41% | 0.42% | Not run |

The last two steps also meet the 2% mean criterion for both validation
pairs on uniform meshes. On an independent closed box the maximum
relative error was 0.046% over 64 probes. Open-rim errors and shape
changes can still affect the answer.

In the separate [matched benchmark](results/electromagnetic/quadrature-01/matched.csv),
flat plates had 6.67 times the magnitude of the negative signed mean
of one equal-area paraboloid pair. This is a fixed control comparison.
Phase 2 used prescribed shapes only.

## Phase 1

[Nine CPU maps](results/electromagnetic/compare.html) compare vacuum
density and null stress across meshes. The [refined shell and plate tests](results/electromagnetic/pec-refine-01/README.md)
reached about 1.2% difference from the smooth sphere center value and
8.7% from the infinite-plate limit. All CPU and GPU jobs finished.

The [two-device scalar pilot](results/shapes_3d/gpu-pilot-01/README.md)
completed in 52 seconds. The search used 1,246 evaluations. All 24 rechecks
confirmed the CPU finalist rankings. The [electromagnetic study](research/electromagnetic/STATUS.md)
comes before any larger optimizer run.
See the [study log](research/shapes_3d/STATUS.md) for run IDs and settings.

## Evidence and limits

- [Electromagnetic CPU checks](results/electromagnetic/pec-check-01/README.md)
  show appreciable mesh dependence. The curved pair's mean energy changes
  sign under refinement. These early meshes do not support a ranking.
- The [supplied study](results/shapes_3d/pilot/README.md) and CPU replay
  give an aligned ellipsoid mean 17.7% more negative than the height-tuned
  aligned spheres. This compares **minimal-coupling null stress** at fixed
  volume and clearance. Both shape parameters reached their allowed limits.
- A [second discretization](results/shapes_3d/cpu-check-01/README.md)
  reproduces the ranking. The conformal mean changes sign when the bodies
  interact. The pair terms alone suffice in the tested aligned geometry.
- The [aperture benchmark](research/apertures/STATUS.md) is a separate
  proposed cross-check. Its original inputs are still missing.

## Earlier multi-body questions

1. Compare two through six bodies under identical all-pairs clearance
   and bounding constraints. Test the six-face result with an independent
   field solver and finite material response.
2. Broaden the two-sheet controls beyond radial and spline depressions.
   For multiple bodies, evolve end-wall dimensions and aperture locations
   with an explicit minimum opening for access to the target.
3. Validate level-set remeshing, minimum feature thickness and continuous
   gap checks before scoring new topologies. No physical bound or
   global optimum has been established.
