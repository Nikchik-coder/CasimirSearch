# A shallow depression leads the two-sheet search

[Open the offline field explorer](report.html) · [Coefficients](coefficients.json) ·
[STL of trial 14020](stl/trial-14020.stl) · [All three rankings](leaderboards.csv) ·
[Paired comparisons](comparisons.csv)

Both optimization runs favored a single, nearly centered depression in one
sheet facing a flat sheet. **Trial 14020 gave the most negative mean on
the primary 20³ calculation.** Its central displacement is about 0.03399
times the minimum gap. Increasing the Phase 3 depth from 0.030 to this
neighborhood improved the numerical mean by 0.01943%. The advantage over
flat plates was 1.7880%.

**The advantage over flat plates survives the paired checks. The smaller
advantage over Phase 3 remains unresolved.** The second current basis
reversed that ordering on one mesh and reduced the margin on the other.
Retain all five finalists, the extra cross-check and the Phase 3 depression.
These comparisons identify a promising family in the static perfect-conductor
model. They establish neither a unique optimal depth nor a physical limit.

## Which score improves?

| Geometry | Mean density ↓ | Negative magnitude ↑ | Least mean null stress ↓ |
| --- | ---: | ---: | ---: |
| Flat pair | −0.01161359249 | 0.000313566997 | **−0.03895955568** |
| Phase 3, depth 0.03 | −0.01181894750 | 0.000319111583 | −0.03558602153 |
| Trial 14020 | **−0.01182124342** | **0.000319173572** | −0.03515717113 |

Each comparison uses the 12,544-face graded mesh, 48 Gauss nodes through
48 and 20³ target midpoints. Take the unit of length $L$ to be the
minimum gap. Density and stress use $\hbar c/L^4$ and integrated magnitude
uses $\hbar c/L$. All eight designs had negative density at every sampled
point, so the two energy objectives differ by sign and the volume
$0.027L^3$. This establishes the sampled sign only. On the full screen
16,095 of 16,106 designs had exclusively negative samples. The null-stress
score uses one common unit spatial direction per design. It measures a
different property and does not determine a complete-ray integral.

[The continuous geometry checks](constraints.csv) require area 9 on each
sheet, gap 1, minimum clearance 0.35 and a central cube of side 0.30.
The lower width of trial 14020 is 2.9996568165 and the upper width is 3.
They remain in the original 3 × 3 × 1.6 box. A smooth Bézier envelope
and point witnesses certify the geometric inequalities and contacts.
Area equality is numerical. The separation varies across the sheets.

## Search history

| Stage | Proposals or designs | Best trial on that stage's rule |
| --- | ---: | --- |
| Controls | 10 | 3, Phase 3 depression |
| A · Two Sobol scrambles | 4,096 | 2203 |
| B · Ten DE populations | 10,000 | 13816 |
| C · Four CMA-ES starts | 2,000 | 15955 |
| D · Two finer meshes | 50 + 10 controls and family leaders | 14012 at 12,544 faces and 10³ |
| E · Cross-checks | 5 + 3 controls | 14020 at 12,544 faces and 20³ |

The [two runs](history.csv) used seeds 410041 and 410088. Each had
8,048 proposals in addition to the ten shared controls. Each reserved
1,000 DE evaluations for every contact family. Both CMA-ES stages refined
the pocket and corner families. The 50 strongest screened proposals were
all pockets, 33 from DE and 17 from CMA-ES. At 12,544 faces and 10³ the
leaders by run were 15986 and 14012. Their lower central depths were both
within 0.00002 of 0.034. Of the [additional family leaders](refinement.csv),
corner, channel and ledge also approached this shape. The best
center-contact shapes stayed near flat. These searches share priors,
constraints and solver biases. Neither run rules out other optima.

### The holdout passed, then the ranking changed

On [32 unseen asymmetric inputs](holdout.csv) the screen and fine rule
agreed on all three top fives and winners. Spearman correlation was 1 for
each objective. Maximum scaled top-five errors were 0.198% on the energy
scores and 0.133% on null stress. The largest error scale exceeded the
eventual margin over the previous depression.

Among the 60 refined designs, mean rank correlation between screening and
fine fell to **0.473**, with **zero** top-five overlap. The 50 leading
screen means spanned only $2.14\times10^{-10}$. Trial 14020 was tenth
on the screen. A total of 1,139 screen scores lay within $10^{-8}$ of the
best, leaving many near-ties outside the refinement budget. The two
refinement meshes gave correlation 0.998 and agreed on the top five.
[All 60](shortlist.csv) remain available, including ambiguous results.
The 210-point [Pareto frontier](pareto.csv) applies to screening accuracy only.

## Numerical sensitivity

| Matched rule | Trial 14020 mean | Gain over flat | Gain over Phase 3 |
| --- | ---: | ---: | ---: |
| RWG 9,216 · 10³ | −0.01180524117 | +1.78047% | +0.01882% |
| RWG 12,544 · 10³ | −0.01181937164 | +1.76547% | +0.01767% |
| RWG 12,544 · 20³, Phase 3 | −0.01182128858 | +1.78799% | +0.01943% |
| RWG 12,544 · 20³, target | −0.01182124342 | +1.78800% | +0.01943% |
| RWG uniform, reversed diagonal | −0.01182114747 | +1.82688% | +0.02284% |
| BDM1 2,304 · 20³ | −0.01200460940 | +1.38762% | −0.01273% |
| BDM1 4,096 · 20³ | −0.01192771082 | +1.59097% | +0.00367% |

The [verification records](verification.csv) include two mesh spacings
and diagonal directions, two current spaces, isolated sheets and shape
perturbations. The Phase 3 rule reproduced the two earlier control means
of −0.01161363789 and −0.01181899269. Raising the frequency order and
cutoff together shifted the paired gain against the earlier depression
by only $2.8\times10^{-11}$. Changing connectivity and spacing together
moved it by $4.03\times10^{-7}$. The uniform mesh put the extra
cross-check trial 16031 first. Many designs are numerically indistinguishable.

For trial 14020 versus flat, the paired mean gain of
$2.077\times10^{-4}$ exceeded the summed changes of
$5.185\times10^{-5}$. Versus trial 3, the gain of
$2.296\times10^{-6}$ was smaller than the changes of
$4.570\times10^{-6}$. The linear-flux calculation (BDM1) used two
edge traces and a direct coupled solve. The main calculation used
Rao–Wilton–Glisson (RWG) currents and block factorization. The two
calculations share the Green function and panel quadrature. This is
a cross-check of discretization and solution methods. Fully independent
open-boundary validation remains outstanding.

### Why the margin is so small

The [isolated calculations](contributions.csv) allow a direct subtraction
within each basis. For trial 14020 minus Phase 3, the upper sheet stayed
flat. The lower sheet became more negative in isolation, but the
interaction term changed in the opposite direction.

| Basis and faces | Lower change | Interaction change | Net change | Fraction cancelled |
| --- | ---: | ---: | ---: | ---: |
| RWG 7,744 | −0.000121197 | +0.000118653 | −0.0000025435 | 97.90% |
| BDM1 4,096 | −0.000119167 | +0.000118729 | −0.0000004382 | 99.63% |

In contrast, cancellation against the flat baseline was 83.72% and 85.29%
respectively. The extra improvement from slightly increasing the depth
depends on resolving a much smaller residual.

All ten signed perturbations worsened the mean from their corresponding
unperturbed finalist on the target rule. They stayed numerically ahead of
the old depression on this rule. Trial 14020 moved to −0.01182110800
and −0.01182107236. The largest mean loss over the ten moves was
$4.01\times10^{-7}$. These five random directions do not establish
robustness to all manufacturing or geometric variations.

## Reproduction and limits

Use the [campaign instructions](../../../scripts/campaigns/electromagnetic/README.md#evolution-and-verification)
and [physical and numerical protocol](../../../research/electromagnetic/METHOD.md#evolution-of-two-sheets).
The Phase 3 baseline is `30597c7`. Validation used `775741a`, search and
refinement used `2c47b1a`, and verification began at `1c8ab35`. The launcher
checked that the original RWG implementation and locked dependencies
were unchanged. Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1 and CuPy 13.6.0
ran in FP64 on two concurrent H100s. The [run summary](summary.json)
records timings, calibration errors, peak memory and counts.

The 16,380 distinct FP64 field solves comprise 64 holdout solves, 16,106
screening solves, 120 refinement solves and 90 verification solves.
These counts exclude small calibration fields. The two workers logged
5.873 hours in evaluations. The launch manifests measured 10,814 active
wall seconds, or **6.008 allocated GPU-hours** for both cards including
calibration, restarts and inactive time inside each attempt. Idle time
between launches is excluded. Sampled peaks were 19,543 MiB per card.

The first verification attempt wrote the initial five perturbations to
the cache but failed while matching them to eight rows. Two automatic
retries reproduced that error. Commit `15bfa73` restricted the write to
the five finalists and completed the remaining sign under the existing
deadline. The audit replayed 16,106 trial inputs and checked the cache,
membership, geometry and field scores before export.

Download [report.html](report.html) and open it locally. The blue upper
plate stays flat. The orange lower plate has the shallow depression in
trial 14020. Select **Side view** to see the profile. The full view shows
the dip at 8× depth by default. Uncheck the depth control for true scale.
The field view shows the centers of both plates at true scale around the
purple target cube. The turquoise contour marks equal energy density.
Use **Zoom into cube** for a closer look and **Show both plates** to
restore the surroundings. Drag either view to rotate both together.
The single-sheet comparison uses the separate 7,744-face RWG calculation.
The density and null-stress arrays embedded in the viewer are rounded
to eleven decimal places. The isosurface uses linear interpolation
between sampled centers. [Exact FP64 coefficient nets](coefficients.json)
cover all 60 refined designs. The [compressed FP64 inputs](screened.npz)
preserve both control nets for all 16,106 trials. The cluster reproduced
every key from the score history. On another CPU the replay produced a
different key at trial 18. Use the archived inputs with the
[trial extraction command](../../../scripts/campaigns/electromagnetic/README.md#evolution-and-verification)
for exact coefficients across platforms. The [STL files](stl) contain two open
patches per design and use standard single-precision coordinates.

## Next experiments

1. Re-rank a stratified selection from the 1,139 close proposals at
   9,216 faces or higher. Include each contact family, several depth
   bands and the previous winner. Confirm the open-rim self contribution
   with a separately implemented boundary solver before narrowing the
   optimum or interpreting the small Phase 3 margin as physical.
2. Allow a variable number of patches. Start with one additional body,
   keep total material area at 18, and impose separation and clearance
   on every component. Recheck the two-sheet controls in each run.
   Preserve separate populations for body count, genus and symmetry.
3. For unrestricted topology, use a level-set representation with a
   minimum feature size and checked remeshing. Reject intersections,
   poorly resolved slits and disconnected features below the cutoff.
   Re-evaluate improvements on independently generated meshes and test
   finite thickness and conductivity before making material claims.
