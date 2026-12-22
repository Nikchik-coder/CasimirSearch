# Continuous vacuum tunnels and positive compensation

[Open the interactive dashboard](report.html) · [Derivation and literature](../../../research/electromagnetic/TUNNELS.md) · [Reproduce the study](../../../scripts/campaigns/electromagnetic/README.md#smooth-tunnels) · [Execution record](manifest.json)

Open the downloaded HTML in a browser. From the repository root on Linux
use `xdg-open results/electromagnetic/tunnels-01/report.html`.
The file contains its own data and needs no server.

**No negative full-ray integral survived verification.** In an ideal
periodic guide the positive and negative contributions can nearly
balance. A finite guide adds large positive peaks around its open ends.
A weak ripple that works with perfect conductors fails with dispersive
aluminum at the same dimensions. The clearest signal is how curvature
controls the location and strength of both signs.

All cases use a straight unobstructed ray with 40 nm minimum clearance.
$N=T_{00}+T_{zz}$ for these static reciprocal models. Negative and
positive integrals are separate positive magnitudes $I_-,I_+$ in
**nJ/m²**. The compensation ratio $C=I_+/I_-$ is meaningful only with
resolved negative stress. Energy density and whole-device energy are
different observables. PEC denotes a perfect conductor.

## How close to one?

Since no minimum was prescribed, the reference floor was set at 10 nJ/m².
The [periodic scan](weak.csv) tuned fractional amplitude at each of
31 pitches from 70 to 220 nm in 5 nm steps, with 0.1% headroom.
All four lowest sampled ratios occurred at a 125 nm pitch.
The infinite PEC guide has radius $R[1+\epsilon\cos(2\pi z/P)]$ with
$R=40/(1-\epsilon)$ nm. The modulation in the table is the amplitude
$R\epsilon$, half the peak-to-peak excursion.

| Floor | Modulation, pm | Peak negative N, J/m³ | $I_-$ | $I_+$ | C per period |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1.07 | −0.02516 | 1.001 | 1.00113 | 1.000134 |
| 10 | 10.75 | −0.25159 | 10.010 | 10.02344 | 1.001343 |
| 30 | 32.35 | −0.75480 | 30.030 | 30.15152 | 1.004047 |
| 50 | 54.10 | −1.25807 | 50.050 | 50.38901 | 1.006773 |

At the reference floor, one negative stretch lasts 62.49 nm. The
nonlinear boundary solution gives 1.0013430615, a finer
[harmonic replay](harmonics.csv) 1.0013430607, and a separate second-order
boundary expansion 1.0013430609. The agreement tests the idealized model.
Picometre-scale modulations are far below the scales where this calculation
establishes manufacturability. These are sampled optima on a weak-signal
branch. Taking the amplitude to zero also sends both integrals to zero.

### Open ends change the result

The [finite train](twist.csv) starts and ends at narrow throats, with
no internal walls. One and two open pitches of the 10.75 pm ripple
have no interior negative stretch. At 32 pitches C is about 77
(74 one mesh coarser). Larger ripples offset more of the end contribution.
Here are the results at **2%** fractional amplitude, 0.816 nm radial
modulation, 125 nm pitch. All open rows include both exterior leads.

| Periods | $I_-$ | $I_+$ | C | Interpretation |
| ---: | ---: | ---: | ---: | --- |
| 1 | 239 | 23,412 | 97.79 | Finite |
| 2 | 899 | 24,139 | 26.86 | Finite |
| 4 | 2,238 | 25,617 | 11.45 | Finite |
| 8 | 4,916 | 28,576 | 5.81 | Finite |
| 16 | 10,273 | 34,492 | 3.36 | Finite |
| 32 | 20,987 | 46,325 | **2.21** | Finite, provisional |
| One repeating pitch | 671.2 | 742.1 | 1.106 | Infinite periodic model |

[Adding pitches 17–32](train.csv) adds 669.61 negative and 739.55
positive per pitch, within 0.4% of the [independent periodic solution](pitch.csv).
The second-order prediction is 670.25 and 741.05. Subtract the nonlinear
periodic signed prediction for every pitch and the open excess stays
at 23,071–23,099 nJ/m² over 2–32 periods. The data support a localized
positive end correction plus a positive residual that grows with length.
A linear extrapolation at fixed pitch approaches C ≈ 1.106, subject
to the observed finite-size and numerical errors.

For 32 periods the two surface refinements give 2.20584 and 2.20732.
Halving axial sampling changes $I_-$ by 1.67 nJ/m². **The complete
finite ratio lacks independent quantitative confirmation.** For four
periods the [volume formulation](ends.csv) gives C of 21.37 on its
finest grid versus 11.45 from surface currents. The volume negative
integral rises from 21 to 631 to 1,323 with resolution. Its straight
control has a spurious bulk contribution around +1 J/m³ and a stepped
wall poorly resolves the small corrugation. Extrapolating the last
volume cell to 32 periods would give 5.08. The independent solver
directly modeled four periods. A hybrid estimate using
four volume periods plus 28 independently calculated periodic pitches
gives 2.44. The four-period straight end signal, 24,364 versus 23,468,
is much less sensitive. Preserve this discrepancy before optimizing
smaller features.

## Strength versus accessible length

The eight independent lengths are $L/d=2,4,8,16,32,64,128,256$. We
stretch the longitudinal coordinate while holding all transverse
dimensions fixed. In periodic cases $L$ means pitch. We fit the
mean magnitude on the largest-negative-area connected interval against
its **own width** $w$. The main fit uses the last four lengths.
The quoted sensitivity is the maximum change using the next coarser
solve, the last five lengths or the last three. The second column
of exponents uses a weight suppressed at the interval edges, with
the same final four lengths. [Fit diagnostics](fits.csv) include
formal regression errors and alternative fits against $L$.
[Weighted fits](weighted.csv) include the window dependence.

| Family | Ordinary mean exponent | Clamped mean exponent |
| --- | ---: | ---: |
| Periodic PEC, 0.2% | 1.9981 ± 0.0036 | — |
| Periodic PEC, 2% | 1.9979 ± 0.0038 | — |
| Periodic PEC, 8% | 1.9974 ± 0.0048 | — |
| Open PEC cosine | 1.955 ± 0.045 | 1.974 |
| Open asymmetric drift | 1.928 ± 0.067 | 1.952 |
| Open double wave | 1.882 ± 0.102 | 1.922 |
| Open parabolic flare | 1.597 ± 0.105 | 1.889 |
| Open B-spline | 1.330 ± 0.128 | 1.783 |

These spreads are deterministic sensitivity measures. They omit shared
systematic errors. In particular the finite PEC straight control has
a center residual of −0.0041 J/m³ at $d=40$ nm. This is comparable to
weak long-guide signals at that radius. The infinite straight calculation
is zero to $8\times10^{-17}$ in units of $\hbar c/R^4$.
The long finite volume grid also loses weak signals. The periodic
method avoids the end mesh and its 24 ratios shift by at most
$1.3\times10^{-6}$ in the finer harmonic replay.

At $L/d=256$ the cosine has a 5.14 µm stretch averaging −0.00456
J/m³. The flare has 10.04 µm averaging −0.01037 J/m³, but its center is
only −0.00214 J/m³. The latter center scales with full length to power
−2.015. Lobes split in the B-spline. Edge concentration and changing
zero crossings affect a plain average. **Two is a good weak-wave
prediction and a conditional bound on sustained strength.** The data
do not establish a universal fitted exponent or a slower asymptotic
law. In the Al grid, large positive material contributions remove the
long stretches. Fitting an Al decay exponent would be misleading.

## Where the compensation occurs

* The [computed curvature law](curvature.csv) gives $N$ approximately
  $0.0284562\,\hbar c\,r''/r^3$ away from ends in gently varying
  PEC guides. Wider crests contribute negative stress. The same
  curvature in a narrower throat creates a larger positive response.
  A total derivative integrates away over a period, leaving a positive
  slope-squared term. See the [derivation](../../../research/electromagnetic/TUNNELS.md)
  for assumptions, [independent coefficients](expansion.csv) and
  [sampling bounds](bounds.csv).
* On the 32-period 2% train 50.3% of $I_+$ lies within one clearance
  inside the openings or farther out. Another useful diagnostic is
  22,930 nJ/m² between the first and last interior negative intervals.
  At the much weaker reference ripple the end fraction reaches 96.7%.
  Disjoint negative lobes can be separated by positive bands. The
  evidence does not require such a band in every possible geometry.
* Widening a cosine tunnel moves much of the positive stress away.
  Increasing $L/d$ from 16 to 256 moves the padding needed to collect
  the main lobe's magnitude from 64 to 925 nm while its negative
  area falls from 308 to 23.5 nJ/m². Here padding extends both
  sides by the stated distance. This is a trade-off, with no universal
  empty gap at a zero crossing.
* In the 3D thin open sheet at $L/d=8$, C is 23.94 for the circular
  control, 24.50 for a static asymmetric bulge, 30.85 for one turn
  of either handedness and 69.96 for two. Four turns lose the negative
  stretch. These are three-resolution RWG diagnostics with different
  end conditions from a thick tunnel. No helical improvement emerged.
## Finite optimization and material checks

The [initial search](search.csv) used three differential-evolution
populations with seed 1408 for ratio, length and repayment padding.
It required $I_-\ge10$ and at least 1 nJ/m² in the principal interior
lobe. A very steep lip at $L/d=4.3$ with radii
`40_193_160_109_151_142_119` appeared to give C ≈ 0.00091. Every
finer replay of this shape lost the negative interval. The independent
volume result also had positive interior stress. There are 39 and 3
negative signed rows across the two search files, respectively,
all below the finest resolution. Some coarse trials have no paired
rerun. None counts as a verified counterexample.

The [second search](refine.csv) used seed 1409, a slope-limited proposal,
separate Al and PEC populations, and a 10 nJ/m² floor in one lobe more
than 1 nm inside the device. It also reranked prior proposals. The
first three surface choices for each material are in the manifest.
The [volume checks](pair.csv) reorder both lists. Preserve the groups
together.

| Surface candidate at 0 K | $w$ in nm, surface / volume | $I_-$ | $I_+$ | C |
| --- | ---: | ---: | ---: | ---: |
| Al, 388 nm | 105 / 97 | 33.42 / 26.62 | 12,462 / 11,409 | 373 / 429 |
| PEC, 456 nm | 67 / 34 | 2,662 / 673 | 19,257 / 28,472 | 7.23 / 42.28 |

The Al radii are `40_112_188_193_172_42_87` nm. The PEC radii are
`40_67_40_40_75_40_69` nm. Use open cubic knots at 0, 0.25, 0.5,
0.75 and 1, with endpoint multiplicity four. The Al leader collects
equal positive area within 30 nm versus 29 nm on the volume check,
with 87% versus 85% of positive area at the ends. A length-oriented
Al shape reaches 209 nm in the surface solve but loses the floor
in the independent calculation (189 nm and 8.51 nJ/m²). The PEC
optimum has two lobes and substantial compensation between them.

### Thermal and coating sensitivity

Using the Al ratio candidate, the surface method gives $I_-$ of
33.42, 33.76, 31.28 and 21.61 at 0, 4, 77 and 300 K.
The small low-temperature reversal is unresolved. The table pairs
each radial film change on the same volume grid, level 2. The film
uses a sapphire dielectric proxy and recesses Al to preserve vacuum
clearance. End faces are uncoated.

| Temperature | Bare | 1 nm | 3 nm | 5 nm |
| --- | ---: | ---: | ---: | ---: |
| 0 K | 24.51 | 23.39 | 19.28 | 14.75 |
| 4 K | 25.00 | 23.88 | 19.74 | 15.17 |
| 77 K | 22.65 | 21.61 | 17.68 | 13.38 |
| 300 K | 14.44 | 13.66 | 10.52 | 7.18 |

At 300 K the physical minimum in the 3 nm case is −0.208807 J/m³,
versus −0.208815 after subtracting the empty bath. For the finite
ripple train, bare Al already reverses the PEC result. All 54 volume
[coating and thermal controls](coated.csv) remain positive in the
interior, with minima above 227 J/m³. The Al optical model is held
fixed with temperature. These are local response calculations with
approximate static and low-frequency treatment. See
[the passage model](../../../research/electromagnetic/PASSAGES.md).
There is no physical basis here for extrapolating the ideal weak-ripple
result to a room-temperature device.

## Reading the evidence

[Grid](grid.csv) covers the eight continuous bores at every length.
[Periodic modes](period.csv) cover three modulation strengths at
three resolutions. [Profiles](profiles.csv) store selected finite
paths with `z` in nm and `N` in J/m³, indexed by the `path` column
in each source file. Periodic paths use cosine coefficients `h0`
through `h9` in order in harmonics.csv, phase zero at the crest.
Additional numeric fields follow these conventions.

* `q` is the refinement index within one method. `scale` is $L/d$.
  `name` contains either a family, spline control radii, helix turns
  or a count and fractional ripple. `key` identifies a GPU checkpoint.
* `amount` and `span` use the in-device negative interval with the
  largest integral magnitude. `avg` is its magnitude per length.
  `longest` uses length alone. `half` tests a negative floor on the
  sampled central half. `local` is the sampled interior minimum.
* `body`, `left` and `right` are signed. `complete` is their sum.
  `between`, `end_share`, `repay` and `median` refer to positive
  area between interior lobes, at ends, padding for the principal
  lobe and padding to gather half of all sampled positive area.
  Empty distances are unresolved or inapplicable. Small exterior
  oscillations on a positive guide can give enormous formal ratios.
* Signs are split at roots of a piecewise cubic interpolant. The
  volume method uses analytical exterior mode integrals for the signed
  tails, and finite sampling for negative lobes. Surface leads extend
  80 µm per side, thin-sheet leads 4 µm. `tail_change` compares
  signed continuation with sampled integration. `outer_tail` also
  includes the change to a shorter trapezoidal rule. Neither is a
  rigorous error bound. `half_grid_negative` checks axial undersampling.
* `bath` is the extra blackbody null stress, `physical_body` and
  `physical_min` restore it over a finite length. Integrating a
  uniform positive bath to infinity would overwhelm the finite
  scattering signal.

Ten cluster runs recorded 2,531 rows including controls, reruns and
coefficient checks. The two H100s ran concurrently for 89 + 117 + 62
manifest seconds each, about 0.149 total GPU-hours. Peak sampled usage
was 8,571 and 8,535 MiB. The allocation closed. The portable archive
retains unsuccessful optimizations. No paper was prepared.
