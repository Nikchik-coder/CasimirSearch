# Can a Casimir tunnel deliver light earlier?

[Explore phase and pulse timing](report.html) · [Physics, bounds and sources](../../../research/electromagnetic/LIGHT.md) · [Replay](../../../scripts/campaigns/electromagnetic/README.md#light-propagation) · [Baseline tunnels](../tunnels-01/README.md)

**No faster-than-light signal was found.** A wave crest gains a tiny
amount of phase inside some negative-stress regions. The positive
regions more than cancel that gain over the full route. In a separate
ordinary optical calculation the pulse peaks all arrive later than in
free space. These are model predictions. No physical measurement was made.

From the repository root, open the offline dashboard in your browser
with `xdg-open results/electromagnetic/light-01/report.html` on Linux.
Drag both endpoints to see how a selected interval compares with the
entire path. A negative signed time means a phase advance.

## Three key comparisons

**1. Nearly balanced versus largest interior advance.** At fixed 40 nm
radial clearance, tuning the repeating ideal guide for the largest
interior phase gain favored a 121.59 nm pitch with 8% radius modulation.
The radius goes from 40 to 46.96 nm. The amplitude reached the upper
limit of the study. We have no evidence of a global optimum.

| Infinite periodic ideal guide | Previous near-balance case | Largest tested phase gain |
| --- | ---: | ---: |
| Pitch, nm | 125 | 121.59 |
| Fractional radius modulation | 0.02686% | 8% |
| Favorable distance, nm | 62.49 | 57.97 |
| Interior advance, s | 3.06×10⁻⁴⁶ | 5.90×10⁻⁴⁴ |
| Net **delay** per period, s | 4.11×10⁻⁴⁹ | 2.99×10⁻⁴⁴ |

The stronger case predicts a local peak phase speed increase of about
$1.40\times10^{-19}$ m/s. A wave gains the equivalent of
$5.90\times10^{-44}$ seconds through the favorable stretch, then loses
$8.89\times10^{-44}$ seconds elsewhere per cycle. The low-energy
correction is proportional to axial null stress. Therefore the
positive compensation of stress carries directly into phase delay.
Repeating a positive net delay only increases it.

**2. Remove the ideal periodic continuation.** We reran the selected
121.59 nm pitch at one and four periods, with open ends, two independent
Maxwell formulations, two mesh settings each and two materials.
The following times are in units of $10^{-44}$ seconds. Entries give
the finer surface result followed by the finer volume result.

| Open geometry | Largest interior advance | Net delay including both exterior leads |
| --- | ---: | ---: |
| Perfect conductor, one period | 3.96 / 0.81 | 70.0 / 88.9 |
| Perfect conductor, four periods | 5.87 / 1.28 | 78.8 / 147.2 |
| Aluminum, one period | 0 / 0 | 118.1 / 122.0 |
| Aluminum, four periods | 0 / 0 | 341.5 / 354.1 |

The **sign** agrees across the 16 [open tests](open.csv). A large
quantitative discrepancy persists for the perfect conductor. For four
periods the surface advance moves from 5.84 to 5.87 while the volume
estimate moves from 0.57 to 1.28. The high-contrast stepped interface
is sensitive to small radius changes. No precise open-guide advance
is established. The Al model loses the negative stretch in the
selected ripple. The earlier **Al spline** still has a local advance
around $0.8$–$1.0\times10^{-45}$ s, followed over the full ray by
a net delay around $3.5$–$3.8\times10^{-43}$ s. A different Al
spline slightly leads by the surface score, within the solver spread.

**3. Send a classical pulse.** We simulated a transverse electric
dipole with a Gaussian frequency spectrum at the entrance and
compared it with an identical source in free space. We measured the
peak of the received intensity envelope. These are ordinary Maxwell
fields in a perfect conductor at a different wavelength from the
short-ray calculation. This comparison excludes the tiny QED correction.

| Guide | Length | Peak delay from matched free path across settings |
| --- | ---: | ---: |
| Straight | 125 nm | 0.2641–0.2646 fs |
| 2% ripple | 125 nm | 0.2447–0.2453 fs |
| Straight | 320 nm | 0.610–0.616 fs |
| Cosine expansion | 320 nm | 1.466–1.492 fs |

The 125 nm ripple improved the time relative to the straight guide
and still lost to unobstructed vacuum. One femtosecond is $10^{-15}$
seconds. Diffraction and reflection affect the peak by many orders
of magnitude more than the calculated vacuum phase correction.
The [exact impulse control](front.csv) has no response before the
vacuum front. A low-frequency effective index cannot answer the
high-frequency wavefront question.

## Evidence and uncertainty

* [Trajectory times](rays.csv) cover 173 open profiles and 28 periodic
  cells. Of these 201 records, 154 have an interior advance and all
  have a positive signed correction across the full domain. [Selected
  traces](traces.csv) use the left edge of the displayed window as
  the reference. [Sliding windows](windows.csv) optimize 1,115
  fixed-length intervals from 20 to 5,120 nm. A period includes a
  single pitch, and an open path includes the exterior leads. The
  27 finite-temperature complete entries compare with an empty thermal
  bath. The physical complete column is intentionally blank there.
* The broader [screen](screen.csv) preserves 2,266 original rows,
  including 42 apparent negative complete values at lower resolutions.
  The original [sharp-edge failures](../tunnels-01/README.md) prevent
  interpreting these as evidence for faster signaling. This screen
  reweights existing data. The [new open runs](open.json) and
  [their traces](open_traces.csv) solve the selected geometry afresh.
* [Periodic grid](pitch_grid.csv), [local search](pitch_steps.csv) and
  [higher harmonic checks](pitch_check.csv) include a numerical
  integration check with 7, 9 and 11 sidebands per side. The selected
  advance changes by less than 0.0001% over these checks. This measures
  numerical stability within the ideal model. Systematic errors from
  dispersion, geometry and the effective theory are separate.
* [Gaussian weighting](beam.csv) and [beam samples](beam_samples.csv)
  include a 0.2 nm probe, 8 and 12 nm waist radii and an axial control.
  For the 388 nm Al spline the finer volume result changes from
  $8.129$ to $8.133\times10^{-46}$ s of interior advance at 12 nm
  waist. Adding 400 nm exterior leads per side gives a net delay of
  $3.894\times10^{-43}$ s. This transverse weighting omits full beam
  scattering. The small direction change and the much smaller phase
  correction cannot be separated experimentally by these simulations.
* [Pulse data](pulse.csv), [envelopes](envelopes.csv), [complex transfer](transfer.csv)
  and [higher order check](higher.csv) include 1,104 real-frequency
  calculations. The maximum relative linear-system residual was
  $3.8\times10^{-15}$ and the reciprocity discrepancy was below
  $4.2\times10^{-14}$. Neither measures geometric convergence.
  A first Laplace check used a relative tolerance on nearly cancelling
  terms and failed its absolute acceptance test. With absolute
  quadrature control the largest residual fell below $3\times10^{-15}$.
* [Conditional limits](limits.csv) combine the previous weighted
  inequality and a pointwise material comparison. The [derivation](../../../research/electromagnetic/LIGHT.md#a-conditional-length-independent-ceiling)
  bounds the leading polarization-averaged phase advance by about
  $1.33\times10^{-41}$ s **independent of path length** at 40 nm
  clearance under stated assumptions. This is a conservative conditional
  estimate for the effective ray model and requires independent review.

All jobs ran on cluster CPUs. [Run record](manifest.json) and
[open test record](open.json) preserve source revisions. No GPU
allocation was consumed. The next decisive numerical check is a
boundary-conforming solver for the small corrugations. Establishing
front propagation directly in this geometry would require the
frequency-dependent retarded QED response or a microscopic causal
model with the wall degrees of freedom.
