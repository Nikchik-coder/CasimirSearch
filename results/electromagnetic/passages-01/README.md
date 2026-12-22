# Open channels and negative null stress

[Offline 3D dashboard](report.html) · [Five leaderboards](leaders.csv) · [Methods and conditional bound](../../../research/electromagnetic/PASSAGES.md) · [Reproduction](../../../scripts/campaigns/electromagnetic/README.md#open-passages) · [Manifest](manifest.json)

**Both Maxwell formulations predict accessible negative null stress over finite stretches. Every tested complete axial trajectory at zero temperature has a positive integral.** Most of the compensation occurs within the device near the narrow entrances and shared walls. Including the vacuum outside both ends increases the total further.

We started from `abba4d6` and the 335 nm spherical void with a 34 nm web. To give a ray a clear path to infinity we drilled a finite Al column 430 nm across and 369 nm long per pitch. This changes the exterior from the [closed FCC bulk comparison](../devices-01/README.md). The closed sphere has central axial null stress about −0.6985 J/m³ in bulk at zero temperature, with no passage. Its old selected-core energy per device volume is a different observable.

## Fixed access, 80 nm through-hole

The four candidates below use bare aluminum at 0 K. The surface estimates use 3 nm meridian panels and 42 frequency points. Local means the minimum **along the central ray**. The window is a signed mean over the central 100 nm. The negative part is a positive magnitude. The last column includes positive and negative contributions, with units 1,000 times larger than the preceding integral column.

| Geometry | Local J/m³ | Longest nm | Window J/m³ | Negative part nJ/m² | Whole ray μJ/m² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Narrow waist | −1.426 | 53.1 | +0.572 | 51.88 | +63.60 |
| Double taper | −1.415 | 58.3 | +0.223 | 57.19 | +63.24 |
| Long chamber | −0.329 | 122.2 | −0.308 | 33.38 | +26.06 |
| Drilled sphere | −0.609 | 118.2 | **−0.510** | 53.47 | +37.31 |

**The drilled sphere leads the 100 nm comparison in both solvers.** The narrow profiles more than double the peak magnitude in the surface calculation. They lose that advantage over the wider path. Their local and integrated rankings are unresolved. The long chamber gains only 4 nm in negative length over the sphere on the finer surface calculation.

The three periodic cubic profiles use the following radii in nm at $z=(-184.5,-123,-61.5,0,61.5,123,184.5)$ nm, clipped below 40 nm. Axial asymmetry is allowed. All the profiles are surfaces of revolution.

| Name | Control radii |
| --- | --- |
| Narrow waist | `40_40_110_139_114_40_40` |
| Double taper | `40_40_122_136_117_40_40` |
| Long chamber | `40_140_161_166_160_137_40` |

## What survives independent checks

| Candidate | Grid minimum J/m³ | Grid length nm | Grid window J/m³ | Grid negative part nJ/m² | Grid whole μJ/m² | Compactified surface μJ/m² |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Narrow waist | −1.166 | 47.0 | +0.987 | 37.42 | +64.94 | +63.41 |
| Double taper | −1.195 | 52.6 | +0.567 | 43.28 | +64.27 | +63.02 |
| Long chamber | −0.291 | 115.8 | −0.264 | 27.67 | +27.00 | +25.69 |
| Drilled sphere | −0.545 | 110.1 | −0.430 | 43.69 | +38.06 | +37.25 |

The [volume calculation](refine.csv) reaches 2.8 nm nominal radial and axial steps. Its staircase approximation converges slowly. For the narrow waist the successive minima on grids 1 through 4 were −0.556, −0.891, −1.086 and −1.166 J/m³. The surface result changed from −1.429 to −1.426 at its last step. Across finalists the two finest methods still differ by about 11–18% of the surface minimum magnitude, much more than the leading 0.8% margin. The negative part of the integral can differ by 28%. These spreads are empirical numerical diagnostics. Shared optical fits and frequency quadrature can introduce common errors.

The [independent tail integration](tails.csv) changes signed surface estimates by at most 1.42%, including changes in mesh and frequency rule. For the drilled sphere the entrance, interior and exit give +5.780, +25.684 and +5.780 μJ/m². Its positive contribution exceeds the negative magnitude by about 699 times on the finest run. The signed result is far from zero.

## Apertures, direction and scaling

* Outside the fixed-access comparison, a **40 nm aperture** gives the drilled sphere a longer 132.7 nm interval and −0.597 J/m³ window, at half the axial clearance. The volume calculation gives 118.2 nm and −0.474 J/m³. The signed surface integral rises to +305.3 μJ/m². The surface calculation loses the central negative region between 222 and 224 nm openings, while the volume control at 210 nm changes from +0.029 at level 2 to −0.0045 J/m³ at level 3. Treat the transition as unresolved.
* For simultaneous axial violation at the midplane, the surface method peaks at a 132 nm opening with about **12,597 nm²**. The volume sweep peaks at 120 nm with 9,860 nm². Among sampled spheres this suggests a broad intermediate optimum. [Coverage](disks.csv) excludes the final 1 nm of radius before contact. [Radial profiles](radial.csv) include both signs. Area at one plane says nothing about an entire bundle of complete rays.
* The [central tensor maps](tensor.csv) distinguish energy density from direction-dependent null stress. On the finer narrow-waist map, the most negative sampled axial value inside the clear tube is −1.443 J/m³ at $r=20$ nm, $z=0$. Allowing the direction to follow the local eigenvector gives −1.445 J/m³ there. This off-axis position and direction have lower verification coverage than the centerline.
* [Finite chains](chains.csv) and [finalist checks](check.csv) cover 1, 2, 4, 8, 16, 32 and 64 cells. At fixed 80 nm aperture, each spherical chamber adds about 31.3 nJ/m² of negative magnitude in the interior at grid level 1. It also adds about 26,793 nJ/m² positive. At 64 cells the 23.616 μm path has separate negative regions, the longest about 98.2 nm on that grid, and the complete integral is **+1.726 mJ/m²**. Going from 32 to 64 cells doubles the negative magnitude approximately, without doubling the continuous length. The 64-cell signed increment per added pitch agrees with the [periodic limit](periodic.csv) to better than 0.001% for all eight matched series. The earlier one-sided endpoint interpolation is retained as `path_unwrapped`. Correcting it changed one series by 0.063%.
* The [initial screen](scan.csv) found no resolved negative axial interval on the finer grid for straight tubes, paired perforated plates, paired rings or paired toroids at the tested sizes. Corrugations and some skew bores do have negative pockets. Tiny negative tail residuals below $10^{-5}$ J/m³ are excluded from physical conclusions. Interior length and minimum exclude both exterior leads.

## Materials and gravitational interpretation

For an 80 nm drilled sphere the [surface checks](surface.csv) give a central minimum near −2.69 J/m³ for an ideal conductor, −0.610 for aluminum, −0.160 for silver and −0.116 for gold. Some weak Ag and Au signals in the narrow profiles change sign between methods. The Al minimum at 4, 77 and 300 K is approximately −0.614, −0.582 and −0.451 J/m³ with fixed optical coefficients. At 300 K the free bath adds $8.17\times10^{-6}$ J/m³. The physical finite 369 nm integral is +25.880 μJ/m² and the complete background-subtracted change is +37.526 μJ/m². The infinite physical equilibrium integral diverges.

On the same level-2 grid for the sphere, a 5 nm radial oxide proxy changes the minimum from −0.478 to −0.370 J/m³. A ±2 nm radial dimensional shift spans −0.481 to −0.454. A first-order longitudinal layer correction shifts the bare estimate by less than 0.001 J/m³, below numerical uncertainty. The coating and nonlocal tests are sensitivity studies. Full conformal oxide, coupled nonlocal response at lips and actual fabrication errors remain unresolved.

[Gravity estimates](gravity.csv) give 7.47–10.69 J of rest energy per Al cell. The strongest surface estimate gives $R_{\mu\nu}k^\mu k^\nu$ around $-3\times10^{-43}$ m⁻² from the local vacuum contribution. It contributes to null defocusing. There is no evidence for net repulsion, negative total active mass or sustained complete-ray ANEC violation. Mechanical stresses, mounting and the full energy of the material were not modeled.

The [conditional bound](../../../research/electromagnetic/PASSAGES.md#conditional-strength-versus-length-bound) scales as $1/(d^2\ell^2)$ for long static negative segments in a clear tube. It is loose and requires local quantum-field hypotheses that have not been established for the material models. The next comparison should reduce grid bias at sloping interfaces and track off-axis complete rays at fixed clearance.

## Reproduce

From the repository root, rebuild the standalone dashboard and check the archive.

```bash
.venv/bin/python scripts/campaigns/electromagnetic/passage_report.py results/electromagnetic/passages-01
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s tests -p 'test_passage*.py'
xdg-open results/electromagnetic/passages-01/report.html
```

The [manifest](manifest.json) records 1,964 work items in ten runs. These include refinements, reused shapes, mode contributions and controls. The two H100s ran for 136 manifest seconds each, 0.0756 GPU-hours combined. Maximum sampled memory was 2,413 MiB per card. All ten runs exited successfully. See [CPU evolution](evolve.csv), [surface search](surface.csv) and [signed axial samples](profiles.csv). The [campaign guide](../../../scripts/campaigns/electromagnetic/README.md#open-passages) defines the columns and replay order.
