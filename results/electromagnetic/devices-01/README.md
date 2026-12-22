# Which aluminum chamber packs the most negative field energy?

[Open the interactive dashboard](report.html) · [Leaderboards](leaders.csv) · [Mathematics](../../../research/electromagnetic/DEVICE.md) · [Reproduction](../../../scripts/campaigns/electromagnetic/README.md#whole-device-optimization) · [Run record](manifest.json)

**The strongest tested separate-shell design gives a modeled −2.9270 mJ per cubic metre in selected vacuum cores at 300 K.** It uses a gently deformed chamber with cubic symmetry on an FCC lattice. Its twelve contact directions are slightly flattened. This lets more chambers fit at a 50 nm minimum gap. The mean in each core is actually less negative than in the comparable sphere.

The improvement over the best tested periodic spherical shell is **about 3%**. Assumptions about the film change the answer by much more. No measurements of a complete device enter these calculations. Energy in the rest of the vacuum, metal, binding, supports and thermal system is missing. This is a partial field integral, with no conclusion about total device energy or mass. Null stresses refer to local projections and finite regions. No complete-ray ANEC test was made.

**A continuous block wins on volume in a separate comparison.** Spherical cavities on a 369 nm FCC pitch with 34 nm metal between cavities give a modeled −5.6546 mJ/m³. The block contains about 1,204 kg of aluminum per m³, compared with about 614 kg for the 34 nm freeform shells. The larger volume score costs nearly twice the material. Choose **Shared metal** in the dashboard to inspect these designs.

To view locally, open `report.html` in a web browser. The diagram shows an aluminum cutaway and a mint observation ball. Drag to rotate. Switch to **FCC layer** to see a single aligned section. **Radial fields** shows the sign changes for the three supplied spheres. The radius slider moves the probe. It leaves the chambers fixed. The charts work offline. Keep the adjacent files for the linked tables.

## Reproducing the three proposals

Bare aluminum, 300 K, 50 nm outer gap, ideal FCC bulk count. All sizes below are nm. Table entries in the final two columns are signed core sums in mJ/m³ of device. The [Rakić optical model](https://faculty.kfupm.edu.sa/EE/msunaidi/EE635%20stuff/Rakic%20paper%20on%20metal%20models%201998.pdf#page=4) is common to both calculations.

| Inside / wall / core diameter | Isolated core mean J/m³ | Device fraction in core | Independent | Periodic |
| --- | ---: | ---: | ---: | ---: |
| 500 / 50 / 225 | −0.067026 | 3.071% | −2.05855 | −2.06025 |
| 510 / 36 / 225 | −0.064222 | 3.341% | −2.14582 | −2.15446 |
| 366 / 35 / 140.8 | −0.156775 | 1.801% | −2.82287 | −2.83903 |

The supplied 37% improvement reproduces as **37.13%** in the independent model. In the 366 nm case the electric and magnetic integrals are +52.51921 and −55.34207 mJ/m³. The selected core has no resolved positive density. Counting the whole central 68% of diameter instead gives +198.46460 of positive contributions and 2.82287 of negative magnitude, for **+195.64173 mJ/m³ signed**. This sensitivity to the observation mask is essential.

| Inside / wall | Energy zero radius | Radial null zero | Tangential null zero | Radial pressure zero | Tangential pressure zero |
| --- | ---: | ---: | ---: | ---: | ---: |
| 500 / 50 | 113.287 | 116.916 | 111.699 | 136.013 | 107.591 |
| 510 / 36 | 115.396 | 119.099 | 113.776 | 138.571 | 109.584 |
| 366 / 35 | 70.407 | 73.060 | 69.237 | 86.197 | 66.187 |

These are **radii from the center**. Each listed quantity went from negative to positive once in the tested region. Both null stresses remain negative through radius 112.5 nm for the 510 nm design. Its tangential margin is only 1.276 nm. The other two designs have a thin outer portion of their scored balls where that component is positive. Electric energy stayed positive and magnetic energy negative in the extended scan down to a wall distance of 10 nm. The last 10 nm are outside the sign survey.

[Field profiles](profiles.csv) · [Zeros and edge values](zeros.csv) · [Extended scan](wide.csv) · [Pointwise checks](independent.csv) · [Means, pressure checks and exterior brackets](verified.csv)

## Three objectives

Each temperature has its own FCC search over 100–3000 nm void diameter and 10–120 nm metal thickness. The screen evaluated [2,652 grid designs](grid.csv) followed by [36 local searches](polished.csv), two separated starting points for each objective at each temperature and 1,953 optimizer calls. All returned success. The reporting region extends to 68% of diameter or 30 nm from the wall, whichever stops first. Negative parts are integrated before summation. The core diameter in the leaderboard is the energy zero, even on the null leaderboard.

| Temperature | Best negative magnitude, mJ/m³ | Void / wall, nm | Best fixed-axis negative null integral, mJ/m³ | Best negative magnitude, µJ/kg Al |
| ---: | ---: | ---: | ---: | ---: |
| 4 K | 5.24359 | 378.17 / 34.08 | 7.00862 | 11.47807 |
| 20 K | 5.19281 | 377.62 / 33.98 | 6.94079 | 11.37056 |
| 77 K | 4.78541 | 375.03 / 33.74 | 6.39650 | 10.43327 |
| 150 K | 4.13425 | 372.06 / 33.77 | 5.52646 | 8.88672 |
| 225 K | 3.45988 | 369.19 / 33.98 | 4.62531 | 7.29203 |
| 300 K | 2.82380 | 366.30 / 34.33 | 3.77525 | 5.81493 |

At 300 K the null leader uses 366.21 / 34.33 nm. Its small numerical separation from the energy leader has no practical significance. The specific-energy leader uses **415.14 / 23.41 nm** and gives 2.34301 mJ/m³ at about 403 kg Al/m³. The volume leader requires about 581 kg/m³. HCP ties FCC for independent spheres. BCC has 8.14% fewer cells at fixed nearest pitch. Reducing the gap on the 366/35 sphere from 50 to 20 nm raises the independent magnitude to 3.41747 mJ/m³. That changes the constraint. It provides no gain per kg in this model. See [packing](packing.csv).

## Geometry and collective mechanism

The [refined family](free.csv) uses the radial factor
$F=1+0.09(x^4+y^4+z^4-0.6)+0.0525(27x^2y^2z^2-0.25)$
for unit directions. Use inside radius $183F$ nm and outside radius $(183+t)F$ nm. The dimensions are reference values along a radial graph. The wall is homothetic, with direction-dependent physical thickness. FCC neighbors are along face diagonals, giving pitch $0.977875(366+2t)+50$ nm. The [support calculation](../../../research/electromagnetic/DEVICE.md#cell-geometry-and-film-matching) applies to the whole boundary.

| Bare design | Core diameter nm | Pitch nm | Independent mJ/m³ | Periodic mJ/m³ |
| --- | ---: | ---: | ---: | ---: |
| Sphere, 366 / 34 | 140.8 | 484 | −2.82343 | −2.84161 |
| Sphere, 366.30 / 34.33 | 140.81 | 484.96 | −2.82380 | −2.84136 |
| Freeform, 366 / 34 | 140 | 474.398 | −2.90338 | **−2.92703** |
| Freeform, 366 / 35 | 140 | 476.354 | **−2.90348** | −2.92423 |

**The 34 and 35 nm designs should be retained together.** In isolation the difference is only 0.00010 mJ/m³. The small change in order comes from stronger transmission through the thinner wall. At matched 366/35 geometry and a common 140 nm core, the deformation reduces isolated mean magnitude from 0.159421 to 0.154457 J/m³. The number of chambers rises 6.20%, giving a 2.89% packing gain after the per-cell loss. The 34 nm freeform reaches about $1.325\times10^{19}$ chambers and 614 kg of Al per m³. The freeform results are signed observation-ball scores. They are kept separate from the clipped spherical leaderboards.

The [Bloch solves](lattice.csv) include two polarizations and multiple reflections in three dimensions. In the 366/35 sphere, the finest FCC shift is −0.000898 J/m³ **inside the core**. The first round trip gives −0.000753. Higher scattering orders contribute about 16% of the shift. The entire shift is only **0.57%** of the isolated sum. Periodic FCC, HCP and BCC core sums are −2.83903, −2.83896 and −2.60444 mJ/m³ of device. The FCC–HCP distinction is unresolved. The [deformed array](array.csv) gives a somewhat larger 0.81% shift for 34 nm. Neighbor coupling helps on this grid. Most of the gain is geometric.

[Fixed masks](fixed.csv) · [Periodic versus isolated by design](coupled.csv) · [General film coupling](array.csv) · [CPU Bloch control](cpu_bloch.csv)

### Shared material and alternative shapes

The [shape screen](shapes.csv) includes 231 runs over 47 shape definitions, including 32 scrambled Sobol deformations. Values below are magnitudes of signed central sums at the common 366 nm reference scale and 35 nm wall, choosing the strongest tested rounding and mask. All are independent-film projections. The screening packing rule differs from the exact-gap follow-up.

| Family | Selected core diameter nm | mJ/m³ |
| --- | ---: | ---: |
| Sphere | 140 | 2.822 |
| Rounded rhombic dodecahedron | 144 | 2.409 |
| Rounded truncated octahedron | 132 | 2.297 |
| Rounded hexagonal prism | 136 | 1.382 |
| Rounded cube | 140 | 1.000 |
| Bowed A15, site types A and B | 168 and 148 | 1.521 and 0.851 |

The two A15 site types form one approximate Weaire–Phelan structure. The 2:6 mixture gives roughly 1.018 mJ/m³ if each type has its own optimally sampled core. This comparison omits area relaxation. The A15 and sharp cells show appreciable drift. A sharp rhombic cell falls from 2.261 to 1.535 to 1.386 across the three angular levels. The smooth designs are the more reliable comparisons.

The shared-wall columns estimate a new occupancy **with the old field held fixed**. A sharp cubic partition can reduce metal per chamber by about 54% at 366/35 nm, while using about 647 kg/m³ compared with 796 kg/m³ by exact volume for separated cube shells because more chambers fit. Rounded walls can consume extra material in the filled corners. The proxy cannot predict coupled fields in continuous shared metal. The next comparison treats spherical voids directly.

### A connected metal matrix changes the comparison

[324 bulk screens](web_grid.csv) · [17 periodic cases](web.csv) · [22 local and independent checks](web_check.csv) · [Derivation](../../../research/electromagnetic/DEVICE.md#connected-aluminum-host)

Take a single aluminum block, remove an FCC array of spherical voids and leave the metal between them intact. There is no 50 nm external vacuum gap. The following 300 K scores integrate signed energy over the bulk-reference negative cores and keep those masks frozen when coupling is added.

| Minimum metal web nm | Void / core nm | Al kg/m³ | Bulk-reference mJ/m³ | Periodic mJ/m³ | Magnitude µJ/kg Al |
| ---: | --- | ---: | ---: | ---: | ---: |
| 34 | 335 / 123.67 | 1204 | −5.71126 | **−5.65460** | 4.697 |
| 50 | 340 / 126.80 | 1375 | −5.03061 | −5.02411 | 3.653 |
| 118 | 360 / 139.31 | 1846 | −3.13927 | −3.13927 | 1.701 |

At 34 nm the sum changes by +0.05666 mJ/m³, a 0.99% suppression by neighbors. This has the opposite sign from the separate shells. Relative to the 34 nm freeform array the block packs 93.2% more negative magnitude per m³ and uses 96.2% more Al. Its signed magnitude per kg is slightly lower. With 366 nm voids and **the same 484 nm pitch** as the separate 34 nm spherical shells, filling the outer gap gives −3.12241 mJ/m³ over 140 nm cores. Most of the stronger 335 nm result requires reducing the pitch. The block is an idealized solid containing sealed vacuum cavities. A thinner web could change the result. The smallest tested web is a search boundary.

The 335 nm candidate gives −5.66953, −5.65894, −5.65542 and −5.65460 mJ/m³ as the translation cutoff rises from angular order 4 to 10 and phase and frequency rules are refined. The last change is 0.00083. Neighboring 330 and 340 nm designs give −5.65179 and −5.64897 at order 10. The full thermal sum agrees within 2 × 10⁻¹⁰ mJ/m³. A separate radial integral checks the reference means. These checks do not address oxide or other systematic material uncertainty. The coating tests below apply only to separated chambers.

## How much changes with the film?

[Thickness-specific fits and thermal searches](thermal_films.csv) · [Matched film variants](films.csv) · [Three-interface checks](coating.csv) · [Tolerance grid](tolerance.csv) · [Radius ensemble](roughness.csv)

The [evaporated planar film fit](https://www.mdpi.com/2079-6412/12/9/1278) and the [sapphire proxy](https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/master/database/data/main/Al2O3/nk/Malitson-o.yml) give a more consequential variation than the optimizer. At the same 366 nm diameter and 37.5 nm wall, the bare isolated negative magnitude changes from 2.80519 to 2.46275 mJ/m³ on replacing the Rakić model. On the 366/35 Rakić design a 2 nm liner gives 1.83852 compared with 2.82287 bare. The spherical hard-wall nonlocal scenario gives 2.82956 bare. These differences are conditional sensitivities, with no statistical error model.

| Independent pairs at 300 K | Sphere | Freeform | Sphere at fixed 140 nm | Freeform at fixed 140 nm |
| --- | ---: | ---: | ---: | ---: |
| 366 / 35, Rakić, 2 nm liner | −1.83848 | −1.88675 | −1.73800 | −1.75810 |
| 398 / 34, Rakić, 2 nm liner | −1.87932 | −1.93320 | −1.79670 | −1.86141 |
| 366 / 37.5, evaporated, bare | −2.46252 | −2.53028 | −2.45915 | −2.52124 |
| 366 / 37.5, evaporated, 2 nm liner | −1.58106 | −1.62062 | −1.42349 | −1.42671 |
| 400.6 / 37.5, evaporated, 2 nm liner | −1.62514 | −1.67048 | −1.56570 | −1.62021 |

The first pair of result columns uses the best 1 nm grid core per design. The 400.6 nm case retains a 2.79% magnitude gain there. The small fixed-core difference in the 366 nm coated evaporated pair is comparable to discretization drift. Keep it unresolved. The thermal searches reoptimized each temperature with optical constants fixed. Available planar data do not establish the response of an actual curved shell across 4–300 K.

For the supplied 366 nm sphere the independent signed magnitude ranges from 2.600 to 3.005 mJ/m³ over the tolerance box. A 4 nm RMS inner-radius ensemble gives 2.763 mJ/m³, including positive contributions of 0.0167 mJ/m³. This is an approximate long-wavelength roughness test.

## Numerical reliability and physical limits

* The two radial resolutions agree to 3.1 × 10⁻¹⁴ mJ/m³ for clipped negative energy and 3.4 × 10⁻¹¹ for clipped null stress across the controls and 18 leaders. The positive integral shifts by up to 5.2 × 10⁻⁶ mJ/m³. Four-wave means agree within 1.4 × 10⁻¹⁵ J/m³. Root differences in 18 checks are below 7 × 10⁻¹³ nm. These are implementation comparisons with common optical assumptions.
* For the 34 nm freeform at fixed 140 nm, the two finest independent matching paths give −2.903378 and −2.903344 mJ/m³. The previous Galerkin and QR values were −2.903787 and −2.886905. Coarse QR gave −2.395986. A conservative empirical scale from the last QR change is 0.0165 mJ/m³, smaller than the roughly 0.08 gain over isolated spheres. A small final disagreement alone would understate uncertainty. The coated pairs change by at most 0.0042 mJ/m³ across two levels. Coated sphere means agree with direct radial results to 3.3 × 10⁻⁸ J/m³ at the fine level.
* For the 366/35 sphere the FCC shift in mJ/m³ of device goes from −0.01594 to −0.01612 to −0.01616 as angular order, lattice radius and Bloch sampling increase. The last two deformed 34 nm corrections differ by 0.000274. Rounded rotation directions in the first lattice sweep gave reciprocity residuals up to several parts in $10^6$ in absolute matrix entries. Normalizing the vectors before rotating reduced the matched errors and changed repeated mean shifts by less than 2 × 10⁻¹⁴ J/m³. Retain the initial rows for comparison. Coupled shifts have no separate experimental validation.
* [Size tails](tails.csv) at 300 K with 37.5 nm Rakić film give zero negative score at 150 nm, 2.788 at 350 nm, 0.384 at 1 µm and zero at 3 µm. The center becomes positive at small size. At large size the thermal bath dominates. The [model argument](../../../research/electromagnetic/DEVICE.md#what-can-be-bounded) gives a finite maximizing size under a fixed positive gap and a finite oscillator-strength assumption for independent spheres. It also gives a loose conditional ceiling with a nonzero vacuum exclusion. **No universal material or topology limit has been established.**

## Run history and next step

Started from `5445656`. The [manifest](manifest.json) records per-run revisions and settings. The first finalist invocation repeated only the controls. The corrected invocation included every leader. The first nonlocal job rejected its independent-interface approximation. The corrected job kept longitudinal transmission. Both failed or superseded attempts remain in the private run tree. The three two-card jobs completed 68, 335 and 140 cases in 33, 105 and 57 seconds per card, **0.1083 allocated GPU-hours** total using manifest wall times, including startup. Peak sampled GPU memory was 3213 and 3103 MiB. No active jobs remain.

The next discriminating measurement is a broadband optical characterization of aluminum and its oxide on the intended fabrication process. Then compare a periodically coupled, coated freeform pair against spheres at matched gap, material mass and minimum physical wall thickness. The current advantage concerns volume under nominal thickness. The leading deformed cell consumes more metal than its spherical control.
