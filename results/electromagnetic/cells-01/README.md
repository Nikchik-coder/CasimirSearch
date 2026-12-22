# Cellular Casimir structures

[Offline 3D dashboard](report.html) · [Derivation and reference checks](../../../research/electromagnetic/CELLULAR.md) · [Literature review](../../../research/electromagnetic/CELL_REVIEW.md) · [Reproduction](../../../scripts/campaigns/electromagnetic/README.md#cellular-structures)

**A small spherical chamber can have a negative central mean at room temperature in the local optical model. The sign changes when the measurement region grows.** The calculations give no evidence for a large collective gain. This study counts field energy inside specified pieces of the vacuum. It does not establish negative energy for the device as a whole.

Download `report.html` or open the checked-out file directly in a browser. All data are embedded. The dotted circle marks the scoring core. For the default 300 K Al design, change **Core diameter / void** from 30% to 45% and then 60% to see the sign change without moving any wall. The amber part of the 500 nm Al example has positive energy. Switching to null stress changes the observable on the same geometry. The device-size selector changes the number of copies. X, Y, Z and Explode affect the preview only.

## Room-temperature result

The leading sphere in the device grid has a 500 nm **inside diameter**, a 50 nm aluminum wall and a 150 nm diameter observation ball. Across that ball the 300 K signed mean is **−0.100114 J/m³**, including the free bath. The thermal model keeps the normal-metal optical fit fixed. There is no measurement of a fabricated sample. The earlier positive 300 K result concerned a different hollow observation layer.

| Observation diameter | Mean J/m³ | Estimated range with external nonmagnetic conductors J/m³ | Negative volume in isolated mask | Negative z-null volume |
| ---: | ---: | ---: | ---: | ---: |
| 150 nm | −0.100114 | −0.101912 to −0.099752 | 100% | 100% |
| 225 nm | −0.067026 | −0.069464 to −0.066543 | 100% | 99.39% |
| 300 nm | +0.088421 | +0.084409 to +0.089209 | 43.05% | 43.16% |

The isolated radial density crosses zero near radius 113.3 nm by interpolation. The sampled negative region and the fixed-z violating region each form one component inside this chamber. Metal separates them from neighboring cores. At 300 nm diameter the positive part overwhelms the negative part. Integrating a box of such chambers without specifying the sampling region would hide that result. See [radial checks](radial_check.csv), [connectivity on three grids](regions.csv) and [external comparison](exterior.csv).

At a fixed 150 nm measurement diameter, 500 nm Au and Ag cavities with the same wall thickness give −0.02510 and −0.03252 J/m³. At a fixed **fractional** mask of 30% diameter, Al changes from −0.006979 J/m³ at 1 µm cavity diameter to −0.0000715 at 2 µm and +0.0000686 at 2.5 µm. A 100 nm Al wall improves the isolated 500 nm result to −0.10076 J/m³ but uses space and material that could hold more chambers. The 500 nm grid winner is at the lower modeling cutoff. No optimal microscopic length follows.

The [two radial resolutions](voids.csv) differed by at most 3.53 × 10⁻⁹ in dimensionless mean. Direct four-amplitude matching plus pressure conservation and separate radial volume integration agreed to 2.1 × 10⁻¹³ or better across 378 checks. These share the optical input. The [external comparison](../../../research/electromagnetic/CELLULAR.md#external-conductors) bounds the correction to the **signed spherical mean** under stated assumptions. Its numerical endpoints are FP64 estimates without interval certification. Model error could exceed discretization error.

## How much fits in a device

[Device table](devices.csv) · [All 1 cm designs](search.csv) · [Seven-objective front](pareto.csv) · [Scaling A and B](scaling.csv) · [Shared walls](sharing.csv)

In the screened 300 K grid the largest negative core sum is the FCC array of those 500 nm Al chambers with 50 nm walls and 50 nm of space between shells. The following **isolated-shell projections** use the central 30% diameter convention. The positive integral there vanishes to sampling resolution, so the signed integral is the negative of the listed magnitude. Each row has normal-metal temperature 300 K, a peak sampled absolute principal **core** stress of 0.03642 Pa and a minimum mean null stress of −0.13349 J/m³. The net load across a curved metal wall is unknown. A local core pressure cannot supply it.

| Side | Chambers | Metal kg | Interior void | Negative core / device | Negative magnitude J | Signed core sum / device J/m³ | Field equivalent kg |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 mm | 5,144,554,688 | 6.6184e−7 | 33.67% | 0.9091% | 9.102e−13 | −9.102e−4 | −1.013e−29 |
| 1 cm | 5,148,813,424,608 | 6.6239e−4 | 33.70% | 0.9099% | 9.109e−10 | −9.109e−4 | −1.014e−26 |
| 10 cm | 5,149,594,447,930,206 | 0.66249 | 33.70% | 0.9100% | 9.110e−7 | −9.110e−4 | −1.014e−23 |
| 1 m | 5,149,608,649,085,272,064 | 662.49 | 33.70% | 0.9100% | 9.110e−4 | −9.110e−4 | −1.014e−20 |

For a 1 m cube the exterior comparison gives an estimated **−0.9274 to −0.9078 mJ** in the selected cores. The isolated projection is −0.9110 mJ. The volume of the mask matters as much as its mean. On that same 1 m projection, the wider 225 nm balls cover 3.071% of device volume and sum to **−2.059 mJ** (exterior estimate −2.133 to −2.044 mJ). The 300 nm balls sum to **+6.437 mJ**. Integrating the signed profile to its first interpolated zero via radial pressure gives about 2.060 mJ of negative magnitude, versus 2.066 mJ from clipping at 24 quadrature nodes. The latter is accompanied by about 8.503 mJ of positive energy inside the 300 nm balls. Enlarging the mask reallocates which vacuum is counted. It does not create any energy.

The same geometry with the 0 K normal-state fit gives −1.3505 mJ, a reference extrapolation for aluminum. In the 1 kg conductor-only calculation at 300 K, the Al design gives approximately 1.375 µJ per kg. At fixed individual shells, changing packing increases the number per device volume while leaving this ratio essentially unchanged. The 1% support-volume scenario adds 27 kg in 1 m³. The field mass scale is about 23 orders of magnitude below the metal mass. Wall and bath stresses, binding and support strain preclude inferring apparatus mass from the core sum.

**Scaling.** For sealed, fixed, independent perfect-conductor cells the exponent is exactly 1 under the [direct-sum assumptions](../../../research/electromagnetic/CELLULAR.md). One 1 µm cube has 2.64887 × 10⁻²² J of negative magnitude in its 0.30-side core. A billion yield 2.64887 × 10⁻¹³ J and signed integrated fixed-direction null stress −3.53183 × 10⁻¹³ J. At fixed external volume the ideal exponent 4/3 comes entirely from shrinking each cell. The prescribed array sizes through one billion use analytic replication. Wall area per cubic cell approaches half the independent value. At equal mean unit cell volume the flat A15, BCC and cubic motifs use about 2.648, 2.657 and 3.000 area units per cell in the bulk. A15 uses unequal unrelaxed polyhedra. No relaxed-foam optimum is implied.

## What changes with coupling

All nine [connected layouts](channels.csv) made central density and the least fixed-direction null stress **less negative** than sealed controls at each tested resolution. Units here are $\hbar c/L^4$. For two unit cubes and a 0.20 L thick partition the highest-resolution sealed control gave −0.309872, versus −0.310313 by images.

| Square bore side / L | Two-cell mean | Loss of magnitude | Change in mean vs sealed | Previous GPU change | Center-to-center null integral in ℏc/L³ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.20 | −0.307058 | 0.91% | +0.002814 | +0.003061 | +41.04 |
| 0.40 | −0.295236 | 4.72% | +0.014636 | +0.015184 | +3.78 |
| 0.60 | −0.274523 | 11.41% | +0.035349 | +0.035042 | +0.689 |

The aperture changes the boundary as well as enabling propagation. For the 0.40 bore, lost wall area is exactly replaced by the tunnel surface. The two-core correction is +0.0007903 ℏc/L. The trios, staggered passages, four-cell loop and three-axis junction show the same sign. Narrow bores are sensitive to mesh size. The smallest trio correction changes from +0.00638 to +0.00387. Treat the segment integrals as diagnostics, especially near rims. They sample unobstructed paths **inside** a closed device and cannot establish a complete-ray condition.

[Finite stacks](finite.csv) and [periodic stacks](periodic.csv) have measurable coupling beyond one neighbor. For 500 nm gaps and 50 nm Au at 0 K, the first-gap mean changes from 0.07239857 alone to 0.07238871 for two gaps and 0.07238854 for three. The periodic value is 0.07237836. An idealized conducting membrane at constant conductivity instead raises the mean from 0.01784096 to 0.01795414 in 32 gaps. For 1 µm Al gaps with 50 nm films at 4 K the periodic axial null stress is −0.011224 versus −0.011217 alone, although the mean energy is positive. All 45 tested normal-metal film stacks at 300 K had positive means. [Weak-sheet benchmark](stack_check.csv) agrees within 0.001% at conductivity parameter 10⁻⁵. The smallest parameter 10⁻⁷ is less accurate and remains archived.

The [NbTiN comparison](nitride.csv) uses the Mattis–Bardeen intraband correction with two core-permittivity scenarios. For the unit-core scenario, 5 µm void and 50 nm film, 4 K changes from −0.10693 in the normal control to −0.13833 in the superconducting model. At 500 nm the mean stays positive. These scenarios do not supply a calibrated absolute broadband device ranking.

## Polyhedral tests

[All fields](fields.csv) · [Separate comparison protocols](protocols.csv) · [Face, edge and corner probes](features.csv) · [Meshes](mesh.npz)

All eleven convex targets favored the most rounded of the three variants on the fine mesh for their corresponding polyhedral masks. Examples below show sharp, intermediate and nominal uniform-offset means with clearance at least 0.35 L. The target stays fixed **within** a row. Its shape and volume vary between rows.

| Target | Sharp | Intermediate | Full offset |
| --- | ---: | ---: | ---: |
| Cube | −0.31008 | −0.34342 | −0.45655 |
| Tetrahedron | −0.18931 | −0.21362 | −0.31236 |
| Truncated octahedron | −0.42101 | −0.50097 | −0.55582 |
| Rhombic dodecahedron | −0.47902 | −0.50297 | −0.56879 |
| Geodesic | −0.64363 | −0.66520 | −0.67419 |

On the **same spherical mask** of radius 0.15 L the rounded geodesic leads the screened polyhedra at −0.66933, behind the exact-geometry spherical calculation at −0.70581. Its coarse estimate was −0.66507. Equal-volume, area and metal comparisons favor the sharp tetrahedron on rescaled masks, while equal maximum external span favors the octahedron. Those protocols change clearance. They cannot establish a fixed-target optimum. In the cube series the conservative faceting correction dilates the full offset by 0.72%. The previous smooth calculation near −0.471 remains the better reference for that shape.

Edge and vertex enhancements are local. With 0.16 L face-plane margins the cube vertex estimate changes from −6.62 to −7.11 and a face probe changes from −0.24 to −0.37. The sharper-angle cells did not consistently lead. Neither near-corner magnitudes nor very close shape rankings are resolved. An indented nonconvex control has different clearance. The original current solve failed at the first disordered Voronoi pair and exhausted its three attempts. The shortest edges are only 0.0017–0.0034 L. An [independent source study](irregular.csv) used 320 and 680 ray intersections with two azimuths. Three cells missed small faces. A [supplemental run](witness.csv) placed a point inside every missed polygon. At 680 rays the four disordered cells give roughly −0.239, −0.298, −0.234 and −0.300 on the matched ball. The regular FCC cell gives −0.46535 in the source solve versus −0.46474 by currents. The cube gives about −0.293 versus −0.29177. No disordered cell was competitive in this small sample. Preserve the failed meshes and keep the irregular ranking provisional until a second method resolves them.

## Practical next experiment

Start with a supported planar multilayer and independently characterize film thickness, optical response, residual stress and gap uniformity. A force measurement tests a pressure prediction. It does not measure local energy directly. For the higher-scoring geometry, first study a small group of 500 nm Al voids with measured oxide and seam properties and a coupled dispersive 3D solve. The largest apparent benefit currently comes from the chamber geometry and selected accessible volume. Fabricating intact shells, preserving clearance, measuring internal fields and avoiding contamination remain open. No unrestricted optimum, full-device sign or experimentally usable gravitational effect has been established.
