# Clearance changes the optimum

[Offline 3D explorer](report.html) · [Radial result](../../../research/electromagnetic/TRANSITIONS.md) · [Bounds and exclusion](../../../research/electromagnetic/CLEARANCE.md) · [Dispersive model](../../../research/electromagnetic/DISPERSION.md) · [Reproduction](../../../scripts/campaigns/electromagnetic/README.md#variable-clearance)

**At clearance 0.20 L, a concentric inner wall of radius 0.490 L beats both the closest admissible wall and complete removal.** This result has a computer-assisted interval certificate in the neutral, zero-temperature perfect-conductor model. Changing material or temperature changes the preferred radius. Reducing the exclusion from a fixed wall also increases measured negative energy, even without any design change.

Densities are in $\hbar c/L^4$, integrated energies in $\hbar c/L$, dimensions in $L$. Target volume is 0.027 and interface area at most 18. Compare geometries only at fixed target and clearance. Open the downloaded HTML in a browser. It embeds the displayed data and needs no network access.

## 1. Hollow target, fixed inner target radius 0.75

| Clearance | Offset mean | Removed mean | Best radius found | Best mean | Gain over offset |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.35 | −0.114762 | −0.138380 | 0 | −0.138380 | 20.58% |
| 0.25 | −0.314658 | −0.356069 | 0.323312 | −0.357169 | 13.51% |
| 0.20 | −0.662491 | −0.667360 | 0.490228 | −0.700909 | 5.80% |
| 0.15 | −1.846618 | −1.504610 | 0.593362 | −1.850766 | 0.22% |
| 0.10 | −8.421456 | −4.759188 | 0.650000 | −8.421456 | 0% |

At 0.50 even the outer wall exceeds the area ceiling. [Grid](layer.csv) and [stationary search](optimum.csv) compare endpoints and sign changes in the radius derivative. The first uses fractions of the offset radius through 0.005 clearance. The second uses 41 probes followed by Brent root finding at 20 clearances. Non-sign-changing roots or narrow wells can escape this search.

At 0.20 the [validated trial at 0.490](interior.csv) gains 5.799% over offset and 5.027% over removal. The minimum must be interior. Its exact position and uniqueness remain open. Direct radial volume integration gives −0.70090929843913 at 0.49022809. Independent faceted currents at 0.490 gave −0.61808 versus −0.58791 removed and −0.57211 at offset. These meshes recover the ranking with substantial absolute bias.

The onset of benefit from inserting a tiny conductor lies at [0.2664445745–0.2664445746](dipole_transition.csv). The [endpoint tie and offset stability thresholds](crossings.csv) are numerically distinct. See [the proof](../../../research/electromagnetic/TRANSITIONS.md) and [mode ledger](terms.csv). The [incomplete ledger](incomplete.csv) stops before the unresolved 45th mode. A revised quadrature and analytic tail succeeded twice.

![Selected inner radius against clearance](radius.svg)

## 2. Cube target, side 0.30

| Clearance | Cube enclosure | Circumscribing sphere | Uniform rounded offset |
| ---: | ---: | ---: | ---: |
| 0.50 | −0.10231 | −0.12695 | −0.16557 |
| 0.35 | −0.31031 | −0.32561 | −0.47076 |
| 0.25 | −0.82843 | −0.72216 | −1.18801 |
| 0.20 | −1.53461 | −1.16470 | −2.12729 |
| 0.15 | −3.26862 | −2.03411 | −4.36813 |
| 0.10 | −8.88279 | −4.00766 | −11.43722, ranking unresolved |
| 0.05 | −42.798 | −9.827 | rejected for ranking |
| 0.025 | −185.22 | −18.394 | rejected for ranking |
| 0.01 | −1195.33 | −31.527 | rejected for ranking |
| 0.005 | −4809.11 | −41.216 | rejected for ranking |

[CPU references](volume.csv) use images and spherical waves. Relative coarse-to-fine changes were under 0.0001% for the moving sharp cube and 0.063% for the sphere. The separate `ball` rows use a **filled spherical target** of equal volume. The shape comparison uses `circum` for the sphere containing the cube.

The [FP64 screen](fields.csv) compares nine analytical families by discrete search at each clearance, including a prolate enclosure, two alternative roundings, face, edge and corner lifts and a corrugation. In solver coordinates all lengths are multiplied by $0.35/h$ and physical densities recovered with the fourth power of that factor. Use [the exact definitions](../../../src/casimir_search/em/gap_shapes.py). The oval area is an upper bound. Nonnegative radial lifts preserve clearance. The analytic surface area uses quadrature for the lifts. Stages 0 and 1 use 12 and 18 nodes per cubed-sphere edge and 5 and 7 probes per octant axis. Stage 2 changes source depth as well as increasing to 22 and 9.

* Through 0.15 the offset leads the sampled cube families. At 0.15 the refined offset gives −4.36438. Surface currents give −4.24963. A small lift's cost can be smaller than the absolute solver discrepancy. This is limited support for the convex-target conjecture.
* The [distance audit](floor.csv) flags 462 sampled values in 13 cases even using the common minimum clearance alone. For instance, at 0.01 the most negative offset sample was −105.6 million versus a conservative lower bound near −6.80 million. No case passing this necessary condition is automatically reliable.
* At 0.10 the corner lift swings from −11.098 to −11.664 while the offset moves from −11.437 to −11.407. The two solvers disagree on the wave ranking. At 0.05 the corner lift shifts from −66.19 to −79.81. At 0.01 the offset changes from +4149.62 to −1.60 million. Some of these predictions violate the pointwise [distance bound](bound.csv). Preserve them as failures. No small-gap freeform discovery is claimed.
* At 0.25, 0.20 and 0.15 a through-port of diameter 0.08 and six separated panels with gap 0.04 both lost to the closed current control. At 0.20 the means were −1.978, −0.377 and −2.084 respectively. Remeshing contributes to paired shifts. There was no basis for a larger many-body campaign.
* For the separate [70° open bowl](../../../research/electromagnetic/CONVEXITY.md), a 0.05 recess at clearance 0.20 moves −0.96235 to −0.97535 with sources and −0.85803 to −0.87399 with currents. The 1.35–1.86% gain is smaller than the earlier 2.4% at 0.35. At 0.15 the changes are +0.01021 and −0.04073. The reversal is unresolved. There is no interval proof for the bowl.

## 3. Amount versus intensity

At fixed cube side 1, reducing exclusion from 0.010 to 0.005 changes the negative integral from 106.18 to 429.33. For a fixed sphere of radius 0.5 it goes from 105.60 to 423.60. No geometry has moved. The finest fixed cube mean still changes by 0.24% across rules. The leading divergence is inverse square in both models. It is an edge effect in the sharp cube and a curved surface effect in the sphere.

![The rescaled integral tends toward a nonzero constant](exclusion.svg)

[Size grid](capacity.csv) at minimum target clearance 0.10, area at most 18, common wall exclusion 0.025, comparing 13 sizes of each shape:

| Metric | Sphere at area ceiling | Cube at area ceiling |
| --- | ---: | ---: |
| Negative integral | 40.432 | 29.133 |
| Negative volume | 6.7403 | 4.7590 |
| Volume below −10 | 0.7169 | 0.2460 |
| Volume below −100 | 0.1023 | 0.0504 |
| Volume below −1000 | 0 | 0.00429 |
| Peak on retained closure | −188.09 | −12158.54 |

The largest sphere won on total amount. The smallest admissible sphere gave the lowest coefficient of variation, about 1.70. Sharp cube corners gave the most extreme peaks at every tested size, with almost indistinguishable maxima. At threshold 10,000 they form eight separate regions totaling about $7.2\times10^{-8}$ at the largest cube. The size ranking there is unresolved. Use [graded threshold interpolation](threshold.csv) in preference to raw indicator sums. For example, 120 versus 280 nodes give 0.004298 versus 0.004291 below −1000. In the sphere table treat volumes below roundoff with zero components as zero. The [weighted distribution archive](curves.npz) preserves every quadrature step up to permutation symmetry for the moving and fixed CPU reference cases.

## 4. Stress and materials

The [hollow profiles](profiles.csv) at 0.20 separate fixed-target and whole-annulus scores. On the target, mean radial null stress is −0.744 with removal, −1.392 at the density optimum and −2.044 at offset. A density winner need not minimize a directional null projection. For the optimum the radial target integral is −0.00529 and the target negative integral 0.018925. Across the surrounding annulus excluding 0.05 from each wall, negative and positive magnitudes are 7.843 and 3.596, signed −4.247 and ratio 2.18. Rays terminate at finite endpoints. No complete ANEC violation is inferred.

[Plane controls](plates.csv) span 10 nm to 100 μm. At a 10 μm gap and zero temperature the gold fit gives a central 30% mean of −0.00209 for bulk and +0.00438 for 50 nm films. At 10 nm the hydrodynamic Drude model changes the predicted load from −9068 to −8668 Pa. These are sensitivity tests. The 560 plane cases include both quadratures.

[Bulk curved cases](bulk.csv) cover 756 evaluations at zero temperature. [Thermal search](thermal.csv) covers 2,928 evaluations of 24 radii. Compare [cold](planar_limit.csv) and [warm](warm_limit.csv) large-radius limits. The two sphere rules differed by less than $6.3\times10^{-8}$ in zero-temperature means. This says nothing about optical-fit error.

At $L=10$ μm, the hollow target spans 7.500–7.538 μm and the outer conductor radius is 9.538 μm. Each row selects the lowest grid mean including thermal radiation.

| Model | Inner radius | Mean J/m³ | Negative J | Equivalent magnitude kg |
| --- | ---: | ---: | ---: | ---: |
| Ideal 0 K | 4.902 μm | −2.216 × 10⁻⁶ | 5.983 × 10⁻²³ | 6.66 × 10⁻⁴⁰ |
| Gold fit 0 K | 4.000 μm | −1.061 × 10⁻⁶ | 2.864 × 10⁻²³ | 3.19 × 10⁻⁴⁰ |
| Gold fit 4 K | 3.750 μm | −9.109 × 10⁻⁷ | 2.459 × 10⁻²³ | 2.74 × 10⁻⁴⁰ |
| Gold fit 300 K | removed | +1.882 × 10⁻⁵ | 0 | 0 |

All sampled 300 K Au, Ag and Al means were positive, even before adding the bath at the grid minima. The 4 K run retains the same optical parameters and is not calibrated to a cryogenic sample. See [physical dimensions, signed energies, principal pressures and interaction loads](physical.csv). The two SI rechecks differ by at most $1.2\times10^{-8}$ in dimensionless mean. For the 0 K gold example, the changes in vacuum-side normal stress are −3.58 and −0.325 μPa at the inner and outer walls. Complete apparatus energy, mechanical support, self loads and stability have not been evaluated. The [dispersion note](../../../research/electromagnetic/DISPERSION.md) details the boundary conditions, limitations and sources.

## 5. Evidence and limits

[Manifest](manifest.json) records commands, revisions and versions. All jobs ran on cluster CPUs or two H100s. GPU time was 226 + 185 seconds per card, 0.2283 allocated GPU-hours total. The 204 exploration and 84 verification cases passed field replay, including physically unresolved meshes. Numerical inputs were deterministic. [Tensor arrays](stress.npz) by case key contain x, y, z, volume weight, density, xx, yy, zz, xy, xz, yz. The missing time-space entries vanish. Source cube cases use octant symmetry, source bowl cases use quarter turns. [Radial profiles](profiles.npz) contain radius, volume weight, density, radial and tangential pressure. The `delta=0` label there selects the target, never the unregularized cavity.

Further work should resolve the tight-gap kernel and the bowl residuals before scaling up shape search. This campaign screened perforations, segmentation, corrugations and nested structures. It did not optimize arbitrary meshes by level sets or adjoints, certify the connected bowl, validate thin curved dispersive shells or settle convex optimality. No paper was drafted.
