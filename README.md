# Inverse Design of Three-Dimensional Casimir Geometries for Maximizing Negative Vacuum Energy Density

**CasimirSearch** is a computational inverse-design project in quantum field
theory. [Project status](STATUS.md) · [Repository map](MAP.md) · [Architecture](ARCHITECTURE.md) ·
[Electromagnetic study](research/electromagnetic/STATUS.md) · [Scalar study](research/shapes_3d/STATUS.md)

[Light propagation dashboard](results/electromagnetic/light-01/report.html) · [Results](results/electromagnetic/light-01/README.md) · [Phase, pulse and front](research/electromagnetic/LIGHT.md)

**Can light get through sooner?** A favorable part of an ideal periodic
tunnel advances the phase by about 5.9 × 10⁻⁴⁴ seconds. The whole
period produces a net delay. Both independent open-guide calculations
also predict a delay. A separate pulse experiment in the model found
no earlier peak. No faster-than-light signaling was demonstrated.
Open the comparison offline with
`xdg-open results/electromagnetic/light-01/report.html` on Linux.

[Smooth tunnel dashboard](results/electromagnetic/tunnels-01/report.html) · [Results and uncertainties](results/electromagnetic/tunnels-01/README.md) · [Maxwell bound and curvature response](research/electromagnetic/TUNNELS.md)

**Where does the positive stress return?** In a gently varying ideal
guide, wider crests contribute negative axial null stress and narrower
throats contribute more positive stress. A weak periodic ripple came
within 0.135% of balance. Open ends added large positive peaks. No
complete-ray violation survived the checks. The independent methods
still disagree on the size of the finite effect. Run
`xdg-open results/electromagnetic/tunnels-01/report.html` on Linux
to explore 128 trajectories offline.

[Open-channel dashboard](results/electromagnetic/passages-01/report.html) · [Results and signed integrals](results/electromagnetic/passages-01/README.md) · [Conditional strength–length bound](research/electromagnetic/PASSAGES.md)

**An open vacuum passage can have a negative central stretch in both
Maxwell models.** For an 80 nm through-hole at zero temperature, the drilled
sphere averages −0.43 to −0.51 J/m³ of axial null stress over the central
100 nm. The complete integral is positive in every tested case. Repeating
chambers adds separated negative stretches and stronger positive peaks.
Run `xdg-open results/electromagnetic/passages-01/report.html` on Linux
to compare the four finalists offline.

[Whole-device study](results/electromagnetic/devices-01/README.md) · [Interactive dashboard](results/electromagnetic/devices-01/report.html) · [Leaderboards](results/electromagnetic/devices-01/leaders.csv) · [Mathematical notes](research/electromagnetic/DEVICE.md)

**A small change in shape lets more chambers fit.** At 300 K and
50 nm minimum gap the leading separate-shell model predicts a signed
sum of −2.927 mJ in selected cores per cubic metre of device. It uses
gently deformed FCC cells with a 366 nm reference diameter and 34 nm
nominal wall. That is about 3% more negative than the best periodic
sphere tested. A modeled oxide layer and film data affect the result
more than the geometry. A separate connected block with 34 nm webs
gives −5.655 mJ/m³ but uses about twice as much Al. The device's total
energy is unknown.

Open the whole-device dashboard in a browser with
`xdg-open results/electromagnetic/devices-01/report.html` on Linux.
Choose **FCC layer** to see how the cells fit together, or **Radial fields**
to inspect the sign changes in spherical chambers.

[Cellular structures](results/electromagnetic/cells-01/README.md) · [Offline 3D dashboard](results/electromagnetic/cells-01/report.html) · [Scaling and coupling](research/electromagnetic/CELLULAR.md) · [Literature](research/electromagnetic/CELL_REVIEW.md)

**Can microscopic chambers sustain negative energy on a macroscopic scale?**
A 500 nm spherical void with a 50 nm aluminum wall gives a modeled
−0.1001 J/m³ in its central 150 nm diameter at 300 K. Widening the
observation diameter to 300 nm reverses the sign. Packing the smaller
cores into a 1 m cube gives an estimated −0.911 mJ in just 0.91% of
the device volume. That estimate excludes fields elsewhere and carries
no implication of negative device mass. Ideal independent cells scale
linearly. All nine tested aperture networks weakened the central effect.

To explore the chambers, open the downloaded dashboard in a browser.
From a Linux checkout, run
`xdg-open results/electromagnetic/cells-01/report.html`.

[Variable-clearance results](results/electromagnetic/clearance-01/README.md) · [Interactive 3D explorer](results/electromagnetic/clearance-01/report.html) · [Distance bounds](research/electromagnetic/CLEARANCE.md) · [Material models](research/electromagnetic/DISPERSION.md)

**Clearance changes the optimum.** At 0.20 L, a concentric inner wall
of radius 0.490 L beats the uniform offset by 5.799% and complete
removal by 5.027% on the hollow target. Both comparisons have interval
certificates for perfect conductors at zero temperature. The optimal
radius shifts with dispersion. None of the tested Au, Ag or Al spherical
designs had a negative target mean at 300 K.

Allowing arbitrarily small clearances gives an unbounded ideal-conductor
objective even for the simple cube. Compare physical designs at fixed
distance, material, temperature and observation region. Download the HTML
and open it in a browser to rotate the cutaway and explore the data.

[Certified hollow layers and bowl checks](results/electromagnetic/convex-01/README.md) · [Radial theorem](research/electromagnetic/RADIAL.md) · [Convex targets](research/electromagnetic/CONVEXITY.md)

At clearance 0.35 L and inner target radius 0.75 L, removing the inner wall increases the negative
mean magnitude by **20.58%**. The open bowl gains about 2.4% numerically
while keeping one connected wall.

[Uniform-offset results](results/electromagnetic/gradient-01/README.md) · [Interactive boundary maps](results/electromagnetic/gradient-01/report.html) · [Mathematical argument](research/electromagnetic/OFFSET.md) · [Prior work](research/electromagnetic/PRIOR_WORK.md)

**A hollow target defeats the universal offset rule.** Shrinking its inner
conductor lowers the mean energy even at fixed wall count. The filled ball
has the opposite first-order sign. For the original cube, the offset remains
the best tested design at 0.35 L. Convex-target optimality is open.

[Enclosure results](results/electromagnetic/shells-01/README.md) · [3D sensitivity map](results/electromagnetic/shells-01/report.html) · [Maxwell comparison argument](research/electromagnetic/ENCLOSURES.md)

[Six-wall results and seam checks](results/electromagnetic/mechanism-01/README.md) · [Explore interaction orders](results/electromagnetic/mechanism-01/report.html)

## Research objective

**How negative can vacuum energy become within a prescribed region of
empty space, and what physical configurations approach this limit?**

We aim to determine the maximum achievable magnitude and spatial extent
of negative vacuum energy density induced by the Casimir effect. We vary
the number, shape, topology, orientation and spatial arrangement of
interacting boundaries. The ultimate aim is to identify optimal geometries
and establish quantitative physical limits on achievable negative energy
distributions.

## Mathematical formulation

For a fixed target volume $V$ and a specified observer, find a geometry
$\mathcal G$ that minimizes the signed renormalized vacuum energy in $V$.

$$
\boxed{
\mathcal G^* =
\underset{\mathcal G \in \mathcal A}{\arg\min}
\int_V \langle T_{00}(\mathbf{x})\rangle_{\mathrm{ren}}\,d^3x
}
$$

The feasible set $\mathcal A$ specifies minimum boundary separation,
material properties, available material volume and clearance from the
target region. With $V$ fixed, minimizing this integral also minimizes
the mean density. Positive contributions count toward the total. A search
finds the best tested configuration. Establishing a physical limit requires
a separate bound or argument ruling out better feasible geometries.

## Three objectives for FTL research

1. **Negative energy density.** Minimize the volume integral of the
   renormalized energy density $\langle T_{00}\rangle$ in the chosen frame.
2. **Null energy condition violation.** For a fixed null vector $k$, minimize
   the mean of $\langle T_{\mu\nu}\rangle_{\mathrm{ren}} k^\mu k^\nu$.
   This quantity is relevant to wormhole and warp-drive research. Check the
   complete null ray separately.
3. **Spatial scalability.** Enlarge the target region and measure how much
   of it stays below a chosen negative density threshold. Track intensity,
   material budget and clearance as the region grows.

**The preliminary simulation addresses objective 2.** In this static model
the null stress includes axial pressure as well as energy density. A negative
null stress alone establishes neither negative $T_{00}$ nor a mechanism for
faster-than-light travel.

## Electromagnetic simulation

### Clearance-matched enclosures

**The uniform offset remains the best supported enclosure for the 0.30 L cube.**
Its estimated mean is −0.471 ℏc/L⁴ with 0.35 L clearance and area 4.0586 L².
Across nine target geometries, the shortlisted deformations produced no verified
gain. All 98 sampled outward displacements weakened the mean. This gives
numerical evidence for a design rule. Global optimality remains open.

At fixed volume 0.027 L³, a spherical target surrounded by its offset sphere
had the most negative mean (−0.56334). An ellipsoidal target had the
strongest least mean null contraction (−0.90394). These are different
objectives. [Full results](results/electromagnetic/shells-01/README.md) ·
[Matched uncertainty](results/electromagnetic/shells-01/paired.csv) ·
[Open the interactive map locally](scripts/campaigns/electromagnetic/README.md#clearance-matched-shells)

### Phase 6 · Fixed area and six-wall interactions

[Six-wall results](results/electromagnetic/mechanism-01/README.md) ·
[Explorer](results/electromagnetic/mechanism-01/report.html)

Earlier work held area at 18 L². The new clearance series treats it as an
upper bound. Rankings stay separate across these constraints.

### Phase 5 · More than two boundaries

[Research report](results/electromagnetic/topology-01/README.md) ·
[Interactive comparison](results/electromagnetic/topology-01/report.html) ·
[Wall and paired controls](results/electromagnetic/topology-01/channel/scores.csv) ·
[Resolution checks](results/electromagnetic/topology-01/resolution/scores.csv) ·
[Protocol](research/electromagnetic/TOPOLOGY.md)

**Six separate faces around the target led both objectives.** Two
independent MAP-Elites searches favored adding side walls. A follow-up
sweep added smaller end faces and varied the rim gaps. The best
configuration reached **5.10 times the magnitude** of the strongest
two-sheet density tested on the same target rule.

| 20³ midpoints and 48 frequencies | Mean density | Least mean null stress |
| --- | ---: | ---: |
| Two flat sheets | −0.011603 | −0.038930 |
| Phase 4 trial 14020 | −0.011811 | −0.035130 |
| Two equal compact depressions | −0.020016 | −0.036482 |
| Four bodies, B100 | −0.048475 | −0.097642 |
| Four bodies, B196 | −0.046528 | −0.100049 |
| Six bodies, rim gap 0.10 | **−0.102086** | **−0.164353** |

Both columns use ℏc/L⁴. All layouts have area 18, a central cube of
side 0.30 and at least 0.35 clearance. The new comparison permits
a 0.10 gap between neighboring rims while opposing plates remain
at least one unit apart. This change matters. The four-body control
with all gaps at least one unit lost its advantage. These are
finite-volume, static ideal-conductor calculations. They establish
neither a universal optimum nor a complete-ray violation.

Download the [standalone HTML](results/electromagnetic/topology-01/report.html)
and open it in a browser to rotate the eleven finalists, compare both
rankings and inspect the gap sweep. With a local checkout, run
`google-chrome results/electromagnetic/topology-01/report.html` from
the repository root.

### Phase 4 · Evolution of two sheets

[Phase 4 report](results/electromagnetic/evolve-01/README.md) ·
[Interactive field explorer](results/electromagnetic/evolve-01/report.html) ·
[Rankings](results/electromagnetic/evolve-01/leaderboards.csv) ·
[Spline coefficients](results/electromagnetic/evolve-01/coefficients.json) ·
[Trial 14020 STL](results/electromagnetic/evolve-01/stl/trial-14020.stl)

**Both evolutionary runs favored a single shallow depression facing
a flat sheet.** At fixed area, clearance, minimum gap and target volume,
trial 14020 reached a mean of **−0.01182124342** with a central depth
of 0.03399 minimum gaps. The two H100s screened 16,096 proposals plus
ten controls. The 60 refined designs include every leading proposal
and representatives of all five contact families.

The mean was **1.788% more negative than flat plates** on the primary
20³ calculation. That advantage survived seven paired checks. The extra
**0.01943% over Phase 3 remains unresolved**. It changed sign on one
independent mesh and was smaller than the paired numerical spread.
Flat plates still led the mean null-stress ranking. Download the
interactive report and open it locally to inspect the shapes, fields,
history and numerical sensitivity.

### Phase 3 fixed designs

[Independent sheet results](results/electromagnetic/deform-01/README.md) ·
[Explore the 45 geometries](results/electromagnetic/deform-01/report.html) ·
[Interactive mesh and sign report](results/electromagnetic/quadrature-01/report.html) ·
[Field equations and units](research/electromagnetic/METHOD.md) ·
[Run the solver](scripts/campaigns/electromagnetic/README.md)

**A shallow depression in one sheet produced a 1.77% more negative
mean than flat plates** in a finite, ideal-conductor calculation. The
opposing sheet was flat. The area of each sheet, minimum separation,
minimum target clearance and target volume were held fixed. The local
separation varied. Flat plates still gave the strongest mean null-stress
violation. These are exploratory numerical results.

| 12,544 triangles and 20³ probes | Flat pair | Depth 0.03 |
| --- | ---: | ---: |
| Mean energy density | −0.01161364 | −0.01181899 |
| Integrated negative energy magnitude | 0.000313568 | 0.000319113 |
| Least mean null stress | −0.03895965 | −0.03558611 |

The [two-sheet solver](src/casimir_search/em/pair.py) accepts independent
5 × 5 spline nets and reproduces the six previous mirror means within
6.6 × 10⁻¹⁵. The [fixed sweep](results/electromagnetic/deform-01/leaders.csv)
tested 37 designs. [Eight additional depths](results/electromagnetic/deform-01/extended.csv)
tested whether a fast screen preserves close rankings. The best neighboring
depths are too close to declare a unique optimum. Phase 4 compared two
current discretizations. They share the Green function and panel
quadrature, so a separate open-boundary implementation would be valuable.

In the first [equal-area comparison](results/electromagnetic/quadrature-01/README.md#first-comparison-at-equal-sheet-area),
flat plates gave a negative mean 6.67 times as large in magnitude as one
prescribed paraboloid pair. Both had the same minimum gap, material area
and target clearance. The curved negative fraction changed from 80.0%
to 86.4% when doubling the sampling grid. Interpolated crossings suggest
about 85%. The depression and the original paraboloid are distinct
profiles. The [Phase 4 protocol](research/electromagnetic/METHOD.md#evolution-of-two-sheets)
uses the depression and flat plates as matched controls.

The FP64 batched solver accepts STL surfaces, B-spline patches, plates
and hollow shells. It computes the total static electromagnetic tensor
and separate electric and magnetic energy contributions on CPU or CUDA.
The original CPU path also calculates forces and interaction energy.
In the [warm 500-triangle benchmarks](results/electromagnetic/convergence-01/warm.csv)
a single H100 ran the field calculation 23–25 times faster than a single
CPU thread. Both devices passed the pointwise checks.

Download the [initial Phase 2 report](results/electromagnetic/convergence-01/report.html)
and open it locally to explore all 19 refinement series. The
[Phase 1 map viewer](results/electromagnetic/compare.html) shows nine
preliminary maps with selectable fields and slices.

## Scalar experiment

We compare six triaxial ellipsoids with equal-volume spheres at fixed
clearance in a massless Dirichlet scalar field. Each family has its own
optimized height.

[Download the interactive 3D viewer](results/shapes_3d/pilot/Casimir-3D.html)
and open it locally to rotate the four supplied configurations. The viewer displays precomputed data.

## Pilot comparison

The supplied CPU study reports the following dimensionless scores multiplied
by 1,000. The target is a cylinder of radius 0.35a and half-height 0.4a,
where a is the tube radius. The full-ray integral includes both infinite tails.

| Design | Minimal mean | Conformal mean | Full ray, minimal |
| --- | ---: | ---: | ---: |
| Staggered spheres | −1.471 | −0.093 | +0.893 |
| Staggered ellipsoids | −1.734 | −0.110 | +1.101 |
| Aligned spheres | −1.488 | −0.106 | +0.876 |
| Aligned ellipsoids | −1.752 | −0.123 | +1.084 |

The aligned ellipsoids give a 17.7% larger negative magnitude than the
aligned spheres in the minimal model. Both shape parameters reached their
search bounds. The complete-ray integral remains positive. These results
apply to the tested scalar configurations. Electromagnetic performance
and global optimality remain open.

The [two-H100 pilot](results/shapes_3d/gpu-pilot-01/README.md) completed 1,246
evaluations, with all 24 rechecks agreeing with CPU stress and ray values
within 3.86 × 10⁻¹⁶ absolute. See [study status](research/shapes_3d/STATUS.md)
for reproduction, [methods](research/shapes_3d/PLAN.md) for definitions and
the [supplied data](results/shapes_3d/pilot/README.md) for the numerical tables.

## Run locally

Use Python 3.10 or later and uv. The default installation is CPU-only.

```bash
uv sync --locked
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python scripts/campaigns/shapes_3d/smoke.py
```

The [campaign guide](scripts/campaigns/shapes_3d/README.md) covers CPU
reproduction, a bounded two-GPU search and independent numerical checks.
The [geometry preview](scripts/campaigns/shapes_3d/preview.py) is a separate
spheroid example. Run it with `.venv/bin/python scripts/campaigns/shapes_3d/preview.py`.

[Repository map](MAP.md) · [Agent instructions](AGENTS.md) ·
[Perforated plate benchmark](research/apertures/STATUS.md)

Cluster details stay in the Git-ignored `CLUSTER_GPU.local.md` on configured
workstations. Synchronize project files through Git push and pull only.
