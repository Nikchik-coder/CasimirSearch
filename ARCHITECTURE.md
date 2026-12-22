# Extending CasimirSearch

Keep shape generation, physics, measurement and search independently testable.
[Research objectives](README.md) define what to optimize. [Status](STATUS.md)
says which observables have numerical support.

## Electromagnetic pipeline

| Responsibility | Code | Contract |
| --- | --- | --- |
| Distinguish optical timing observables | [Ray response](src/casimir_search/em/optics.py) · [Retarded transfer](src/casimir_search/em/pulse.py) · [Checks](tests/test_light.py) | Keep the small index correction separate from unity. Compare identical source spectra and receiver positions. A phase shift or pulse peak alone cannot establish front velocity. |
| Separate periodic compensation from openings | [Profiles and clipping](src/casimir_search/em/tunnels.py) · [Helical surfaces](src/casimir_search/em/helical.py) · [Floquet solver](src/casimir_search/em/guide_modes.py) · [Perturbation solver](src/casimir_search/em/ripple.py) · [Sampling](src/casimir_search/em/tube_bounds.py) · [Tests](tests/test_tunnels.py) · [Evidence](tests/test_tunnel_archive.py) | Hold axial clearance fixed. Distinguish pitch, physical length and negative interval. Preserve the two signs, external leads and free thermal reference. Check the straight PEC limit separately. |
| Measure open channels | [Bores](src/casimir_search/em/bore.py) · [Propagation](src/casimir_search/em/passage.py) · [Fourier currents](src/casimir_search/em/ring_current.py) · [Off-axis tensor](src/casimir_search/em/ring_tensor.py) · [Tests](tests/test_passage.py) · [Archive](tests/test_passage_archive.py) | Separate continuous geometry and signed observables from the two field backends. Preserve vacuum leads, bath subtraction, direction, length and clearance across refinements. |
| Score spherical devices | [Radial fields and clipping](src/casimir_search/em/chamber.py) · [Aluminum](src/casimir_search/em/aluminum.py) · [Tests](tests/test_chamber.py) | Inject passive optical functions separately. Integrate both signs and the fixed-axis null stress. Record the mask and units. |
| Match finite shells | [Geometry](src/casimir_search/em/device_geometry.py) · [Galerkin](src/casimir_search/em/cell_modes.py) · [QR](src/casimir_search/em/cell_check.py) · [Oxide](src/casimir_search/em/oxide_cell.py) · [Tests](tests/test_cell_modes.py) | Separate support and pitch from the electromagnetic solve. Compare both trace methods to radial pressure on a sphere. |
| Couple periodic devices | [Bloch waves](src/casimir_search/em/bloch.py) · [Mode conversion](src/casimir_search/em/cell_array.py) · [Shared host](src/casimir_search/em/shared.py) · [Tests](tests/test_bloch.py) · [Evidence](tests/test_device_archive.py) | Preserve translation reciprocity and static shielding. Compare the full scattering matrix to the diagonal solution at identical cutoffs. |
| Tile chambers | [Motifs and cavities](src/casimir_search/em/cells.py) · [Tests](tests/test_cells.py) | Keep motif translations separate from field sampling. Join adjacent chambers by manifold tunnel walls. Count each shared face once. |
| Propagate layered media | [Stacks](src/casimir_search/em/stacks.py) · [Coated spheres](src/casimir_search/em/coated.py) · [NbTiN](src/casimir_search/em/bcs.py) | Preserve the vacuum reference, reciprocal film loads and neutral static sector. Inject the imaginary-axis susceptibility independently of the radial solve. |
| Project devices | [Packing and fronts](src/casimir_search/em/devices.py) · [Archive tests](tests/test_cell_archive.py) | Count complete chambers analytically. Keep mask contributions, metal and support mass distinct. Compare alignment using a fixed direction and record the pressure observable. |
| Measure accessible energy | [Signed measures](src/casimir_search/em/accessible.py), [interior controls](src/casimir_search/em/interiors.py), [tests](tests/test_accessible.py) | Use physical volume weights. Separate target clearance from independent exclusion. The PEC floor can reject results and cannot prove convergence. |
| Vary the conductor response | [Planar films](src/casimir_search/em/films.py), [radial medium](src/casimir_search/em/radial_medium.py), [limits](tests/test_films.py) | Keep the local response, vacuum propagation and observables separate. Include the free bath exactly once. Subtract the isolated interface before evaluating pair loads. |
| Scan clearances | [Shape definitions](src/casimir_search/em/gap_shapes.py), [verification](scripts/campaigns/electromagnetic/gap_validate.py), [archive tests](tests/test_gap_archive.py) | Undo the chart scale in the target, area and density. Compare independent currents with dual-source traces at the same physical clearance. |
| Compare spherical and open layers | [Radial stress](src/casimir_search/em/radial_stress.py), [convex geometries](src/casimir_search/em/convexity.py), [bowl sources](src/casimir_search/em/bowl_sources.py) | Cross-check both subtraction orders, pressure and volume. Recess paired meshes at fixed target and clearance. |
| Evaluate boundary derivatives | [Charts](src/casimir_search/em/offset_charts.py), [source traces](src/casimir_search/em/hadamard.py), [current reconstruction](src/casimir_search/em/trace_currents.py) | Integrate signed electric and magnetic slopes separately at fixed targets. Keep the surface rule and the collocation resolution independent. Use the vacuum outward normal. |
| Bound PEC responses | [Multiplier](src/casimir_search/em/multiplier.py), [contract tests](tests/test_multiplier.py) | Observe the weighted frequency response in the existing Gram callback. Preserve the Jacobian for frequency changes. |
| Check the spherical sign | [Radial controls](scripts/campaigns/electromagnetic/controls/annulus.py), [integer intervals](scripts/campaigns/electromagnetic/controls/certificate.py) | Keep the exact sign calculation independent of floating quadrature. Test the mode normalization against direct waves. |
| Certify clearance | [Charts](src/casimir_search/em/shell.py), [radial shapes](src/casimir_search/em/radial.py), [supports and cubature](src/casimir_search/em/targets.py), [topology probes](src/casimir_search/em/handles.py) | Build geometry without the field backend. Enforce triangle separation and topology. Preserve physical cuts under common-scale comparisons. |
| Evaluate closed cavities | [Sources](src/casimir_search/em/sources.py), [spectral relaxation](src/casimir_search/em/envelope.py) | Match tangential PEC data inside a closed boundary. Pass weighted probe Gram matrices to a separate observer. Preserve signed tensor and spectral normalization. |
| Compare shell searches | [Experiments](scripts/campaigns/electromagnetic/shell_free.py), [field adapter](scripts/campaigns/electromagnetic/shell_field.py), [archive tests](tests/test_shell_archive.py) | Keep separate classes and targets. Compare gains at identical resolution and clearance correction. Audit geometry keys, probe weights and tensors. |
| Measure irreducible orders | [Subset inversion](src/casimir_search/em/manybody.py) | Require every nonempty mask, subtract on the mean tensor and preserve the original grid. |
| Build enclosures | [Geometry checks](src/casimir_search/em/enclosure.py), [counts](src/casimir_search/em/counts.py), [six walls](src/casimir_search/em/walls.py) | Generate physical meshes separately from scoring. Certify full-facet clearance, gaps and allocated area. |
| Solve volume Maxwell equations | [Yee lattice](src/casimir_search/em/yee.py), [tests](tests/test_yee.py) | Consume rectangles and independent quadrature, return static stress in the same units. Keep the lattice fixed across subsets. |
| Audit campaign data | [Replay](scripts/campaigns/electromagnetic/pack_enclosures.py), [paired analysis](scripts/campaigns/electromagnetic/phase6_analysis.py) | Replay selection against saved values. Reject missing or unused solves and report empirical ranges within each method. |
| Represent surfaces | [Mesh](src/casimir_search/em/mesh.py) | One immutable triangle array per rigid body. STL import and parametric control nets share this interface. |
| Discretize currents | [Basis](src/casimir_search/em/basis.py) | Quadrature nodes, weighted current and divergence matrices, body partitions. |
| Evaluate fields | [Green functions](src/casimir_search/em/green.py) | Vacuum surface kernel and dipole couplings. The panel correction assumes three nodes per triangle. |
| Replace panel or probe quadrature | [Panel rules](src/casimir_search/em/panels.py), [sampling](src/casimir_search/em/sampling.py) | Prepare frequency-dependent block replacements or remap linear basis values. Preserve the edge space. |
| Build independent sheets | [Height controls](src/casimir_search/em/design.py), [families](src/casimir_search/em/deformations.py) | A profile provides heights, gradients and smooth spans. Solve each area independently and check gap and clearance for comparisons. |
| Solve multiple conductors | [Layouts](src/casimir_search/em/layouts.py), [block solver](src/casimir_search/em/pair.py), [panel corrections](src/casimir_search/em/panels.py) | Preserve independent edge spaces and include every coupling. Validate clearance, area and computational bounds. |
| Search variable body counts | [Elites](src/casimir_search/elites.py), [proposals](scripts/campaigns/electromagnetic/topology_designs.py), [schedule](scripts/campaigns/electromagnetic/topology.py) | Keep separate objective archives and mesh levels. Inject measurement or cached replay. |
| Extract implicit solids | [Level sets](src/casimir_search/em/levelset.py) | Return closed connected boundaries from signed samples. Validate geometry before any physics use. |
| Solve two sheets | [Block Cholesky](src/casimir_search/em/pair.py) | Accept independent meshes and the same runtime and field contract as the direct solver. Bound cross-panel proximity. |
| Test periodic corrugation | [Analytical coefficients](src/casimir_search/em/corrugation.py) | Return the mixed energy and normal-force response per projected area. |
| Compare candidate rankings | [Scores and checks](src/casimir_search/em/ranking.py) | Score the target tensor independently of the solver. Keep a single null direction over the volume. |
| Preserve contact | [Contact families](src/casimir_search/em/contacts.py) | Map unit coordinates to two nets. Check the continuous envelope, area and common witnesses. |
| Evolve populations | [Strategies](src/casimir_search/strategies.py), [population schedule](scripts/campaigns/electromagnetic/population.py) | Supply ordered proposals to an injected batch scorer and consume scalar losses. |
| Schedule and resume | [Device workers](scripts/campaigns/electromagnetic/pec_trial.py), [search stage](scripts/campaigns/electromagnetic/search_stage.py) | Key each solve by geometry and integration rule. Replay accepted generations in order. |
| Cross-check the basis | [Linear flux](src/casimir_search/bdm.py), [tests](tests/test_bdm.py) | Change the edge space and assembly path. Return static tensors in the same units. |
| Review and publish | [Audit](scripts/campaigns/electromagnetic/evolution_archive.py), [comparisons](scripts/campaigns/electromagnetic/evolution_analysis.py), [export](scripts/campaigns/electromagnetic/pack_evolution.py) | Verify replay, assess matched differences and serialize portable results separately. |
| Exploit plane reflection | [Mirror solver](src/casimir_search/em/mirror.py) | Require exact reflected pairs, solve both parity sectors, return the same field contract as the general batched solver. |
| Check a closed box | [Cavity](src/casimir_search/em/cavity.py) | Evaluate an independent image sum at interior probes in the same coordinates and units. |
| Integrate frequencies | [Solver](src/casimir_search/em/solver.py) | Inject compatible basis and kernel constructors. Return total and interaction tensors, force vectors and interaction energy. |
| Integrate fields in batches | [Batched solver](src/casimir_search/em/integrate.py), [runtime](src/casimir_search/em/runtime.py) | Inject FP64 array, distance, sparse, factorization and triangular solve operations. Return the static tensor and separate signed field contributions on the host. |
| Define validation inputs | [Refinement](src/casimir_search/em/refinement.py), [benchmarks](src/casimir_search/em/benchmarks.py) | Generate physical cases independently of scheduling. Hold other parameters fixed in each series. |
| Compare signed quantities | [Metrics](src/casimir_search/em/metrics.py) | A sample vector and target volume give three separate measurements. Relative steps use the earlier estimate. |
| Measure and export | [Observables](src/casimir_search/em/observables.py), [maps](src/casimir_search/em/maps.py) | Static tensors in time, x, y, z order. Map export takes an array and a target grid. |
| Compose studies | [Campaign](scripts/campaigns/electromagnetic/) | Own command-line arguments, input files, output directories, process counts and reference comparisons. |

[Electromagnetic tests](tests/test_em.py) exercise geometry, maps and
the solver separately. The scalar and electromagnetic models have distinct
outputs, constraints and validation criteria.

## Scalar pipeline

| Responsibility | Code | Contract |
| --- | --- | --- |
| Constrain and place the six ellipsoids | [ellipsoids](src/casimir_search/ellipsoids.py) | A 6 × 5 design becomes centers and body frames or a constraint error. |
| Select measurement points | [quadrature](src/casimir_search/quadrature.py) | Coordinates and weights for cylinder and ball means or a complete-ray integral. |
| Sample a surface | [collocation](src/casimir_search/collocation.py) | Check probe clearance and return boundary and interior source coordinates. |
| Solve the field | [scalar](src/casimir_search/scalar.py), [backends](src/casimir_search/backends.py) | Inject mesh sampling and dense algebra. Both backends return host arrays at the same probes. |
| Compose the original model | [field3d](src/casimir_search/field3d.py) | Stable entry points for the pilot and a volume-weighted objective. |
| Generate designs | [pilot](src/casimir_search/pilot.py) | Own the bounds, controls and starting population for this family. |
| Optimize | [optimization](src/casimir_search/optimization.py) | Stages propose designs through `Search.submit`. An injected evaluator returns named scores. The chosen metric determines the winner. |
| Validate | [validation](src/casimir_search/validation.py), [reference](src/casimir_search/reference.py), [single layer](src/casimir_search/single_layer.py), [interactions](src/casimir_search/interactions.py) | Refine controls and finalists, compare reference cases and decompose interactions. |
| Save evidence | [tables](src/casimir_search/tables.py), [campaign scripts](scripts/campaigns/shapes_3d/) | Serialize measurements and manage arguments, resources and run directories. |

## Applying SOLID

- **Single responsibility.** A physics kernel computes values. A table writer
  owns the file format. A launcher owns scheduling.
- **Open for extension.** A new optimizer is a callable stage receiving the
  search's current best and submitting new designs. It can be tested against
  a toy score without importing a field solver.
- **Substitutability.** Backends preserve units, shape and precision. Run the
  same probe cases before comparing devices. Different field models require
  separate reference checks.
- **Interface segregation.** A recorder consumes a trial. An evaluator receives
  coordinates. Neither needs the other's internals or access to a GPU.
- **Dependency inversion.** Compose a problem at the entry point. Inject
  evaluation, recording and numerical operations. Keep package modules
  independent of campaign scripts and machine settings.

[Pipeline tests](tests/test_pipeline.py) exercise these contracts. The
[physics tests](tests/test_field3d.py) compare against saved and analytic data.

## Search roadmap

The current stages are structured controls, Sobol sampling and differential
evolution. CMA-ES can refine a winner. MAP-Elites retains diverse winners
by family, body count and a physical parameter in the multi-body search. Score energy
density, spatial extent and null stress separately and keep the field model,
geometry constraints and target definition with each comparison.

The [Phase 3 preflight](scripts/campaigns/electromagnetic/preflight.py)
estimates the cost of the [Phase 4 campaign](scripts/campaigns/electromagnetic/README.md#evolution-and-verification).
Keep the fixed experiments reproducible when extending the adaptive search.
Add a family through the contact decoder and schedule, a strategy through
the batch submission contract, and an independent field calculation through
the verification stage. Preserve the earlier controls and the matched error
comparisons when adding a new representation.
