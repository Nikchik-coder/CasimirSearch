# Repository map

Start with the [README](README.md) for the research question and CPU commands.
Read [STATUS.md](STATUS.md) for progress across objectives and [AGENTS.md](AGENTS.md) for working conventions.

## Studies

| Study | Current state and next steps | Design and inputs | Local output |
| --- | --- | --- | --- |
| Radial theorem and convexity | [Results](results/electromagnetic/convex-01/README.md) · [Theorem](research/electromagnetic/RADIAL.md) · [Bowl](research/electromagnetic/CONVEXITY.md) | [Pressure proof](scripts/campaigns/electromagnetic/controls/pressure_proof.py) · [Family proof](scripts/campaigns/electromagnetic/controls/family_proof.py) · [Audit](scripts/campaigns/electromagnetic/pack_convex.py) | `runs/electromagnetic/` |
| Uniform-offset conjecture | [Report](results/electromagnetic/gradient-01/README.md) · [Atlas](results/electromagnetic/gradient-01/report.html) · [Shape theorem](research/electromagnetic/OFFSET.md) · [Hollow proof](research/electromagnetic/HOLLOW.md) · [Bound](research/electromagnetic/MULTIPLIER.md) · [Literature](research/electromagnetic/PRIOR_WORK.md) | [Source traces](src/casimir_search/em/hadamard.py) · [Current traces](src/casimir_search/em/trace_currents.py) · [Certificate](scripts/campaigns/electromagnetic/controls/certificate.py) · [Run instructions](scripts/campaigns/electromagnetic/README.md#uniform-offset-principle) · [Archive checks](tests/test_gradient_archive.py) | `runs/electromagnetic/` |
| Clearance-matched enclosures | [Results](results/electromagnetic/shells-01/README.md) · [3D map](results/electromagnetic/shells-01/report.html) · [Derivation](research/electromagnetic/ENCLOSURES.md) | [Shells](src/casimir_search/em/shell.py) · [Targets](src/casimir_search/em/targets.py) · [Shape search](scripts/campaigns/electromagnetic/shell_free.py) · [Independent solve](src/casimir_search/em/sources.py) · [Operator estimate](src/casimir_search/em/envelope.py) · [Audit](scripts/campaigns/electromagnetic/pack_shells.py) · [Figures](scripts/campaigns/electromagnetic/shell_report.py) | `runs/electromagnetic/` |
| Six-wall mechanism | [Report](results/electromagnetic/mechanism-01/README.md) · [Explorer](results/electromagnetic/mechanism-01/report.html) | [Protocol](research/electromagnetic/MANY_BODY.md) · [Volume grid](src/casimir_search/em/yee.py) | `runs/electromagnetic/` |
| Phase 5 multiple bodies | [Report](results/electromagnetic/topology-01/README.md) · [Interactive comparison](results/electromagnetic/topology-01/report.html) · [Resolution study](scripts/campaigns/electromagnetic/resolution.py) · [Protocol](research/electromagnetic/TOPOLOGY.md) · [Level sets](src/casimir_search/em/levelset.py) · [Wall controls](scripts/campaigns/electromagnetic/channel.py) · [Export](scripts/campaigns/electromagnetic/pack_topology.py) · [Search](scripts/campaigns/electromagnetic/topology.py) · [Launcher](scripts/campaigns/electromagnetic/topology.sh) | [Families](src/casimir_search/em/layouts.py) · [Proposals](scripts/campaigns/electromagnetic/topology_designs.py) · [MAP-Elites](src/casimir_search/elites.py) · [Field rules](scripts/campaigns/electromagnetic/topology_field.py) · [Tests](tests/test_topology.py) | `runs/electromagnetic/` |
| Phase 4 evolution | [Results](results/electromagnetic/evolve-01/README.md) · [Explorer](results/electromagnetic/evolve-01/report.html) · [Geometry](results/electromagnetic/evolve-01/coefficients.json) · [Protocol](research/electromagnetic/METHOD.md#evolution-of-two-sheets) · [Run instructions](scripts/campaigns/electromagnetic/README.md#evolution-and-verification) | [Families](src/casimir_search/em/contacts.py) · [Schedule](scripts/campaigns/electromagnetic/population.py) · [Strategies](src/casimir_search/strategies.py) · [Verification](scripts/campaigns/electromagnetic/verify_stage.py) · [Export](scripts/campaigns/electromagnetic/pack_evolution.py) · [Evidence checks](tests/test_evolution_archive.py) | `runs/electromagnetic/` |
| Phase 3 independent sheets | [Results](results/electromagnetic/deform-01/README.md) · [Interactive rankings](results/electromagnetic/deform-01/report.html) · [Study status](research/electromagnetic/STATUS.md) · [Method](research/electromagnetic/METHOD.md#independent-sheets) | [Instructions](scripts/campaigns/electromagnetic/README.md#independent-sheet-comparisons) · [Solver](src/casimir_search/em/pair.py) · [Controls](src/casimir_search/em/deformations.py) · [Checks](tests/test_pair.py) · [Rankings](src/casimir_search/em/ranking.py) · [Cost model](scripts/campaigns/electromagnetic/preflight.py) | `runs/electromagnetic/` |
| Panel and mesh validation | [Results](results/electromagnetic/quadrature-01/README.md) · [Charts](results/electromagnetic/quadrature-01/report.html) | [Instructions](scripts/campaigns/electromagnetic/README.md#panel-convergence-and-mirror-refinement) · [Cases](scripts/campaigns/electromagnetic/panel_study.py) · [Boundary scan](scripts/campaigns/electromagnetic/columns.py) · [Matched controls](scripts/campaigns/electromagnetic/matched.py) · [Audit](scripts/campaigns/electromagnetic/pack_panels.py) | `runs/electromagnetic/` |
| Phase 2 convergence | [Results](results/electromagnetic/convergence-01/README.md) | [Charts](results/electromagnetic/convergence-01/report.html) · [Run instructions](scripts/campaigns/electromagnetic/README.md#phase-2-validation) · [Experiments](scripts/campaigns/electromagnetic/phase2.py) · [Controls](scripts/campaigns/electromagnetic/diagnose.py) | `runs/electromagnetic/` |
| Electromagnetic simulation | [STATUS](research/electromagnetic/STATUS.md) | [CPU and CUDA examples](scripts/campaigns/electromagnetic/README.md) · [Method](research/electromagnetic/METHOD.md) · [Interactive maps](results/electromagnetic/compare.html) · [Solver](src/casimir_search/em/) · [Tests](tests/test_em.py) | `runs/electromagnetic/` |
| 3D shape search | [STATUS](research/shapes_3d/STATUS.md) | [Plan](research/shapes_3d/PLAN.md) · [CPU and GPU commands](scripts/campaigns/shapes_3d/README.md) · [Pilot tables and viewer](results/shapes_3d/pilot/README.md) | `runs/shapes_3d/` |
| Aperture benchmark | [STATUS and pilot table](research/apertures/STATUS.md) | Source package pending | `runs/apertures/` |

## Where to work

See the [architecture guide](ARCHITECTURE.md) for module responsibilities and extension points.

| Task | Location |
| --- | --- |
| Check triaxial geometry, scalar stress or full-ray quadrature | [Field solver](src/casimir_search/field3d.py), [single-layer check](src/casimir_search/single_layer.py), [tests](tests/test_field3d.py) |
| Search or validate a candidate | [Search](scripts/campaigns/shapes_3d/search3d.py), [recheck](scripts/campaigns/shapes_3d/validate3d.py), [GPU launcher](scripts/campaigns/shapes_3d/two_gpu.sh) |
| Change the separate spheroid preview | [Geometry](src/casimir_search/geometry.py) and [tests](tests/test_geometry.py) |
| Add reusable numerics, observables or search routines | [Python package](src/casimir_search/) with corresponding [tests](tests/) |
| Run a study or add a configuration | [Campaign scripts](scripts/campaigns/) under `<study>/` and `<study>/configs/` |
| Check the project milestones | [Root status](STATUS.md) and [CPU cross-check](results/shapes_3d/cpu-check-01/README.md) |
| Record a decision, validation result or next step | [Research](research/) under `<study>/STATUS.md`. Keep long derivations in adjacent notes. |
| Save logs, raw arrays and checkpoints | `runs/<study>/<run-id>/` locally. Create a fresh directory per attempt. |
| Preserve a small reproducible result | [Results guide](results/README.md) and `results/<study>/<run-id>/` |
| Check package metadata and environment | [pyproject.toml](pyproject.toml) and [uv.lock](uv.lock) |
| Find agent guidance | [AGENTS.md](AGENTS.md) is canonical. [CLAUDE.md](CLAUDE.md) imports it. |
| Find private cluster instructions | `CLUSTER_GPU.local.md` at the checkout root when available. It and raw runs are [ignored](.gitignore). |
