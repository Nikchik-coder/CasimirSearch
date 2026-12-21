# Extending CasimirSearch

Keep shape generation, physics, measurement and search independently testable.
[Research objectives](README.md) define what to optimize. [Status](STATUS.md)
says which observables have numerical support.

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
evolution. CMA-ES can refine a winner. MAP-Elites can retain diverse winners
by descriptors such as body count, thickness and curvature. Score energy
density, spatial extent and null stress separately and keep the field model,
geometry constraints and target definition with each comparison.

The proposed 4,096 initial designs, 100,000 evaluations and 100 refined
finalists are future sizing targets. Benchmark before allocating them. Verify
the simulation engine before introducing further search stages.
