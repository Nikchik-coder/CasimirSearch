# Repository map

Start with the [README](README.md) for the research question and CPU commands.
For an ongoing task, read [AGENTS.md](AGENTS.md) and the study's current status.

## Studies

| Study | Current state and next steps | Design and inputs | Local output |
| --- | --- | --- | --- |
| 3D shape search | [STATUS](research/shapes_3d/STATUS.md) | [Plan](research/shapes_3d/PLAN.md) · [Seed](scripts/campaigns/shapes_3d/configs/staggered.json) · [Preview](scripts/campaigns/shapes_3d/preview.py) | `runs/shapes_3d/` |
| Aperture benchmark | [STATUS and pilot table](research/apertures/STATUS.md) | Source package pending | `runs/apertures/` |

## Where to work

| Task | Location |
| --- | --- |
| Change shape construction or clearance checks | [Geometry](src/casimir_search/geometry.py) and [tests](tests/test_geometry.py) |
| Add reusable numerics, observables or search routines | [Python package](src/casimir_search/) with corresponding [tests](tests/) |
| Run a study or add a configuration | [Campaign scripts](scripts/campaigns/) under `<study>/` and `<study>/configs/` |
| Record a decision, validation result or next step | [Research](research/) under `<study>/STATUS.md`. Keep long derivations in adjacent notes. |
| Save logs, raw arrays and checkpoints | `runs/<study>/<run-id>/` locally. Create a fresh directory per attempt. |
| Preserve a small reproducible result | [Results guide](results/README.md) and `results/<study>/<run-id>/` |
| Check package metadata and environment | [pyproject.toml](pyproject.toml) and [uv.lock](uv.lock) |
| Find agent guidance | [AGENTS.md](AGENTS.md) is canonical. [CLAUDE.md](CLAUDE.md) imports it. |
| Find private cluster instructions | `CLUSTER_GPU.local.md` at the checkout root when available. It and raw runs are [ignored](.gitignore). |
