# Working in CasimirSearch

Read [MAP.md](MAP.md) and the current `research/<study>/STATUS.md` before
changing a study. The main study is [3D shape search](research/shapes_3d/STATUS.md).
The [aperture study](research/apertures/STATUS.md) supplies a benchmark.

## Code and evidence

- Put reusable Python code in `src/casimir_search/`, tests in `tests/` and
  study entry points and inputs in `scripts/campaigns/<study>/` and its
  `configs/` directory. Keep research writing in `research/<study>/`.
- After changing the code, run `PYTHONPATH=src python3 -m unittest discover -s tests -v`.
  Exercise the [README preview](README.md#try-the-geometry) after geometry changes.
  Keep CPU tests independent of CUDA.
- Preserve the ray normalization, tube clearance, body volume and sampling
  region in paired comparisons. Report changes to the field, coupling,
  boundary conditions, subtraction or units. A change to any of these can
  change the observable.
- Keep the finite-volume score and complete-ray integral separate. Record
  convergence and an independent check before calling a result verified.
  Treat reported pilot values and candidate rankings as hypotheses until
  reproduced. Never fill in missing data.
- Update STATUS after a launch, stop, completed comparison or change of plan.
  Give the run ID, configuration, state, evidence and next action. Update
  MAP when paths change.

## Cluster and data

- For cluster work read the root `CLUSTER_GPU.local.md` when present. It is
  private and absent in fresh clones. Keep hostnames, accounts, absolute
  machine paths, credentials and raw device logs out of tracked files.
- Cluster notes describe access. Run only the compute work authorized for
  the task. Before GPU startup confirm the target, budget, resource limits
  and checkpoint policy. Check existing jobs, available memory and disk.
- Use fresh `runs/<study>/<run-id>/` directories for logs, full inputs,
  checkpoints and raw output. Preserve prior attempts and anything needed
  by queued runs. Follow the [results guide](results/README.md) for portable
  evidence. Check progress, resource use and storage when reporting a run.
- Review `git status --short` and stage explicit paths when committing.
  Check `git check-ignore -v CLUSTER_GPU.local.md runs/probe` after ignore
  changes. Never force-add local notes or raw runs.
