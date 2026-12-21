# Working in CasimirSearch

Read [MAP.md](MAP.md), [STATUS.md](STATUS.md) and the current `research/<study>/STATUS.md` before
changing a study. The current priority is [electromagnetic validation](research/electromagnetic/STATUS.md).
Keep [scalar shape search](research/shapes_3d/STATUS.md) separate.
The [aperture study](research/apertures/STATUS.md) supplies a benchmark.

## Code and evidence

- Follow [the SOLID design and extension contracts](ARCHITECTURE.md). Keep
  shape generation, physics, optimization, output and scheduling separate.
  Add a contract test for a new backend, search strategy or observable.

- Put reusable Python code in `src/casimir_search/`, tests in `tests/` and
  study entry points and inputs in `scripts/campaigns/<study>/` and its
  `configs/` directory. Keep research writing in `research/<study>/`.
- Use the project's own `.venv`. After changing the code, run
  `OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s tests -v`.
  Exercise the [README preview](README.md#run-locally) after geometry changes.
  Keep CPU tests independent of CUDA.
- Preserve the ray normalization, tube clearance, body volume and sampling
  region in paired comparisons. Report changes to the field, coupling,
  boundary conditions, subtraction or units. A change to any of these can
  change the observable.
- Track energy density, null stress and scalability separately. Update the
  root STATUS when a milestone, blocker or research priority changes.
- Keep the finite-volume score and complete-ray integral separate. Record
  convergence and an independent check before calling a result verified.
  Treat reported pilot values and candidate rankings as hypotheses until
  reproduced. Never fill in missing data.
- Update STATUS after a launch, stop, completed comparison or change of plan.
  Give the run ID, configuration, state, evidence and next action. Update
  MAP when paths change.

## Cluster and data

- Run CPU studies as well as GPU studies on the cluster. Parallelize independent
  cases within the current CPU and memory quotas. Limit BLAS threads per worker.
- Use Git for all project transfers. Push reviewed commits to the origin and
  pull with `git pull --ff-only origin main` in the receiving checkout.
  Never use SCP, rsync or file transfers over shell input. Check both worktrees
  and verify the revision before a run. Keep environments local to each clone.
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
