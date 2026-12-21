# Electromagnetic experiments

Run from the repository root with the [project environment](../../../README.md#run-locally).
Each command creates a new directory in `runs/electromagnetic/`. Keep the
same unit for all coordinates. The solver uses inverse length for the
frequency cutoff. Use fresh run IDs on repeats.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
em=scripts/campaigns/electromagnetic
.venv/bin/python "$em/validate.py" pec-check-01 --workers 4
.venv/bin/python "$em/simulate.py" shell-map-01 --shell 2 --grid 7 --extent 0.6
.venv/bin/python "$em/simulate.py" plates-map-01 --gap 1 --width 3 --cells 12 --grid 5
.venv/bin/python "$em/simulate.py" bowls-map-01 --splines "$em/configs/bowls.json" --cells 10 --grid 5
```

With no geometry option, the plates lie at z = ±gap/2. For a curved pair,
edit the [control points](configs/bowls.json). Each entry in the outer list
is one rectangular control net with three coordinates per point. Increasing
`--cells` retessellates the same surface. Use `--grading 1.6` to place more triangles
near the center of the square or spline parameter grid. Zero selects uniform
spacing. Values up to 3 are allowed. Check stretched triangles separately. For other geometries use
`--stl first.stl second.stl` with one ASCII or binary STL per rigid object.
The order sets the zero-based indices used for forces. A closed mesh models
a hollow conducting shell. Meshes have no inferred material, scale or thickness.

The default CPU solve allows 1,280 triangles and 4,096 points. Use
`--field-backend cpu` or `--field-backend cuda` for batched field calculations
up to 4,096 triangles and 40³ sample points. The batched path reports the
full tensor and separate electric and magnetic densities. It omits forces
and the interaction tensor. Use CUDA only within an allocated GPU budget. Use conforming meshes with shared vertex coordinates,
disjoint bodies, no self-intersections and a target cube entirely in vacuum.
The map command rejects triangles intersecting the target cube, including
between sample points. Check any additional clearance required by the study.
Basic checks catch on-panel probes, degenerate or isolated triangles, duplicate faces,
non-manifold edges and intersection between bodies. There is no mesh repair.
Refine especially near corners, thin gaps or probes close to a surface.

## Reading a run

- `config.json` and `surfaces.npz` record settings and the exact geometry.
- `map.vtk` opens in ParaView. Select a scalar and use Slice or Threshold.
  `map.csv` includes positions and all 16 components in time, x, y, z order.
  The grid contains the centers of equal cells in the cube `--extent` wide
  about `--center X Y Z`. The default null projection is along z.
  `--direction X Y Z` selects another spatial direction, normalized at use.
- `negative_density` uses the sign of the full scattered energy density.
  `nec_violation` uses the least null projection across directions. Both
  flags are raw estimates with a zero threshold. Check their stability
  under refinement before attributing meaning to any individual point.
- In the default solve, `fields.npz` stores the full tensor and the interaction tensor after
  subtracting all isolated-body tensors. `forces.csv` gives each net force.
  The batched path instead includes `electric` and `magnetic` arrays.
  Both paths report the mean, signed total, signed negative part and
  flagged volumes in `summary.json`. The default path also reports the
  separate system interaction energy.
- `validate.py` writes `checks.csv` for the center of a unit spherical
  shell and the midpoint between finite squares of side 3 and gap 1.
  The infinite-plane comparison includes finite-size effects. Increase
  `--order` and `--cutoff` independently of the surface resolution and
  refine `--grid` for integrated target values.

See [study status](../../../research/electromagnetic/STATUS.md) for limitations
and [the model](../../../research/electromagnetic/METHOD.md) for conventions.
The [offline report](../../../results/electromagnetic/compare.html) embeds
three fields from the nine reviewed CSV maps. Use
`.venv/bin/python "$em/refresh_viewer.py"` to refresh values after updating
the curated tables. Keep the report labels and geometry descriptions
synchronized with those inputs.

## Resolution checks

Reproduce the finer maps after the first examples. The shell check has 1,280
faces. The last two plate runs vary the width and grade the mesh, keeping
the central cell size approximately fixed as the outer edges move.

```bash
.venv/bin/python "$em/simulate.py" bowls-map-02 --splines "$em/configs/bowls.json" --cells 16 --grid 5
.venv/bin/python "$em/simulate.py" plates-map-02 --gap 1 --width 3 --cells 16 --grid 5
.venv/bin/python "$em/simulate.py" shell-map-02 --shell 3 --grid 7 --extent 0.6
.venv/bin/python "$em/simulate.py" bowls-map-03 --splines "$em/configs/bowls.json" --cells 16 --grid 5 --grading 1.6
.venv/bin/python "$em/simulate.py" plates-map-03 --gap 1 --width 3 --cells 16 --grid 5 --grading 1.6
.venv/bin/python "$em/simulate.py" plates-map-04 --gap 1 --width 5 --cells 16 --grid 5 --grading 2.4
```


## Phase 2 validation

The [results](../../../results/electromagnetic/convergence-01/README.md)
and [case definitions](../../../src/casimir_search/em/refinement.py) give
the settings for each series. The following CPU-only command runs the
reference tests and six benchmark cases in a fresh directory.

```bash
em=scripts/campaigns/electromagnetic
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python "$em/phase2.py" validation-cpu-02 cpu --workers 6
```

For a complete reproduction, start with two fresh IDs and the CUDA 12
extra installed. Only run with both devices allocated and idle, and check
available memory, storage and quotas first. The [launcher](run_phase2.sh)
runs the CPU reference and repeat timings, then requires both GPU
benchmarks to match before starting disjoint sweeps. Each GPU process
sees one physical device. The device phases share a 30-minute cap with
one host thread and a 24 GiB CuPy pool limit per worker. No restart
checkpoints. Run IDs, logs and CSVs remain in `runs/electromagnetic/`.

```bash
CUDA_VISIBLE_DEVICES=0,1 bash "$em/run_phase2.sh" convergence-cpu-02 convergence-gpu-02
.venv/bin/python "$em/pack_phase2.py" convergence-cpu-02 convergence-gpu-02 convergence-02
```

The [packager](pack_phase2.py) recomputes the signed metrics from the raw
samples and verifies the device comparisons. Review the small tables under
`results/electromagnetic/convergence-02/` before staging any evidence.
The packager records failed convergence as a scientific result. An exit
code of zero indicates a successful data check. Inspect `status.json`
before interpreting the estimates.

The [archived report](../../../results/electromagnetic/convergence-01/report.html)
is self-contained. Run `.venv/bin/python "$em/refresh_convergence.py"`
to regenerate its embedded series from the archived convergence table.

## Panel convergence and mirror refinement

The [case list](panel_study.py) holds each physical geometry fixed when
testing integration rules. The [method](../../../research/electromagnetic/METHOD.md#panel-and-probe-integration)
explains the matrix, probe and composite rules. For a CPU-only check of
two isolated surfaces, a curved pair and a closed box, run just the first
stage. Use a fresh ID for every reproduction.

```bash
em=scripts/campaigns/electromagnetic
id=quadrature-02
bash "$em/run_panels.sh" "$id" cpu
```

With two idle allocated GPUs, the CUDA 12 extra and sufficient space,
continue in order. All device stages share a single 20-minute deadline
from the first device launch, including time between commands. Each
device worker uses one CPU thread and a 24 GiB CuPy pool. Check the
logs before proceeding after any failure. No restart checkpoints.

```bash
set -e
export CUDA_VISIBLE_DEVICES=0,1
bash "$em/run_panels.sh" "$id" gpu
bash "$em/run_panels.sh" "$id" cpu --mirror
bash "$em/run_panels.sh" "$id" gpu --mirror
bash "$em/run_panels.sh" "$id" columns --mirror
bash "$em/run_panels.sh" "$id" cpu --matched
bash "$em/run_panels.sh" "$id" gpu --matched
OPENBLAS_NUM_THREADS=1 .venv/bin/python "$em/pack_panels.py" "$id"
OPENBLAS_NUM_THREADS=1 .venv/bin/python "$em/profile_matched.py" "$id"
```

The [launcher](run_panels.sh) requires both GPUs to agree with the
direct CPU calculation before each main sweep. The second sweep uses
[reflection symmetry](../../../research/electromagnetic/METHOD.md#reflection-symmetry)
to reach 12,544 faces. The [boundary scan](columns.py) resolves signs
at and near the target faces. A [fixed matched comparison](matched.py)
tests a flat and a curved pair of equal-area spline sheets. The
[audit](pack_panels.py) checks raw
tensors, energy components, comparisons and repeated cases, then writes
eight small CSVs to a fresh `results/electromagnetic/<id>/` directory.
The last command adds [interpolated sign estimates](profile_matched.py)
using the stored fields. Review the tables alongside the source revisions
and settings before publishing. To rebuild the offline
[panel report](../../../results/electromagnetic/quadrature-01/report.html)
from the archived validation tables, run
`.venv/bin/python "$em/refresh_panels.py"`.
