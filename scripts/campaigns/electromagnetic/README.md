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

## Independent sheet comparisons

The [Phase 3 design](../../../research/electromagnetic/METHOD.md#independent-sheets)
uses two separate current meshes and a fixed volume. The following
commands reconstruct the two CPU studies with the locked environment.
Use fresh IDs. The [corrugation comparison](waves.py) uses four CPU
processes. [CPU screening](deform_cpu.sh) uses up to 14 processes with
one BLAS thread each, an 8 GiB address-space cap per process and a
20-minute limit per stage. The first stage alone runs five numerical
checks without the 111-case screen. [The depth check](depth_check.py)
adds 16 screenings of closely spaced depths on the CPU, with
up to 16 single-threaded workers, 8 GiB each and a ten-minute limit.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
em=scripts/campaigns/electromagnetic
id=deform-02
d=runs/electromagnetic/$id
wav=runs/electromagnetic/waves-02
mkdir -p runs/electromagnetic
mkdir "$wav"
(
    export CUDA_VISIBLE_DEVICES=""
    ulimit -v 6291456
    git rev-parse HEAD > "$wav/revision"
    rc=0
    timeout -k 5s 600 .venv/bin/python -u "$em/waves.py" "$wav/waves.csv" > "$wav/run.log" 2>&1 || rc=$?
    echo "$rc" > "$wav/run.exit"
    exit "$rc"
)
bash "$em/deform_cpu.sh" "$id" cpu
bash "$em/deform_cpu.sh" "$id" screen
bash "$em/depth_cpu.sh" "$id"
```

With a fresh allocation of two idle H100s, the CUDA 12 extra and a
clean checkout, use the [bounded launcher](deform_gpu.sh). From the
first device check, the four commands share a single 30-minute limit,
including inspection time. Each device uses one worker, one BLAS thread,
a 24 GiB CuPy pool and a 16 GiB host data limit. Raw probes, timings,
revision IDs and logs stay under the run directory. There are no restart
checkpoints or adaptive optimizer steps. Check the first five cases
against CPU fields, then the five refined cases against the Phase 2
controls before drawing conclusions.

```bash
export CUDA_VISIBLE_DEVICES=0,1
bash "$em/deform_gpu.sh" "$id" validate
bash "$em/deform_gpu.sh" "$id" sweep
bash "$em/deform_gpu.sh" "$id" fine
bash "$em/deform_gpu.sh" "$id" spot
```

[The case list](deform.py) separates coarse inputs, high-resolution
checks and body-order comparisons. [Sensitivity tests](spot.py) vary
the quadrature, mesh, diagonal direction and grid. The fixed depth
extension uses both fine meshes. The [audit](pack_deform.py) reads
the raw measurements, checks device comparisons and regenerates
the three rankings. [Preflight estimates](preflight.py) cost the
proposed search stages without launching them. Choose a new output
directory for each export.

```bash
dest=results/electromagnetic/$id
.venv/bin/python "$em/pack_deform.py" "$d" "$wav" "$dest"
.venv/bin/python "$em/preflight.py" "$dest"
.venv/bin/python "$em/refresh_deform.py" "$dest"
```

## Evolution and verification

[Study design and error rule](../../../research/electromagnetic/METHOD.md#evolution-of-two-sheets)
· [Schedule](population.py) · [Verification](verify_stage.py)
· [Archive audit](evolution_archive.py)

Use a fresh ID for a new campaign. The [launcher](evolve.sh) expects
the locked CUDA 12 environment, an authorized pair of idle H100s at
indices 0 and 1, a clean Git checkout and persistent storage. It binds
one process per card, uses one thread per BLAS library, a 24 GiB CuPy
pool per card and a 16 GiB data-segment limit per process. Read the
private runbook when present. Inspect device visibility, other processes,
host quotas and free space before startup. Use the same ID for all
three phases. Wait for each to succeed before the next.

```bash
set -e
em=scripts/campaigns/electromagnetic
id=evolve-reproduction
d=runs/electromagnetic/$id
export CUDA_VISIBLE_DEVICES=0,1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p runs/electromagnetic
bash "$em/evolve.sh" "$id" validate
cat "$d/gate.json"
bash "$em/evolve.sh" "$id" search
bash "$em/evolve.sh" "$id" verify
.venv/bin/python "$em/pack_evolution.py" "$d" "results/electromagnetic/$id"
```

Validation compares CPU and device FP64 fields before running 32 held-out
two-sheet cases on two resolutions. Search checks the gate again and runs
A through D. The 50 best distinct screened proposals, the best proposal
in each run and family, controls and secondary objective leaders enter
both refinement meshes, with duplicate inputs removed. Stage E takes the
top five non-seed designs at the fine rule plus the two baselines and an
extra proposal from the other scramble. Each stage repeats the device
calibration. The [progress reader](progress.py) is safe during the run.

```bash
.venv/bin/python "$em/progress.py" "$d"
```

The wall budget is five hours including retries and a shutdown margin.
Verification has a further two-hour cap and uses only the remaining
campaign budget. The clock excludes the idle interval between a successful
search exit and the first verification call. The verification deadline
is fixed on that call. Check the stage exit file and per-attempt manifests.
The launcher locks each run, refuses completed stages and retries transient
failures up to three attempts under the same deadline. A failed gate stops
the campaign. After an interruption check workers and the active deadline
before reissuing the same command against the same code and run directory.

The [device cache](pec_trial.py) keys the exact coefficient bytes and
numerical rule. One writer syncs each batch, repairs an incomplete final
line at restart and keeps the linear-flux cache separate. Full generations
and refinement records use atomic replacement. Search replays the seeded
optimizer using stored losses and checks each saved batch for exact agreement.
Keep all generation files, cache entries, manifests and map arrays together.
Use a new ID after changing any physics, search algorithm or dependencies.

The [exporter](pack_evolution.py) checks every generated gene and cache key,
selected trial, calibration and target tensor before writing a new destination.
View the resulting `report.html` directly in a modern browser. It works offline.
For exact replay of a refined geometry, use the lower and upper matrices from
`coefficients.json` with `certificate(record["chart"], record["nets"])` in
[contacts.py](../../../src/casimir_search/em/contacts.py). Rebuild the mesh
at any resolution from the returned sheets. Binary STL files contain both
open patches, lower first. Their standard single-precision coordinates are
for interchange. All optimization and validation use the FP64 splines.

To recover any screened proposal, use the compressed FP64 control nets
in `screened.npz` alongside `history.csv`. The command checks the requested
net against its saved key before exporting JSON. The array `nets` has shape
(16106, 2, 5, 5), indexed by trial, sheet, u and v. Without the NPZ,
the command tries to regenerate the inputs by replaying the optimizer.
Floating-point differences across platforms can make that replay fail.
The refined nets and their latent coordinates are also in `coefficients.json`.

```bash
.venv/bin/python "$em/pack_evolution.py" "results/electromagnetic/$id" "$d/trial-13816.json" --trial 13816
```

## Multiple conductors

Read the [Phase 5 protocol](../../../research/electromagnetic/TOPOLOGY.md)
before launching. The two independent MAP-Elites searches share
read-only results for identical requests, plus paired control cases.
Only the proposal and selection steps differ by objective. The follow-up
sweep tests side-wall and end-wall placement and a wider range of
two-dish controls. Use fresh run IDs on an authorized idle pair.

```bash
em=scripts/campaigns/electromagnetic
export CUDA_VISIBLE_DEVICES=0,1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p runs/electromagnetic
bash "$em/topology.sh" topology-reproduction
bash "$em/topology.sh" channel-reproduction topology-reproduction
bash "$em/topology.sh" resolution-reproduction channel-reproduction
.venv/bin/python "$em/pack_topology.py" runs/electromagnetic/topology-reproduction results/electromagnetic/topology-reproduction
.venv/bin/python "$em/pack_topology.py" runs/electromagnetic/channel-reproduction results/electromagnetic/channel-reproduction --channel
.venv/bin/python "$em/pack_topology.py" runs/electromagnetic/resolution-reproduction results/electromagnetic/resolution-reproduction --resolution
```

The wall and resolution runs require successful completion of their
respective parents. All three runs together have 30 minutes from the original
start, including retries, and reserve 15 seconds for teardown.
Each worker has one BLAS thread, a 24 GiB CuPy pool and a 16 GiB
data limit. Start only after checking resources. The launcher checks
that both cards are idle and the checkout is clean. It records
per-attempt manifests, memory samples, exit status, pointwise CPU
comparisons, an append-only solve cache and atomic study snapshots.
A restart on the same revision and ID replays proposals through the
cache. Completed studies are protected. Changing the model or rules
requires new IDs. Review the export before adding those explicit
result paths to Git.

The [replay and export script](pack_topology.py) reconstructs the
schedule against the cache without another field evaluation. Every
archived layout is independently usable via
`topology.layout_of(record)`. Pass it to
`topology_field.meshes(layout, ALL_RULES[level])` to recreate the actual
mesh. In `scores.csv` a suffix such as `fine_1` denotes the field of
body 1 alone using the full layout's mesh settings and geometric
certificates. Counts, area and spacing columns describe the full
layout even for isolated terms. All indices start at zero.

For the archived layout, the primary files are in
`results/electromagnetic/topology-01/`. The wall and one-factor
exports live in its `channel/` and `resolution/` subdirectories.
Run `.venv/bin/python scripts/campaigns/electromagnetic/view_topology.py`
to rebuild the offline HTML from the portable tables. The viewer
uses 24-cell previews of curved boundaries and shows planar faces
as single quadrilaterals. Its rankings use the full saved calculations.

## Phase 6 many-body and volume runs

[Measurement protocol](../../../research/electromagnetic/MANY_BODY.md)
covers the subtraction, controls and parameterization. Start in a clean,
synchronized checkout and complete the resource checks first. The original
run used two H100s, FP64 and one BLAS thread per worker. The limits below
are per-run safety ceilings. The entire series shared a separate budget
of 60 active minutes per card. Run sequentially, monitor the remaining
allocation and lower individual ceilings when necessary. These instructions
do not start a job.

Set `em=scripts/campaigns/electromagnetic`, `base=runs/electromagnetic`,
`py=.venv/bin/python` and set `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`
and `OMP_NUM_THREADS` to 1. The CPU image calculation used a separate
directory, four workers, one thread and a 6 GiB address-space cap per
worker. Preserve the command, source revision, logs and exit status.

```bash
mkdir "$base/closed-01"
(ulimit -v 6291456
 export CUDA_VISIBLE_DEVICES=""
 git rev-parse HEAD
 timeout 300 "$py" "$em/closed_control.py" "$base/closed-01/closed.csv"
 echo $? > "$base/closed-01/result.exit"
) > "$base/closed-01/study.log" 2>&1
```

With a fresh allocation, on idle devices 0 and 1, use
`CUDA_VISIBLE_DEVICES=0,1 bash "$em/topology.sh" RUN SCRIPT SECONDS`.
The original order and revision for each invocation are below. Keep the
box run in the same parent directory as its follow-ups. For reproduction
use a fresh checkout with fresh run directories. The two follow-ups read
the completed `box-01/study.json`.

| Run | Script | Seconds | Revision | Portable subdirectory |
| --- | --- | ---: | --- | --- |
| mechanism-01 | mechanism | 1100 | 639b731 | . |
| scaling-01 | scaling | 825 | c9c7879 | scaling |
| box-01 | optimize_box | 1400 | 9b49d8d | box |
| yee-01 | yee_study | 720 | 8885834 | volume |
| yee-orders-01 | yee_orders | 560 | 8885834 | orders |
| edges-01 | edge_check | 610 | c46af08 | edges |
| finalists-01 | yee_finalists | 480 | 38f7288 | finalists |
| focus-01 | yee_focus | 480 | 38f7288 | focus |

Every run calibrates both cards against CPU before production, records
device memory once per second and appends the two worker results to a
durable cache. A failed stage may retry within its original deadline on the
same revision. Do not restart a successful run. Both volume and surface
sets can be audited without importing CUDA. Use the current exporter,
including its completeness check for cache hits, and a fresh destination.

```bash
out="$base/portable-phase6"
"$py" "$em/pack_enclosures.py" "$base/mechanism-01" "$out" --closed "$base/closed-01"
for pair in scaling-01:scaling box-01:box yee-01:volume yee-orders-01:orders edges-01:edges finalists-01:finalists focus-01:focus
do
    "$py" "$em/pack_enclosures.py" "$base/${pair%:*}" "$out/${pair#*:}" || exit 1
done
```

Once reviewed and synchronized through Git, use the public tables alone
to regenerate the paired envelopes and offline comparison.

```bash
"$py" "$em/phase6_analysis.py" results/electromagnetic/mechanism-01
"$py" "$em/view_many_body.py"
```

## Clearance-matched shells

[Results](../../../results/electromagnetic/shells-01/README.md) · [Derivation](../../../research/electromagnetic/ENCLOSURES.md)

Rebuild the offline map, vector figures and comparisons from the archived data with no solver calls.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
em=scripts/campaigns/electromagnetic
.venv/bin/python "$em/shell_report.py"
google-chrome results/electromagnetic/shells-01/report.html
```

For raw reproduction use the source revision, exact command and seeds in each run's manifest. Use an isolated clean checkout with empty run directories for an exact historical replay. The completed campaigns on the shared node should stay intact. The launch order was `shells`, `shell_sources`, `shell_cuts`, `shell_verify`, `shell_check`, `shell_free`, `shell_targets`, `shell_bridges`, `shell_local`. The bridge study reads the completed `free-01` and `targets-01` inputs. The launcher checks both cards, reserves a 24 GiB CuPy pool per worker, uses one thread per process and retains checkpoints after each pair of evaluations. All retries share a deadline. Use a fresh run ID for a changed study.

The two CPU references use one thread each. The commands below illustrate the raw layout from a fresh project root on a compute node. The exact revisions are in [controls-01.json](../../../results/electromagnetic/shells-01/controls-01.json) and [limits-01.json](../../../results/electromagnetic/shells-01/limits-01.json). The first script writes radial.csv in its working directory.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
py="$PWD/.venv/bin/python"
em="$PWD/scripts/campaigns/electromagnetic"
root="$PWD/runs/electromagnetic"
mkdir -p "$root"
for name in controls limits; do
    folder="$root/$name-01"
    mkdir "$folder" || exit 1
    git rev-parse HEAD > "$folder/revision"
    (cd "$folder" && "$py" "$em/controls/$name.py" > "$name.csv")
    echo $? > "$folder/status"
done
```

After the CPU and GPU jobs, use the reporting revision to audit without calling the solvers.

```bash
.venv/bin/python scripts/campaigns/electromagnetic/pack_shells.py runs/electromagnetic runs/electromagnetic/portable-shells
```

Each manifest maps names and labels to exact geometry and quadrature inputs. Keys hash the original dictionaries including the defaults at that revision. Scores include the ten independent tensor components, electric and magnetic parts, axial and least mean null stress, minimum and maximum interior samples, negative fraction, spatial standard deviation and separate zero-weight diagnostic points. For curved targets the last three diagnostics are intercepts on x, y and z. The labels face, edge and corner apply to boxes. A zero face count indicates direct analytic collocation. Area on a freeform analytic surface uses numerical solid-angle integration. Clearance for those surfaces and the convex-target panel certificates gives a lower bound. Geometric data in each selected NPZ have coordinates p, normalized weights w, full tensor t, energy components e and m, and ordered triangle vertices for mesh solves. The frequency table already includes quadrature weights.

To reconstruct the winning faceted geometry at the archived mesh resolution, run this from the repository root.

```python
from casimir_search.em.shell import Shell, build

walls, certificate = build(Shell(0.15), 18)
triangles = walls[0].triangles
```

## Uniform-offset principle

[Report](../../../results/electromagnetic/gradient-01/README.md) · [Shape derivative](../../../research/electromagnetic/OFFSET.md) · [Interval proof](../../../research/electromagnetic/HOLLOW.md)

Rebuild the figures, cap comparisons and standalone atlas directly from the tracked archive.

```bash
.venv/bin/python scripts/campaigns/electromagnetic/gradient_report.py
google-chrome results/electromagnetic/gradient-01/report.html
```

For a fresh reproduction use a separate clean checkout with no existing directories of these names. The deterministic CPU controls use the same environment as the GPU jobs. Run them on the compute node. The proof uses four processes, Python integers and rational tail sums. Its output can be compared byte for byte with the stored table. Wall times and resource sampling are machine dependent.

```bash
set -e
em=scripts/campaigns/electromagnetic
base=runs/electromagnetic
py=.venv/bin/python
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$base"
mkdir "$base/annulus-01" "$base/hollow-01"
for id in annulus-01 hollow-01; do git rev-parse HEAD > "$base/$id/revision"; done
"$py" "$em/controls/annulus.py" "$base/annulus-01"
echo "$?" > "$base/annulus-01/exit"
"$py" "$em/controls/hollow.py" "$base/hollow-01"
"$py" "$em/controls/certificate.py" > "$base/hollow-01/proof.csv"
echo "$?" > "$base/hollow-01/exit"
cmp results/electromagnetic/gradient-01/proof.csv "$base/hollow-01/proof.csv"
```

The [manifest](../../../results/electromagnetic/gradient-01/manifest.json) records the historical GPU commands and revisions. Use the launcher only under an active allocation with both cards idle. Run the three commands sequentially within the shared budget. Individual timeout arguments are safety ceilings. Shorten each one to fit the remaining allocation. The launcher checks memory visibility, caps each pool at 24 GiB and uses at most three attempts against the original per-run deadline. Each task pair is appended and synced before proceeding. Reusing an incomplete ID requires matching inputs, revision and deadline. Avoid changing the working tree while a run is active.

```bash
CUDA_VISIBLE_DEVICES=0,1 bash "$em/topology.sh" gradient-01 gradient 2250
CUDA_VISIBLE_DEVICES=0,1 bash "$em/topology.sh" currents-01 gradient_rwg 1450
CUDA_VISIBLE_DEVICES=0,1 bash "$em/topology.sh" multiplier-01 gradient_bound 1380
"$py" "$em/pack_gradient.py"
"$py" "$em/gradient_report.py"
```

The packer targets these five IDs and writes the portable archive. Keep independent repetitions in separate checkouts or change its paths. Its single-attempt manifest reader deliberately rejects ambiguous histories. The original run used no retries.

| Record | Parameters in order |
| --- | --- |
| gradient-01 | Shape, inner radius, collocation n or panel subdivision level, evaluation resolution, target rule, Gauss order, cutoff, source depth |
| currents-01 | Shape, mesh n, target rule, Gauss order, cutoff |
| multiplier-01 | Backend, mesh or collocation n, target rule, Gauss order, cutoff |

Keys are labels. Use each record's parameters for the actual resolution. For instance, the extra current maps ending in `-8` change the target rule at fixed n = 18. The torus uses a periodic grid. All other original targets use 12n² triangles for the current solutions and six n-by-n patches for the source collocation. The source evaluation grid for the nine main targets has 9,600 points. The gradient arrays contain signed electric and magnetic columns, physical positions, normals, area weights and signed energy contributions per quadrature node. The standalone viewer uses FP32 copies for drawing only. The archive and solves use FP64.

## Radial and convex controls

See the [run manifest](../../../results/electromagnetic/convex-01/manifest.json) for exact arguments and revisions. Use the proof extra with Python 3.12 and keep cuda12 on GPU workers. Run each control in a fresh directory on cluster CPUs with one BLAS thread per worker. Preserve `strong-01` from `28d56a1` as the overflow control. Use scaled `strong.py` from `4c8514d` or later for production.

```bash
em=scripts/campaigns/electromagnetic
.venv/bin/python -u "$em/controls/pressure_proof.py" runs/electromagnetic/pressure-replay
.venv/bin/python -u "$em/controls/family_proof.py" runs/electromagnetic/family-replay
.venv/bin/python -u "$em/controls/strong.py" runs/electromagnetic/strong-replay
.venv/bin/python -u "$em/controls/green_limits.py" runs/electromagnetic/green-replay
```

Create the directories first and log the command, revision, versions and exit status. For approved GPU runs use `topology.sh` with modules `convex_study` and `bowl_check`, fresh IDs and the remaining time limit in seconds. `pack_convex.py` is the archival check against the original private paths and paired manifests. `tests/test_convex_archive.py` checks portable evidence without CUDA.

## Variable clearance

[Study](../../../results/electromagnetic/clearance-01/README.md) · [Manifest](../../../results/electromagnetic/clearance-01/manifest.json) · [Certificate](../../../research/electromagnetic/TRANSITIONS.md) · [Material assumptions](../../../research/electromagnetic/DISPERSION.md)

The manifest gives each recorded command, immutable revision and start/end times. Run the study on the cluster with FP64, Python 3.12 and the proof extra. Keep cuda12 on GPU hosts. Set OpenBLAS, MKL and OpenMP thread counts to one. Each CPU script takes one existing fresh output directory. For example, on an authorized CPU allocation,

```bash
em=scripts/campaigns/electromagnetic
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
out=runs/electromagnetic/interior-replay
mkdir "$out" && (ulimit -v 6291456 && timeout -k 5s 900s .venv/bin/python -u "$em/controls/interior_proof.py" "$out") >"$out/log" 2>&1
```

Preserve the manifest and exit code for each run. The private CPU archive uses lines for revision, start UTC, command, Python version, NumPy and SciPy versions, end UTC. See `pack_gap.py` for the recorded directory names. Do not overwrite the original jobs. BLAS limits apply per process. Most CPU drivers use eight processes, `material.py`, `physical.py` and `threshold.py` use six, and the short scalar proofs run serially.

* `clearance.py` computes image and partial-wave references, the hollow radius grid and independent fixed-wall exclusions. `transition.py` brackets stationary points. `interior_proof.py` supersedes the failed run at `261bd35`. `dipole_crossing.py` and `distance_bound.py` give separate interval checks.
* `capacity.py` and `threshold.py` optimize fixed-exclusion volumes on size grids. `layer_profiles.py` measures both signs and the stresses of selected designs.
* `material.py` uses planar limits. `coatings.py` transfers to optically thick spheres. `thermal.py` searches radii at specified temperatures. `physical.py` reads the committed `thermal.csv` to verify the selected finalists.
* Check GPU inputs with `.venv/bin/python scripts/campaigns/electromagnetic/gap_scan.py . --check` and repeat with `gap_validate.py`. Use the existing `topology.sh` wrapper only with a fresh approved allocation. Pass a new run ID, the module name without extension and remaining seconds. Each launch calibrates both cards, stores fields and checkpoints pairs. The two recorded runs consumed 411 seconds per card in the manifests. The allocation has ended.
* `pack_gap.py` audits the private directories against their plans and exports portable evidence. From a normal checkout regenerate the dashboard, rejection table and vector figures with `.venv/bin/python scripts/campaigns/electromagnetic/gap_report.py`. Open `results/electromagnetic/clearance-01/report.html` in a web browser. It works offline. Tests in `tests/test_gap_archive.py` use only portable files.

## Cellular structures

[Report](../../../results/electromagnetic/cells-01/README.md) · [Manifest](../../../results/electromagnetic/cells-01/manifest.json) · [Exterior run](../../../results/electromagnetic/cells-01/exterior.txt) · [Methods](../../../research/electromagnetic/CELLULAR.md)

Run from the checkout root. To view locally, open `results/electromagnetic/cells-01/report.html` in a browser. Rebuild that file from portable results with `.venv/bin/python scripts/campaigns/electromagnetic/cell_report.py`. Test replay with `.venv/bin/python -m unittest discover -s tests -p 'test_cell*.py'`. Neither operation needs a cluster job.

CPU campaigns use the cluster checkout, its own environment, FP64, no visible GPU and one BLAS thread per worker. Use a fresh run tree and keep a manifest including the revision, environment, command, UTC times and exit. The recorded CPU commands are in the linked manifests. Example for a new independent radial check follows.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
em=scripts/campaigns/electromagnetic
out=runs/electromagnetic/void-check-replay
mkdir "$out" && (ulimit -v 6291456 && CUDA_VISIBLE_DEVICES='' timeout -k 5s 900s .venv/bin/python -u "$em/controls/check_voids.py" "$out") >"$out/log" 2>&1
```

* `controls/laminates.py` (7 workers) produces periodic, finite and benchmark rows. `controls/voids.py` and `controls/check_voids.py` (6 workers) generate thermal cores and direct matching independently. `controls/nitride.py` uses 5 workers. `controls/exterior.py` (6 workers) exports two cap resolutions, six radial maps and connectivity at three grid sizes. The external evidence files are `exterior.csv`, `regions.csv`, `radial_map.npz` and its manifest `exterior.txt`.
* `controls/assemblies.py` uses sibling inputs `laminates-01` and `voids-01`. Run it in an isolated fresh parent with those names. It produces the image grid, array laws, wall usage and the 1 cm design search. `cell_cpu.py` uses 12 single-thread workers and 1800 seconds, with a 6 GiB per-process virtual memory cap. It records 60 additional mesh checks, including controls for the same bore family.
* `controls/irregular.py` at `75c06ab` ran 24 external-source comparisons with eight workers. Commit `df02832` adds witnesses at unsampled faces for the 12 affected comparisons. Preserve the outputs as [irregular.csv](../../../results/electromagnetic/cells-01/irregular.csv) and [witness.csv](../../../results/electromagnetic/cells-01/witness.csv) alongside [first manifest](../../../results/electromagnetic/cells-01/irregular.txt) and [second manifest](../../../results/electromagnetic/cells-01/witness.txt).
* GPU planning uses `.venv/bin/python scripts/campaigns/electromagnetic/cellular.py . --check`. The 36 accepted coarse solves at `3a863ca` preceded a repeated disordered-mesh failure. Do not restart that job. The corrected `resolved_plan` at `e6c9d15` excludes all eight disordered entries and the completed coarse tasks. Both cards calibrated against the CPU. The corrected launch used `topology.sh` with the script selector `cellular` and 1080 seconds within the 1800-second aggregate limit. Only one attempt was allowed for this corrected workload. The pool cap was 24 GiB per worker, with 16 GiB process data, one thread and durable pairs. The allocation has ended.
* `pack_cells.py` takes a new output directory. It expects the historical private run names on the cluster. It audits both GPU archives and the CPU solve count, exports all FP64 probes, and applies the comparison protocols. The exterior evidence arrived separately after the pack. To review a different run, map the private run names explicitly. Keep failed attempts. The original exporter stopped on a duplicate volume keyword. Its partial outputs were preserved, then `dd00b1f` separated `void_volume` from the mask `volume`.

In `fields.npz` the key is `<run>_<key>_<mask>` with columns x, y, z, weight, then row-major static 4×4 stress. The `features` arrays hold separate diagnostics with placeholder unit weights. In `fields.csv` the ray weights measure length. Mesh arrays in `mesh.npz` are indexed by GPU case key. `cube_map.npz` contains a 19³ image grid. `profiles.npz` and `spheres.npz` follow the q=1 order of their respective CSVs. The sphere fields store r, density, radial and tangential stress including the bath. `radial_map.npz` uses fractional radius and SI fields for 50 nm films at 300 K. All paths in the portable evidence are repository-relative.
## Whole-device optimization

[Results](../../../results/electromagnetic/devices-01/README.md) · [Manifest](../../../results/electromagnetic/devices-01/manifest.json) · [Methods](../../../research/electromagnetic/DEVICE.md)

Rebuild the dashboard and objective tables from the portable archive without running the cluster jobs.

```bash
em=scripts/campaigns/electromagnetic
.venv/bin/python "$em/device_report.py" results/electromagnetic/devices-01
.venv/bin/python -m unittest discover -s tests -p 'test_device_archive.py'
```

Open `results/electromagnetic/devices-01/report.html` in a browser. The page embeds the fields and uses no web libraries.

### CPU replay

Use the cluster checkout and its local environment. For a replay choose a fresh parent below `runs/electromagnetic`. The following commands record the manifest fields that `pack_devices.py` expects. Keep a single thread per worker. The CPU jobs use up to 12 concurrent processes. High orders of the mode-converting problem are the most expensive. Preserve any nonzero exit and use a new directory for corrections.

```bash
em=scripts/campaigns/electromagnetic
py=.venv/bin/python
base=runs/electromagnetic/device-replay
mkdir "$base" || exit 1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
device_cpu_case() (
    dir="$base/$1"
    entry="$em/controls/$2.py"
    shift 2
    mkdir "$dir" || exit 1
    export CUDA_VISIBLE_DEVICES='' LC_ALL=C
    ulimit -v 6291456
    {
        git rev-parse HEAD
        date -u
        echo "$py -u $entry $dir $*"
        "$py" -V
        "$py" -c 'import numpy,scipy;print(numpy.__version__,scipy.__version__)'
        rc=0
        timeout -k 5s 900s "$py" -u "$entry" "$dir" "$@" > "$dir/log" 2>&1 || rc=$?
        echo "$rc" > "$dir/exit"
        date -u
    } > "$dir/manifest" 2>&1
    exit "$rc"
)
device_cpu_case device-check-01 device_check &&
device_cpu_case device-search-01 device_search &&
device_cpu_case device-final-02 device_check "$base/device-search-01" &&
device_cpu_case device-material-02 device_material &&
device_cpu_case device-audit-01 device_audit &&
device_cpu_case device-array-01 device_array &&
device_cpu_case device-coating-01 device_coating &&
device_cpu_case device-web-01 device_web &&
device_cpu_case device-web-check-01 web_check
```

The historical `device-final-01` invocation missed the second argument. `device-material-01` rejected overlapping longitudinal layers. Both appear in the archive and can be omitted from a replay. The radial grid uses 15 angular orders and cutoff 40, followed by 30/70 and 48/98. Independent four-wave matching uses 27/82. The extended 10 nm sign scan uses 125/260 and 215/420. Thermal film comparisons use 17/46 and 38/86. The four recorded optical thicknesses come from one evaporation series. Keep the 300 K film fit fixed when replaying the other bath temperatures.

### GPU replay and export

The recorded GPU allocation is closed. For a separately authorized replay, the launcher takes a fresh ID, selector and time ceiling in seconds. Use `CUDA_VISIBLE_DEVICES=0,1 bash "$em/topology.sh" "$id" "$selector" "$seconds"` on the designated idle node. The three historical selector and ID pairs were `device_lattice` / `device-lattice-01`, `device_cells` / `device-cells-01` and `device_free` / `device-free-01`. Their nominal timeout arguments were 1100, 1700 and 1400 seconds, each set within the **remaining aggregate time** at its launch. Do not add these ceilings or reset the allocation between jobs. The total measured time was 195 s per GPU, one attempt per selector, one CPU thread per process, 24 GiB CuPy pool, 16 GiB process data, with paired durable checkpoints. Inspect the revision and the full plan before resuming. No transfer of private logs is needed.

* `device_lattice.py` evaluates 68 vector-wave comparisons with periodic phases. `device_cells.py` repeats selected cases with normalized rotations, tunes the spherical pair and surveys 47 shape definitions, including scrambled Sobol seed 550. For the historical first sweep use `5460c8a`. Current code uses the corrected rotations. Its matched mean changes relative to the earlier archive are below 2 × 10⁻¹⁴ J/m³.
* `device_free.py` uses deterministic stages. Select the shape by a grid, refine the 12 best, search a neighborhood, vary scale and wall and verify finalists by two independent matching implementations. Angular levels are 7/10/13 for Galerkin and 8/11/14 for QR. Retain all coarse failures to agree, even when the finest values coincide.
* `pack_devices.py INPUT OUTPUT` accepts the common private parent and a fresh destination. For a replay, map the three new GPU directories to the historical names using local symbolic links under the new parent. The additional CPU tables are included automatically. Then run `pack_free.py INPUT OUTPUT` and `device_report.py OUTPUT`. Both exporters use only reviewed fields. The manifest contains revisions and times. Historical times and device counters vary on replay.

All new calculations use FP64, with pairs of doubles for Bloch phases. `q` in the lattice table counts the reciprocal samples per axis. In the other files it indexes the resolution within that experiment. `T` is kelvin. Sizes and gaps are nm. In `verified.csv` the unprefixed metrics refer to the listed core diameter, and `all_` entries refer to the full scoring cut. In `shapes.csv` each `u_D` is the signed mean in J/m³ of a centered ball of diameter D nm. `mJ_m3` in that file negates the best signed sum. `signed` in `free.csv` and `coating.csv` keeps its physical sign. In `array.csv` the measurement shift is in J/m³ of core and `mJ_change` includes the packing factor. The leaderboards use positive magnitudes, mJ/m³ or µJ/kg. Numerical values within roundoff of zero can have either sign.


The connected-host study uses a 5 nm bulk diameter grid, 200–600 nm, crossed with 34, 35, 50 and 118 nm minimum metal thickness. It sets target diameter by the single-void energy zero. In `web.csv` the angular orders 4, 6, 8 and 10 use 3, 3, 4 and 4 points per reciprocal axis and 15, 19, 24 and 28 positive-frequency nodes. The first uses the nearest neighbor shell, the rest include translations within 1.5 pitches. In `web_check.csv` q=0 uses order 7, q=1 uses 10 and q=2 repeats order 10 with a full positive Matsubara sum up to 23. `unpaired` and `signed` refer to bulk-reference and periodic mJ/m³. `pair`, `TE`, `TM`, `shift` refer to core J/m³. The latter three resolve the full periodic correction. The dashboard comparison uses the main web table, while the local refinement table reports the additional checks.
## Open passages

[Portable study](../../../results/electromagnetic/passages-01/README.md) · [Maxwell and bound calculations](../../../research/electromagnetic/PASSAGES.md) · [Manifest](../../../results/electromagnetic/passages-01/manifest.json)

Regenerate the offline interactive comparison from the CSVs without CUDA.

```bash
em=scripts/campaigns/electromagnetic
.venv/bin/python "$em/passage_report.py" results/electromagnetic/passages-01
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s tests -p 'test_passage*.py'
```

### Replaying the numerical work

Use a fresh checkout with no pre-existing run IDs for exact replay. The
private parent is `runs/electromagnetic`. The GPU jobs refer to completed
sibling runs by the historical names. Preserve existing runs. Use the
manifest source revision for each step, the project virtual environment and
the CPU thread settings at the top of this document. The original FP64
environment used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1 and CuPy 13.6.0.
Run from the root. CPU jobs used 9–12 processes with one BLAS thread each
and a 900 s timeout. The helper below records the input version, times and
exit status for the exporter.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
em=scripts/campaigns/electromagnetic
base=runs/electromagnetic
mkdir -p "$base"
run_passage_cpu() {
    local output="$base/passage-$1-01" script="$em/controls/passage_$2.py" rc=0
    shift 2
    mkdir "$output" || return 1
    (
        export CUDA_VISIBLE_DEVICES=""
        ulimit -v 6291456
        git rev-parse HEAD
        LC_ALL=C date -u
        echo "$script $output $*"
        timeout -k 5s 900s .venv/bin/python -u "$script" "$output" "$@" >"$output/log" 2>&1 || rc=$?
        echo "$rc" >"$output/exit"
        LC_ALL=C date -u
        exit "$rc"
    ) >"$output/manifest" 2>&1
}
```

Run each step only after checking its dependencies. The previous GPU
allocation is closed. For a separately authorized two-card replay, each
GPU row uses `CUDA_VISIBLE_DEVICES=0,1 bash "$em/topology.sh" passage-TAG-01 SELECTOR SECONDS`.
Replace TAG with the row tag, SELECTOR with the script stem and SECONDS
with a limit within the remaining allocation. The historical limits were
600, 500 and 950 seconds against 1,800 active seconds per card total.
Actual manifest times were 22, 81 and 33 seconds. Each selector disables
internal retry. Both workers compare against a CPU solve, use disjoint
IDs, one CPU thread each, a 24 GiB CuPy pool, 16 GiB process data and a
durable paired checkpoint. Caps and deadlines apply across attempts.

| Tag | CPU command or GPU selector | Purpose |
| --- | --- | --- |
| scan | `run_passage_cpu scan scan scan` | Apertures, controls and analytic checks |
| chains | `run_passage_cpu chains scan chains` | Finite chains, two mesh levels |
| evolve | `run_passage_cpu evolve evolve` | Four DE populations, seed 413, 10 members and 10 batches each |
| surface | `passage_gpu` | Verify the previous survivors with the ring integral equation |
| de | `passage_de` | Four new DE populations, seed 814, 12 members and 16 batches, promote 15, 6, 3 and 1 per objective before deduplication |
| check | `run_passage_cpu check check` | Grid, PEC, oxide, longitudinal, temperature, tolerances and chain tests |
| field | `passage_field` | Two-sided compactification, aperture threshold and Fourier tensors |
| limit | `run_passage_cpu limit limit` | Finest volume rays, periodic limits and wider disks |
| area | `run_passage_cpu area area` | Integral-equation disk sweep |
| peak | `run_passage_cpu peak peak` | Adaptive sampling at 124–148 nm, narrow-hole controls |

Use exporter revision `8e75c52` or later. Make a fresh output directory,
then run `.venv/bin/python "$em/pack_passages.py" "$output" "$base"` and
`.venv/bin/python "$em/passage_report.py" "$output"`. The exporter
checks the ten manifests and array counts, keeps an earlier periodic
interpolation for comparison and recomputes the original screen's
length inside the device. Raw arrays remain with the run. The signed
data do not require a browser or external library to inspect.

### Column conventions

- `name` is a string, including the underscores separating spline values.
  `hole` is the through-diameter in nm. `N` counts cells and `T` is kelvin.
  Geometry uses nm, volume uses nm³ and disk area uses nm².
- `q` indexes that script's refinement rule. Grid nominal spacings are
  13, 9, 6, 4 and 2.8 nm radially. Surface panels target 20, 11, 6, 4
  and 3 nm. The tensor and disk experiments use distinct local indices.
  Read [the rules](passage_gpu.py), [spatial mask](passage_field.py)
  and [grid generator](../../../src/casimir_search/em/bore.py) for exact values.
- `local`, `center` and `window` are axial null stresses in J/m³. `longest`
  is in nm. `negative` is a magnitude. `positive`, `path`, `left`,
  `right` and `complete` are the positive part, signed interior, both
  exterior integrals and signed sum, all in nJ/m². `closure` compares
  the sum with the interpolated finite range. In `periodic.csv` the
  path covers one pitch and `path_unwrapped` uses one-sided interpolation.
- All field values at finite T give changes from the bath. `bath` is
  $4u_b/3$ in J/m³, `physical` is the signed finite path including the
  bath in nJ/m². `profiles.csv` records axial stress change at `z`.
  `shift` in the grid tables is radial displacement in nm or `hydro`
  for the hydrodynamic sensitivity approximation.
- In `tensor.csv` the r, p, z suffixes denote the radial, azimuthal and
  axial diagonal covariances. `rz` denotes the shear covariance. `last`
  is the largest absolute component of the last retained harmonic.
  In `disks.csv`, `saturated` indicates a radius limited by the sampling
  edge. `leaders.csv` ranks the four finalists at fixed access for the
  four axial metrics and the variable-diameter disks separately.
## Smooth tunnels

[Evidence](../../../results/electromagnetic/tunnels-01/README.md) ·
[Maxwell response and bounds](../../../research/electromagnetic/TUNNELS.md) ·
[Manifest](../../../results/electromagnetic/tunnels-01/manifest.json)

To reanalyze the published tables, run the following in a clean checkout.
The second script embeds the traces in a standalone interactive HTML file.

```bash
em=scripts/campaigns/electromagnetic
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python "$em/tunnel_analysis.py"
.venv/bin/python "$em/tunnel_report.py"
```

For a fresh campaign use a separate clean checkout with an empty
`runs/electromagnetic` tree. Preserve existing runs. The names below
are used by downstream scripts to read finalists. The original GPU
allocation is closed. Schedule GPU commands only within a new approved
allocation on idle cards. CPU jobs use 6–12 single-threaded workers.
The recorded revisions and versions are in the manifest.

```bash
set -eu
py=.venv/bin/python
base=runs/electromagnetic
mkdir -p "$base"
run_tunnel_cpu() (
    export CUDA_VISIBLE_DEVICES=""
    ulimit -v 6291456
    out="$base/tunnel-$1-01"
    job="$em/controls/tunnel_$1.py"
    mkdir "$out"
    {
        git rev-parse HEAD
        date -u
        echo "$py -u $job $out"
        "$py" -V
        "$py" -c 'import numpy,scipy; print(numpy.__version__,scipy.__version__)'
        rc=0
        timeout -k 5s 900s "$py" -u "$job" "$out" > "$out/log" 2>&1 || rc=$?
        echo "$rc" > "$out/exit"
        date -u
    } > "$out/manifest"
    exit "$rc"
)
run_tunnel_cpu grid
run_tunnel_cpu modes
run_tunnel_cpu weak
run_tunnel_cpu limit
run_tunnel_cpu coated
run_tunnel_cpu ends
# Example launch caps in seconds. Enforce the shared allocation separately.
CUDA_VISIBLE_DEVICES=0,1 bash "$em/topology.sh" tunnel-search-01 tunnel_gpu 500
CUDA_VISIBLE_DEVICES=0,1 bash "$em/topology.sh" tunnel-refine-01 tunnel_refine 500
run_tunnel_cpu pair
CUDA_VISIBLE_DEVICES=0,1 bash "$em/topology.sh" tunnel-twist-01 tunnel_twist 600
mkdir "$base/pack-tunnels-01"
"$py" "$em/pack_tunnels.py" "$base/pack-tunnels-01" "$base"
```

Review the portable CSVs and JSON before admitting them to a new result
directory. The packer asserts counts from this run. Checkpoint order,
software versions and near-tied rankings can change across hardware.
Review differences rather than replacing historical results.
The reporting scripts target `tunnels-01`. To analyze a distinct replay,
point `ROOT` in `tunnel_analysis.py` at its new archive and check that
the selected trajectory labels still identify the same finalists.

### Geometry and resolution

[Profiles](../../../src/casimir_search/em/tunnels.py) use
$t=z/L+1/2$. The circular outer wall of each solid is at 215 nm.
Inner walls start at 40 nm plus 115 nm times a dimensionless function
for the parabolic flare $4t(1-t)$, cosine $\sin^2(\pi t)$, double
wave $\sin^2(2\pi t)$, asymmetric drift
$\sin^2(\pi t)(1+0.55\sin(2\pi t))$, waist $(2t-1)^2$ and monotone
ramp $t^2(3-2t)$. The straight control is at 40 nm. The default cubic
spline uses `40_117_185_158_188_128_40` nm. Nonnegative B-spline
weights and one pinned end enforce the clear radius. The refined
proposals limit both endpoint slopes to three. [Helical walls](../../../src/casimir_search/em/helical.py)
use a thin open sheet of radius
$d[1+(0.83+0.36\cos(\phi-2\pi n t))\sin^2(\pi t)]$.
Divide vertex radii by the cosine of half a facet angle. Projection
onto each sector bisector certifies clearance across every triangle.
The fixed-axis ray is never twisted.

* [Surface currents](tunnel_gpu.py) use target panel spacings 20, 11,
  6 and 3.5 nm, frequency orders 14, 22, 30 and 40, angular orders
  34, 44, 54 and 70, and panel degrees 2, 3, 3 and 3. Long graded
  profiles place facets by arc length divided by local radius with
  caps on panel count. [Search refinement](tunnel_refine.py) uses a
  separate population per material. [Helix controls](tunnel_twist.py)
  use 12, 18 and 24 angular facets with 14, 20 and 26 frequency nodes.
* [Grid sweep](controls/tunnel_grid.py), [finalists](controls/tunnel_pair.py)
  and [films](controls/tunnel_coated.py) use the volume propagator at
  nominal radial steps of 12, 8, 5 and 3.5 nm and 14, 21, 29 and 32
  frequency nodes, with adaptive axial clustering for long guides.
  [Termination checks](controls/tunnel_ends.py) refine close to the
  small ripple and repeat the same section four times.
* [Periodic scan](controls/tunnel_modes.py) uses 3, 5 and 7 sidebands
  per side, 28, 40 and 54 nodes in each polar coordinate, and cutoffs
  17, 22 and 28 in mean-radius units. [Floor scan](controls/tunnel_weak.py)
  adds the Cartesian wall expansion. [Replay](controls/tunnel_limit.py)
  uses 9 sidebands per side, 66 nodes per coordinate and cutoff 33.
  All production paths use real FP64 or complex numbers with two FP64
  components. Compare the finite and periodic definitions separately.
## Light propagation

[Results](../../../results/electromagnetic/light-01/README.md) ·
[Assumptions and coefficients](../../../research/electromagnetic/LIGHT.md) ·
[Interactive comparison](../../../results/electromagnetic/light-01/report.html)

Regenerate the HTML locally from the committed tables with
`.venv/bin/python scripts/campaigns/electromagnetic/light_report.py`.
Reproduce the CPU work on a cluster checkout with the published
`tunnels-01` archive and a clean run tree. The scripts use one BLAS
thread per process and at most 12 processes per job. They need no GPU.
Use a fresh base directory for a new run. All geometry and quadrature
choices are deterministic. No random seed is needed.

```bash
set -eu
py=.venv/bin/python
em=scripts/campaigns/electromagnetic
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=""
base=runs/electromagnetic/light-replay-01
mkdir -p "$base"
run_light_cpu() (
    ulimit -v 6291456
    out="$base/light-$1-$2"
    job="$em/controls/light_$1.py"
    mkdir "$out"
    {
        git rev-parse HEAD
        date -u
        echo "$py -u $job $out"
        "$py" -V
        "$py" -c 'import numpy,scipy; print(numpy.__version__,scipy.__version__)'
        rc=0
        timeout -k 5s 900s "$py" -u "$job" "$out" > "$out/log" 2>&1 || rc=$?
        echo "$rc" > "$out/exit"
        date -u
    } > "$out/manifest"
    exit "$rc"
)
run_light_cpu pulse 01
run_light_cpu rays 01
run_light_cpu beam 01
run_light_cpu pitch 01
run_light_cpu check 02
run_light_cpu open 01
mkdir "$base/pack"
"$py" "$em/pack_light.py" "$base/pack" "$base"
cp "$base/light-open-01"/open.csv "$base/light-open-01"/open_traces.csv "$base/light-open-01"/open.json "$base/pack/"
```

* [Rays](controls/light_rays.py) reads the tunnel profiles and uses
  exact cubic-segment integration. Positive signed times denote delays.
  The clipped columns in screen.csv follow the same thermal subtraction
  as tunnels-01. The body and endpoints restore the physical bath.
* [Pitch](controls/light_pitch.py) uses a grid over pitch/clearance
  2–8 in steps of 0.25 at eight amplitudes from 0.002 to 0.08. Each
  amplitude then gets a bounded pitch search over 2–6 and three
  sideband checks with analytic harmonic integrals. The best amplitude
  is at the grid edge. [Open controls](controls/light_open.py) take the
  selected pitch from that run. Surface grades 1 and 2 and volume
  levels 2 and 3 follow the smooth-tunnel rules above.
* [Beam](controls/light_beam.py) keeps 31 radii and compares nominal
  5 and 3.5 nm volume steps. The first ten azimuthal modes contribute
  to both transverse electric and magnetic correlations.
* [Dipole transmission](controls/light_pulse.py) uses real dimensionless
  frequencies 2.4–9.6 with step 0.075, two-point meridian quadrature,
  target spacings 12 and 8 nm and 46 and 58 angular nodes. Repeat on
  3–9 with step 0.15 and 5.5 nm panels at 72 nodes.
  [Independent controls](controls/light_check.py) add 6.5 nm panels,
  degree three, 80 angular nodes, plate and wavefront checks.
  The common 41-point comparison uses the same subset of the two
  denser spectra. The historical failed check-01 is optional for the
  archive reader. Only check-02 contains the corrected tolerances.
* [Pack](pack_light.py) compares envelope peaks on matched grids and
  checks reciprocity, residuals, row counts and signed integrals.
  Open data have a separate manifest. Review CSVs before publication.
  Preserve the previous run under its original ID.
