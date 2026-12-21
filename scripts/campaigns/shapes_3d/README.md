# 3D scalar campaign

Run from the repository root. Start with `uv sync --locked` for CPU work.
On a CUDA 12 toolkit installation use `uv sync --locked --extra cuda12` in
the project environment. Set the thread limits even on a large machine.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python scripts/campaigns/shapes_3d/smoke.py
```

## CPU reproduction

```bash
bash scripts/campaigns/shapes_3d/reproduce.sh cpu-replay-01
```

This creates a fresh `runs/shapes_3d/cpu-replay-01/`. Choose a new ID
for each attempt. [reproduce.sh](reproduce.sh) gives the individual commands
and their order. The original pilot used 24 surface nodes per body during
search. Its structured controls, Sobol sampling and differential evolution
write one CSV row per evaluation, including repeated trials.

[validate3d.py](validate3d.py) refines the regular controls and optionally a
search winner. [crosscheck.py](crosscheck.py) uses a separate surface
integral. [refine.py](refine.py) and [paired.py](paired.py) generate the
original pilot grids for staggered and aligned cases respectively.
[twist.py](twist.py) rotates a triple at fixed height. [subsets.py](subsets.py)
computes all nonempty subsets for the interaction analysis.
[make_viewer.py](make_viewer.py) builds a standalone viewer in the run folder.

## Two-device pilot

Only run within an allocated time and resource budget. Confirm both cards
are free and select them explicitly. The example uses two visible indices.

```bash
CUDA_VISIBLE_DEVICES=0,1 timeout --kill-after=5s 895s \
    bash scripts/campaigns/shapes_3d/two_gpu.sh pilot-01
```

[The launcher](two_gpu.sh) requires a fresh run ID. It sets one BLAS thread,
an 8 GiB CuPy pool per worker and a 16 GiB host data limit per process.
CUDA overhead is additional. Both workers compare float64 CPU and GPU
stresses on the same probes before either search starts. A failed gate
ends the run. There are no restart checkpoints.

| Worker | Family | Seed | Mesh rotation | Validation controls |
| --- | --- | ---: | ---: | --- |
| 0 | Six sectors | 41 | 0 | Staggered |
| 1 | Upper and lower triples | 88 | 1 | Aligned |

Both optimize the minimal mean with 64 surface nodes per body, 22 frequency
nodes, source fraction 0.68, a 2 × 9 × 5 cylinder rule, 256 Sobol samples and
seven generations of population 36 after structured controls. Compare the
144-node rows in `recheck0/checks.csv` and `recheck1/checks.csv` on their common
validation grid. The conformal mean is a secondary measurement. Use the
saved designs for the CPU surface check, e.g.

```bash
run=runs/shapes_3d/pilot-01
.venv/bin/python scripts/campaigns/shapes_3d/crosscheck.py "$run/recheck1" \
    --n 144 --out "$run/surface1.csv"
```

See the [study plan](../../../research/shapes_3d/PLAN.md) for units, geometry
and limitations. [preview.py](preview.py) shows an earlier spheroid example
with different dimensions. It supplies no inputs to the scalar solver.

## Matched CPU run and result tables

To check both families on CPU, use the same search settings as the GPU
launcher. Start the two independent workers together when the CPU budget
allows. Each new comparison needs a fresh ID. Run from the repository root.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
scripts=scripts/campaigns/shapes_3d
job=runs/shapes_3d/cpu-match-01
mkdir -p runs/shapes_3d
mkdir "$job" || exit 1
for i in 0 1; do
    family=()
    if [[ $i == 1 ]]; then family=(--paired); fi
    (
        ulimit -v 6291456
        timeout -k 5s 600s .venv/bin/python -u "$scripts/search3d.py" \
            "${family[@]}" --seed "$((41+47*i))" --n 64 --eta .68 --rot "$i" \
            --nf 22 --grid 2 9 5 --random 256 --rounds 7 --pop 36 \
            --out "$job/search$i.csv" &&
        timeout -k 5s 300s .venv/bin/python -u "$scripts/validate3d.py" \
            "${family[@]}" --levels 4 --search "$job/search$i.csv" --out "$job/recheck$i"
    ) > "$job/worker$i.log" 2>&1 &
    pids[$i]=$!
done
wait "${pids[0]}" && wait "${pids[1]}"
```

After both workers finish successfully, run
`.venv/bin/python scripts/campaigns/shapes_3d/pack_search.py RUN_ID` for
either backend. This checks search counts, the saved minimum and the four
validation levels before writing the two winners and 24 validation rows
to a new `results/shapes_3d/RUN_ID/`. Review the tables, document the run
and keep the full search histories and machine logs local.
