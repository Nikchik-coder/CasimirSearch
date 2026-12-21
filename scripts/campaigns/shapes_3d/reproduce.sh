#!/usr/bin/env bash
# Replay the supplied CPU pilot from scratch into a fresh, ignored directory.
set -euo pipefail
scripts=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$scripts/../../.." && pwd)
python="$root/.venv/bin/python"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
id=${1:?Supply a new run ID}
[[ $id =~ ^[[:alnum:]][[:alnum:]_.-]*$ ]] || exit 2
mkdir -p "$root/runs/shapes_3d"
mkdir "$root/runs/shapes_3d/$id"
cd "$root/runs/shapes_3d/$id"
exec > >(tee run.log) 2>&1
git rev-parse HEAD
"$python" -V
"$python" "$scripts/smoke.py"
args=(--n 24 --rounds 7 --pop 36 --random 256)
"$python" "$scripts/search3d.py" --out pilot.csv "${args[@]}"
"$python" "$scripts/search3d.py" --paired --seed 88 --out pilot-paired.csv "${args[@]}"
"$python" "$scripts/validate3d.py" --out verified --levels 5
"$python" "$scripts/crosscheck.py" verified --out crosscheck.csv
"$python" "$scripts/refine.py"
"$python" "$scripts/twist.py"
"$python" "$scripts/paired.py"
"$python" "$scripts/subsets.py" --dir interactions
"$python" "$scripts/make_viewer.py"
