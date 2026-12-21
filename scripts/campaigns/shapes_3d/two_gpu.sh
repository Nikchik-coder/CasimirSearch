#!/usr/bin/env bash
# One 64-node search per card. Invoke under GNU timeout as in the campaign README.
set -euo pipefail
scripts=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$scripts/../../.." && pwd)
cd "$root"
python="$root/.venv/bin/python"
id=${1:?Supply a new run ID}
[[ $id =~ ^[[:alnum:]][[:alnum:]_.-]*$ ]] || exit 2
IFS=, read -ra devices <<< "${CUDA_VISIBLE_DEVICES:?Select two allocated GPU indices}"
if [[ ${#devices[@]} != 2 || ! ${devices[0]} =~ ^[0-9]+$ || ! ${devices[1]} =~ ^[0-9]+$ || ${devices[0]} == "${devices[1]}" ]]; then
    echo "Select exactly two distinct GPU indices." >&2
    exit 2
fi
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export CUPY_GPU_MEMORY_LIMIT=8589934592
ulimit -d 16777216
job="runs/shapes_3d/$id"
mkdir -p runs/shapes_3d
mkdir "$job"
{
    git rev-parse HEAD
    date -u
    "$python" -V
    "$python" -c 'from importlib.metadata import version
for pkg in ("numpy", "scipy", "cupy-cuda12x"):
    print(pkg, version(pkg))'
    echo "devices=$CUDA_VISIBLE_DEVICES pool_bytes=$CUPY_GPU_MEMORY_LIMIT"
} > "$job/manifest.txt"
echo "Logs and CSVs in $job"
smoke() {
    export CUDA_VISIBLE_DEVICES="${devices[$1]}"
    "$python" -u "$scripts/smoke.py" --gpu
}
search() {
    export CUDA_VISIBLE_DEVICES="${devices[$1]}"
    local family=()
    if [[ $1 == 1 ]]; then family+=(--paired); fi
    "$python" -u "$scripts/search3d.py" "${family[@]}" --gpu --seed "$((41+47*$1))" \
        --metric minimal --n 64 --eta .68 --rot "$1" --nf 22 --grid 2 9 5 \
        --random 256 --rounds 7 --pop 36 --out "$job/search$1.csv" || return 1
    "$python" -u "$scripts/validate3d.py" "${family[@]}" --gpu --levels 4 \
        --metric minimal --search "$job/search$1.csv" --out "$job/recheck$1"
}
# Both CPU/GPU checks must succeed before either worker starts a search.
for phase in smoke search; do
    "$phase" 0 >> "$job/worker0.log" 2>&1 & first=$!
    "$phase" 1 >> "$job/worker1.log" 2>&1 & second=$!
    status=0
    wait "$first" || status=1
    wait "$second" || status=1
    if (( status )); then echo "$phase failed. Inspect $job/worker*.log" >&2; exit 1; fi
    echo "$phase finished on both cards"
done
