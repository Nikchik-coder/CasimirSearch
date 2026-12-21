#!/usr/bin/env bash
# Run only under an approved two-device allocation. Require idle cards.
set -euo pipefail
cd "$(dirname "$0")/../../.."
em=scripts/campaigns/electromagnetic
py=.venv/bin/python
cpu_id=${1:?Supply a new CPU run ID}
gpu_id=${2:?Supply a new GPU run ID}
for id in "$cpu_id" "$gpu_id"; do
    [[ $id =~ ^[[:alnum:]][[:alnum:]_.-]*$ ]] || exit 2
done
[[ "$cpu_id" != "$gpu_id" && ${CUDA_VISIBLE_DEVICES:-} == 0,1 ]] || exit 2
cpu=runs/electromagnetic/$cpu_id
gpu=runs/electromagnetic/$gpu_id
mkdir -p runs/electromagnetic
mkdir "$cpu" "$gpu"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export CUPY_GPU_MEMORY_LIMIT=25769803776
{
    git rev-parse HEAD
    date -u
    "$py" -V
    "$py" -c 'from importlib.metadata import version
for pkg in ("numpy","scipy","cupy-cuda12x"):
    print(pkg,version(pkg))'
} > "$gpu/manifest.txt"
(
    export CUDA_VISIBLE_DEVICES=""
    ulimit -v 8388608
    timeout -k 5s 600s "$py" "$em/phase2.py" "$cpu_id" cpu --workers 6 > "$cpu/cpu.log" 2>&1
    timeout -k 5s 240s "$py" "$em/diagnose.py" "$cpu_id" timing --cpu-id "$cpu_id" > "$cpu/timing.log" 2>&1
)
deadline=$((SECONDS+1785))
ulimit -d 16777216
worker() {
    local remaining=$((deadline-SECONDS))
    (( remaining>0 )) || return 1
    CUDA_VISIBLE_DEVICES="$1" timeout -k 5s "${remaining}s" \
        "$py" -u "$em/$program" "$gpu_id" "$phase" --device "$1" --cpu-id "$cpu_id" \
        > "$gpu/$phase$1.log" 2>&1
}
for phase in benchmark sweep diagnose; do
    idle=$(nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits)
    [[ $(grep -c '^0, 0$' <<<"$idle") == 2 ]] || { echo "Devices busy"; exit 1; }
    program=phase2.py
    if [[ $phase == diagnose ]]; then program=diagnose.py; fi
    nvidia-smi --query-gpu=timestamp,index,memory.used,utilization.gpu \
        --format=csv,noheader,nounits -lms 500 > "$gpu/$phase.memory.csv" &
    watcher=$!
    trap 'kill "$watcher" 2>/dev/null || true' EXIT
    worker 0 & a=$!
    worker 1 & b=$!
    rc=0
    wait "$a" || rc=1
    wait "$b" || rc=1
    kill "$watcher" 2>/dev/null || true
    wait "$watcher" || true
    trap - EXIT
    echo "$rc" > "$gpu/$phase.exit"
    (( ! rc )) || { echo "$phase failed, inspect $gpu"; exit 1; }
    echo "$phase finished"
done
