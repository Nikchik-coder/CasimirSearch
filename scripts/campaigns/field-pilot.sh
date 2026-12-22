#!/usr/bin/env bash
# Run from a clean checkout. Arguments are a run path, GPU ID or cpu, timeout, script and args.
set -eu
out=$1
device=$2
budget=$3
shift 3
[[ "$out" =~ ^runs/[a-z]+/[a-z0-9-]+$ && "$budget" =~ ^[0-9]+$ ]]
[[ -z $(git status --porcelain) ]] || exit 2
mkdir -p "$(dirname "$out")"
mkdir "$out"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
if [[ "$device" == cpu ]]; then
  export CUDA_VISIBLE_DEVICES=""
  ulimit -v 6291456
else
  [[ "$device" == 0 || "$device" == 1 ]]
  export CUDA_VISIBLE_DEVICES="$device"
  export CUPY_GPU_MEMORY_LIMIT=25769803776
  ulimit -d 16777216
  nvidia-smi -i "$device" --query-gpu=timestamp,uuid,memory.used,utilization.gpu --format=csv -lms 500 > "$out/device.log" &
  monitor=$!
  trap 'kill "$monitor" 2>/dev/null || true' EXIT
fi
{
  date -u -Iseconds
  git rev-parse HEAD
  printf '%q ' "$0" "$out" "$device" "$budget" "$@"
  echo
  .venv/bin/python -V
  .venv/bin/python -c 'import numpy,scipy; print(numpy.__version__,scipy.__version__)'
} > "$out/manifest"
code=0
timeout -k 8 "$budget" .venv/bin/python -u "$@" "$out" > "$out/log" 2>&1 || code=$?
date -u -Iseconds >> "$out/manifest"
echo "$code" > "$out/exit"
exit "$code"
