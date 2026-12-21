#!/usr/bin/env bash
# Run the CPU checks first. The separate GPU stage needs two idle, allocated devices.
set -euo pipefail
cd "$(dirname "$0")/../../.."
em=scripts/campaigns/electromagnetic
py=.venv/bin/python
id=${1:?Supply a new run ID}
stage=${2:?Choose cpu, gpu or columns}
[[ $id =~ ^[[:alnum:]][[:alnum:]_.-]*$ ]] || exit 2
root=runs/electromagnetic/$id
started=$root/gpu_start
options=()
runner=panel_study.py
if [[ ${3:-} == --mirror ]]; then
    [[ $(cat "$root/study.exit") == 0 ]]
    root=$root/mirror
    options=(--mirror)
elif [[ ${3:-} == --matched ]]; then
    [[ $(cat "$root/mirror/study.exit") == 0 ]]
    root=$root/matched
    runner=matched.py
elif [[ -n ${3:-} ]]; then
    exit 2
fi
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
if [[ $stage == cpu ]]; then
    mkdir -p runs/electromagnetic
    mkdir "$root"
    export CUDA_VISIBLE_DEVICES=""
    ulimit -v 8388608
    git rev-parse HEAD > "$root/revision"
    {
        date -u
        "$py" -V
        "$py" -c 'from importlib.metadata import version
for pkg in ("numpy","scipy"):
    print(pkg,version(pkg))'
    } > "$root/cpu.manifest"
    rc=0
    timeout -k 5s 600s "$py" -u "$em/$runner" "$id" cpu "${options[@]}" > "$root/cpu.log" 2>&1 || rc=$?
    echo "$rc" > "$root/cpu.exit"
    exit "$rc"
fi
[[ ${CUDA_VISIBLE_DEVICES:-} == 0,1 ]] || exit 2
if [[ $stage == columns && ${3:-} == --mirror ]]; then
    [[ $(cat "$root/study.exit") == 0 && ! -e $root/columns.revision ]]
    # Require the same numerical implementation as the verified mirror sweep.
    git diff --quiet "$(cat "$root/revision")" HEAD -- src/casimir_search/em/{basis,green,integrate,mirror,panels,runtime,sampling}.py "$em/panel_study.py"
    phases=(columns)
else
    [[ $stage == gpu && ! -e $root/gpu_start ]] || exit 2
    [[ $(cat "$root/cpu.exit") == 0 && $(cat "$root/revision") == "$(git rev-parse HEAD)" ]]
    phases=(check study)
fi
export CUPY_GPU_MEMORY_LIMIT=25769803776
ulimit -d 16777216
worker() {
    local remaining=$((deadline-SECONDS))
    (( remaining>0 )) || return 1
    CUDA_VISIBLE_DEVICES="$1" timeout -k 5s "${remaining}s" \
        "$py" -u "${program[@]}" --worker "$1" \
        > "$root/$phase$1.log" 2>&1
}
for phase in "${phases[@]}"; do
    idle=$(nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits)
    [[ $(grep -c '^0, 0$' <<<"$idle") == 2 ]] || { echo "Devices busy"; exit 1; }
    apps=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)
    [[ -z "$apps" ]] || exit 1
    if [[ $phase == columns ]]; then
        program=("$em/columns.py" "$id")
        git rev-parse HEAD > "$root/columns.revision"
    else
        program=("$em/$runner" "$id" "$phase" "${options[@]}")
    fi
    if [[ $phase == check ]]; then
        date +%s > "$root/gpu_start"
    fi
    if [[ $phase != study ]]; then
        deadline=$((SECONDS+1185-$(date +%s)+$(cat "$started")))
        (( deadline>SECONDS )) || exit 1
        "$py" -c 'from importlib.metadata import version;print(version("cupy-cuda12x"))' > "$root/$phase.cupy.version"
    fi
    date -u > "$root/$phase.manifest"
    nvidia-smi --query-gpu=timestamp,index,memory.used,utilization.gpu \
        --format=csv,noheader,nounits -lms 500 > "$root/$phase.memory.csv" &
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
    echo "$rc" > "$root/$phase.exit"
    date -u >> "$root/$phase.manifest"
    (( ! rc )) || { echo "$phase failed, inspect $root"; exit 1; }
    echo "$phase finished"
done
