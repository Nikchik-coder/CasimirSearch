#!/usr/bin/env bash
# One budget shared by the device checks, ranking benchmark and full-mesh controls.
set -euo pipefail
cd "$(dirname "$0")/../../.."
id=${1:?Supply the CPU run ID}
stage=${2:?Choose validate, sweep, fine or spot}
[[ $id =~ ^[[:alnum:]][[:alnum:]_.-]*$ && ${CUDA_VISIBLE_DEVICES:-} == 0,1 ]] || exit 2
root=runs/electromagnetic/$id
py=.venv/bin/python
em=scripts/campaigns/electromagnetic
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export CUPY_GPU_MEMORY_LIMIT=25769803776
ulimit -d 16777216
[[ $(cat "$root/cpu.exit") == 0 && -z $(git status --porcelain) ]]
git diff --quiet "$(cat "$root/revision")" HEAD -- src "$em"/{deform,phase2}.py
runner=$em/deform.py
case "$stage" in
    validate) [[ ! -e $root/gpu_start ]]; phases=(check verify);;
    sweep) [[ $(cat "$root/gpu-verify.exit") == 0 ]]; phases=(screen medium);;
    fine) [[ $(cat "$root/gpu-medium.exit") == 0 ]]; phases=(fine);;
    spot) [[ $(cat "$root/gpu-fine.exit") == 0 ]]; runner=$em/spot.py; phases=(spot);;
    *) exit 2;;
esac

worker() {
    local remaining=$((deadline-$(date +%s)))
    (( remaining>0 )) || return 1
    CUDA_VISIBLE_DEVICES="$1" timeout -k 5s "${remaining}s" \
        "$py" -u "$runner" "$root" "$phase" --worker "$1" \
        > "$root/$phase$1.log" 2>&1
}
for phase in "${phases[@]}"; do
    tag="$root/gpu-$phase"
    [[ ! -e $tag.revision && ! -e $root/${phase}0 && ! -e $root/${phase}1 ]]
    # Utilization is averaged over a sampling window after the workers exit.
    for attempt in 1 2 3 4 5; do
        apps=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)
        [[ -z "$apps" ]] || { echo "Active compute processes"; exit 1; }
        idle=$(nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits)
        if [[ $(grep -c '^0, 0$' <<<"$idle") == 2 ]]; then break; fi
        sleep 1
    done
    [[ $(grep -c '^0, 0$' <<<"$idle") == 2 ]] || { echo "Devices busy"; exit 1; }
    if [[ $phase == check ]]; then
        date +%s > "$root/gpu_start"
    fi
    deadline=$(($(cat "$root/gpu_start")+1785))
    (( deadline>$(date +%s) )) || exit 1
    git rev-parse HEAD > "$tag.revision"
    {
        date -u
        echo "CUDA_VISIBLE_DEVICES=0,1 bash $em/deform_gpu.sh $id $stage"
        echo "$py -u $runner $root $phase --worker {0,1}"
        "$py" -c 'from importlib.metadata import version;print(version("cupy-cuda12x"))'
        nvidia-smi --query-gpu=index,name,uuid --format=csv
    } > "$tag.manifest"
    nvidia-smi --query-gpu=timestamp,index,memory.used,utilization.gpu \
        --format=csv,noheader,nounits -lms 500 > "$tag.memory.csv" &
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
    echo "$rc" > "$tag.exit"
    date -u >> "$tag.manifest"
    (( ! rc )) || { echo "$phase failed, inspect $root"; exit 1; }
    echo "$phase finished"
done
