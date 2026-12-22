#!/usr/bin/env bash
# Phase 5 shared 30-minute deadline. Leave 15 seconds for teardown.
set -euo pipefail
cd "$(dirname "$0")/../../.."
id=${1:?Supply a unique run id}
[[ $id =~ ^[[:alnum:]][[:alnum:]_.-]*$ && ${CUDA_VISIBLE_DEVICES:-} == 0,1 ]]
[[ -z $(git status --porcelain) ]]
root=runs/electromagnetic/$id
py=.venv/bin/python
em=scripts/campaigns/electromagnetic
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export CUPY_GPU_MEMORY_LIMIT=25769803776
ulimit -d 16777216
script=topology
parent=${2:-}
duration=1785
if [[ $parent =~ ^(mechanism|scaling|optimize_box|yee_study|yee_orders|yee_finalists|yee_focus|edge_check|shells|shell_cuts|shell_verify|shell_free|shell_check|shell_sources|shell_targets|shell_local|shell_bridges|gradient|gradient_rwg|gradient_bound|convex_study|bowl_check|gap_scan|gap_validate|cellular|device_lattice|device_cells|device_free|passage_gpu|passage_de|passage_field|tunnel_gpu|tunnel_refine|tunnel_twist)$ ]]; then
    script=$parent
    duration=${3:?Supply phase 6 time limit in seconds}
    [[ $duration =~ ^[0-9]+$ ]] && (( duration>=30 && duration<=3585 )) || exit 1
elif [[ -n $parent ]]; then
    [[ $parent =~ ^[[:alnum:]][[:alnum:]_.-]*$ && $parent != "$id" ]]
    parent_root=runs/electromagnetic/$parent
    [[ $(cat "$parent_root/topology.exit") == 0 ]]
    script=channel
    if [[ -s $parent_root/parent && -n $(cat "$parent_root/parent") ]]; then
        script=resolution
    fi
fi
if [[ ! -d $root ]]; then
    mkdir "$root"
    git rev-parse HEAD > "$root/revision"
    echo "$parent" > "$root/parent"
    echo "$duration" > "$root/duration"
    if [[ -z $parent || -z ${parent_root:-} ]]; then
        date +%s > "$root/start"
    else
        cat "$parent_root/start" > "$root/start"
    fi
fi
exec 8>"$root/lock"
flock -n 8
[[ $(cat "$root/parent") == "$parent" ]]
tag="$root/topology"
[[ ! -e $tag.exit || $(cat "$tag.exit") != 0 ]]
[[ $(git rev-parse HEAD) == "$(cat "$root/revision")" ]]
[[ ! -e $root/duration || $(cat "$root/duration") == "$duration" ]]
deadline=$(($(cat "$root/start")+duration))
for retry in 1 2 3; do
    if [[ $script == device_cells && $retry == 3 ]]; then break; fi
    if [[ ( $script == cellular || $script == tunnel_twist || $script == tunnel_refine || $script == tunnel_gpu || $script == passage_field || $script == passage_de || $script == passage_gpu || $script == device_free ) && $retry != 1 ]]; then break; fi
    run=$tag.$(date +%s)
    for check in 1 2 3 4 5; do
        [[ -z $(nvidia-smi --query-compute-apps=pid --format=csv,noheader) ]] || exit 1
        idle=$(nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits)
        if [[ $(grep -c '^0, 0$' <<<"$idle") == 2 ]]; then break; fi
        sleep 1
    done
    [[ $(grep -c '^0, 0$' <<<"$idle") == 2 ]] || exit 1
    remaining=$((deadline-$(date +%s)))
    (( remaining>0 ))
    {
        git rev-parse HEAD
        date -u
        echo "CUDA_VISIBLE_DEVICES=0,1 bash $em/topology.sh $id $parent $duration"
        echo "$py -u $em/$script.py $root"
        "$py" -V
        "$py" -c 'from importlib.metadata import version;print([version(n) for n in ("numpy","scipy","cupy-cuda12x")])'
        nvidia-smi --query-gpu=index,name,uuid --format=csv
    } > "$run.manifest"
    nvidia-smi --query-gpu=timestamp,index,memory.used,utilization.gpu --format=csv,noheader,nounits -lms 1000 > "$run.memory.csv" &
    watcher=$!
    trap 'kill "$watcher" 2>/dev/null || true' EXIT
    rc=0
    timeout -k 5s "${remaining}s" "$py" -u "$em/$script.py" "$root" > "$run.log" 2>&1 || rc=$?
    kill "$watcher" 2>/dev/null || true
    wait "$watcher" || true
    trap - EXIT
    date -u >> "$run.manifest"
    echo "$rc" > "$run.exit"
    echo "$rc" > "$tag.exit"
    echo "$run exit $rc"
    if (( rc==0 || rc==124 )); then exit "$rc"; fi
    sleep 5
done
exit "$rc"
