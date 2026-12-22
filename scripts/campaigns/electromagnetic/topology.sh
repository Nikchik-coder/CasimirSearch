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
if mkdir "$root"; then
    git rev-parse HEAD > "$root/revision"
    date +%s > "$root/start"
fi
exec 8>"$root/lock"
flock -n 8
tag="$root/topology"
[[ ! -e $tag.exit || $(cat "$tag.exit") != 0 ]]
original=$(cat "$root/revision")
if [[ $(git rev-parse HEAD) != "$original" ]]; then
    # The only compatible revision change raises the isolated face ceiling.
    # Require the reviewed file content and no changes to any other inputs.
    [[ $original == 302e397daa3e505c6a110521a9d997344689f087 ]]
    [[ $(git rev-parse HEAD:src/casimir_search/em/integrate.py) == 2c52d6d54cc0aca944f8d7d9f0c46b4b76cc4dfb ]]
    git diff --quiet "$original" HEAD -- src scripts results uv.lock pyproject.toml ":!$em/topology.sh" ":!src/casimir_search/em/integrate.py"
fi
deadline=$(($(cat "$root/start")+1785))
for retry in 1 2 3; do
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
        echo "CUDA_VISIBLE_DEVICES=0,1 bash $em/topology.sh $id"
        echo "$py -u $em/topology.py $root"
        "$py" -V
        "$py" -c 'from importlib.metadata import version;print([version(n) for n in ("numpy","scipy","cupy-cuda12x")])'
        nvidia-smi --query-gpu=index,name,uuid --format=csv
    } > "$run.manifest"
    nvidia-smi --query-gpu=timestamp,index,memory.used,utilization.gpu --format=csv,noheader,nounits -lms 1000 > "$run.memory.csv" &
    watcher=$!
    trap 'kill "$watcher" 2>/dev/null || true' EXIT
    rc=0
    timeout -k 5s "${remaining}s" "$py" -u "$em/topology.py" "$root" > "$run.log" 2>&1 || rc=$?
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
