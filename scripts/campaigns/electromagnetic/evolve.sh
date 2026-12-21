#!/usr/bin/env bash
# The wall limit is shared by validation, optimization, verification and retries.
set -euo pipefail
cd "$(dirname "$0")/../../.."
id=${1:?Supply a unique run id}
phase=${2:?Supply a stage}
[[ $id =~ ^[[:alnum:]][[:alnum:]_.-]*$ && ${CUDA_VISIBLE_DEVICES:-} == 0,1 ]]
[[ -z $(git status --porcelain) ]]
root=runs/electromagnetic/$id
py=.venv/bin/python
em=scripts/campaigns/electromagnetic
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export CUPY_GPU_MEMORY_LIMIT=25769803776
ulimit -d 16777216
case $phase in
    validate) if [[ ! -d $root ]]; then
        mkdir "$root"
        git rev-parse HEAD > "$root/revision"
        date +%s > "$root/start"
    fi;;
    search) [[ $(cat "$root/validate.exit") == 0 ]];;
    verify) [[ $(cat "$root/search.exit") == 0 ]];;
    *) exit 2;;
esac
exec 8>"$root/lock"
flock -n 8
tag="$root/$phase"
[[ ! -e $tag.exit || $(cat "$tag.exit") != 0 ]]
git diff --quiet "$(cat "$root/revision")" HEAD -- src/casimir_search/em "$em"/pec_trial.py uv.lock
deadline=$(($(cat "$root/start")+17985))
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
        echo "CUDA_VISIBLE_DEVICES=0,1 bash $em/evolve.sh $id $phase"
        echo "$py -u $em/evolve.py $root $phase"
        "$py" -V
        "$py" -c 'from importlib.metadata import version;print([version(n) for n in ("numpy","scipy","cupy-cuda12x")])'
        nvidia-smi --query-gpu=index,name,uuid --format=csv
    } > "$run.manifest"
    nvidia-smi --query-gpu=timestamp,index,memory.used,utilization.gpu --format=csv,noheader,nounits -lms 1000 > "$run.memory.csv" &
    watcher=$!
    trap 'kill "$watcher" 2>/dev/null || true' EXIT
    rc=0
    timeout -k 5s "${remaining}s" "$py" -u "$em/evolve.py" "$root" "$phase" > "$run.log" 2>&1 || rc=$?
    kill "$watcher" 2>/dev/null || true
    wait "$watcher" || true
    trap - EXIT
    date -u >> "$run.manifest"
    echo "$rc" > "$run.exit"
    echo "$rc" > "$tag.exit"
    echo "$run exit $rc"
    if (( rc==0 || rc==124 )) || [[ $phase == validate && -f $root/gate.json ]]; then exit "$rc"; fi
    sleep 5
done
exit "$rc"
