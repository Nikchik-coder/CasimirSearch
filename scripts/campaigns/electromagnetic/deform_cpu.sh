#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
id=${1:?new run ID}
stage=${2:?cpu, screen or medium}
[[ $id =~ ^[[:alnum:]][[:alnum:]_.-]*$ ]] || exit 2
root=runs/electromagnetic/$id
py=.venv/bin/python
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=""
ulimit -v 8388608
case "$stage" in
    cpu)
        mkdir -p runs/electromagnetic
        mkdir "$root"
        git rev-parse HEAD > "$root/revision"
        ;;
    screen|medium)
        [[ $(cat "$root/cpu.exit") == 0 && ! -e $root/$stage.log ]]
        [[ $(cat "$root/revision") == "$(git rev-parse HEAD)" ]]
        ;;
    *) exit 2;;
esac
cmd=(timeout -k 5s 1200s "$py" -u scripts/campaigns/electromagnetic/deform.py "$root" "$stage" --processes 14)
{
    date -u
    "$py" -V
    "$py" -c 'import numpy,scipy; print(numpy.__version__,scipy.__version__)'
    echo "${cmd[*]}"
} > "$root/$stage.manifest"
rc=0
"${cmd[@]}" > "$root/$stage.log" 2>&1 || rc=$?
echo "$rc" > "$root/$stage.exit"
date -u >> "$root/$stage.manifest"
exit "$rc"
