#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
id=${1:?Supply the CPU run ID}
[[ $id =~ ^[[:alnum:]][[:alnum:]_.-]*$ ]] || exit 2
root=runs/electromagnetic/$id
py=.venv/bin/python
em=scripts/campaigns/electromagnetic
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=""
ulimit -v 8388608
[[ $(cat "$root/screen.exit") == 0 && ! -e $root/depth.revision && -z $(git status --porcelain) ]]
git diff --quiet "$(cat "$root/revision")" HEAD -- src "$em"/{deform,phase2}.py
git rev-parse HEAD > "$root/depth.revision"
cmd=(timeout -k 5s 600 "$py" -u "$em/depth_check.py" "$root/depth")
{
    date -u
    "$py" -V
    "$py" -c 'import numpy,scipy; print(numpy.__version__,scipy.__version__)'
    echo "${cmd[*]}"
} > "$root/depth.manifest"
rc=0
"${cmd[@]}" > "$root/depth.log" 2>&1 || rc=$?
echo "$rc" > "$root/depth.exit"
date -u >> "$root/depth.manifest"
exit "$rc"
