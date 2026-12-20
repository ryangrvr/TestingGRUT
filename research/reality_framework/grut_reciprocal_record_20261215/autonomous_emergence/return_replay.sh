#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
w=$(mktemp -d "${TMPDIR:-/tmp}/grut-return.XXXXXXXX")
printf 'Return test directory %s\n' "$w"
python return_inputs.py "$w"
python return_run.py "$w"
python return_inputs.py "$w" phase
python return_run.py "$w" phase
python crossing.py "$w"
python retime.py "$w"
python return_figure.py "$w"
python return_verify.py "$w"
for file in return_run.json phase_run.json crossing.json retime.json return_result.png;do
    cmp "$file" "$w/$file"
    printf 'Identical %s\n' "$file"
done
