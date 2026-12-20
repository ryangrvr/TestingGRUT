#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
w=${1:-$(mktemp -d)}
mkdir -p "$w"
w=$(cd "$w" && pwd)
old=../autonomous_emergence
printf 'Scratch %s\n' "$w"
for arm in base phase; do
    python "$old/return_inputs.py" "$w" "$arm"
    python "$old/return_run.py" "$w" "$arm"
done
python "$old/crossing.py" "$w"
python "$old/retime.py" "$w"
python "$old/return_verify.py" "$w"
for file in return_run phase_run crossing retime; do cmp "$old/$file.json" "$w/$file.json"; done
python inputs.py "$w" "$w"
python fresh_inputs.py "$w"
python trial.py "$w" "$w"
python score.py "$w" "$w"
python standby.py "$w" "$w"
for file in paths fresh_paths results standby transfer; do cmp "$file.json" "$w/$file.json"; done
