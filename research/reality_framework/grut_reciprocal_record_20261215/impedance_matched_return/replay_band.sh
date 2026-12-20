#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
w=$1
python speed.py "$w"
python band_inputs.py "$w"
python band.py "$w"
python refine.py "$w"
python free.py "$w"
python reaction.py "$w"
for file in speed band_inputs band refine free reaction; do cmp "$file.json" "$w/$file.json"; done
python verify.py "$w"
python figure.py "$w"
