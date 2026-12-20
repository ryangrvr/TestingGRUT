#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
w="$1"
check() {
    cmp "$1.json" "$w/$1.json"
    printf 'Identical %s\n' "$1"
}
python constraint.py "$w"; check constraint
python filtered.py "$w"
for name in new_supports filtered ballot_scan; do check "$name"; done
python final_scan.py "$w" forecast; check ballot_forecast
python final_scan.py "$w" score; check ballot_magnetic
python coverage.py "$w"; check coverage
python depth.py "$w"; check depth
python screen.py "$w"; check screen
python bulk.py "$w"; check bulk
python plot.py "$w/result.png"
cmp result.png "$w/result.png"
printf 'Identical figure\n'
python verify.py "$w"
