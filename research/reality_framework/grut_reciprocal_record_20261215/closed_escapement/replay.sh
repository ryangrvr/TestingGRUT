#!/usr/bin/env bash
# Usage: bash replay.sh scratch
# scratch must hold first/, mature/, live and schedule, built as in ../collective_backreaction/maturity.py and campaign.py.
# About half an hour of four processor cores for run.py. Python 3.13, NumPy 2.3.5, SciPy 1.17.0, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
w=$(cd "$1" && pwd);old=$(mktemp -d);cp forecast.json scores.json verify.json ripple.json "$old"
python grow.py "$w" $(seq 170 189)
mkdir -p "$w/tables";python spins.py "$w/tables"
python forecast.py "$w";cmp forecast.json "$old/forecast.json"
python run.py "$w"
python score.py "$w"
python verify.py "$w"
python ripple.py "$w"
for f in scores verify ripple;do cmp $f.json "$old/$f.json" || echo "$f.json differs. Inspect before use." >&2;done
# The distant signal, section 7. pulse is the parent's ../autonomous_conversion/pulse.cpp, built as in its replay.sh. About ten minutes.
if [ $# -gt 1 ];then python carry.py "$w" "$2";python carry.py "$w" "$2" score;fi
