#!/usr/bin/env bash
# Usage: bash replay.sh scratch. Under two minutes. Python 3.13, NumPy 2.3.5, SciPy 1.17.0, g++ 13.3 with libquadmath.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$1"
python score.py
python limit.py "$1"
python slow.py slow.json
