#!/usr/bin/env bash
# Usage: bash replay.sh scratch. About two hours on four cores. Python 3.13, NumPy 2.3.5, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python ways.py "$1" power
python ways.py "$1" run
python ways.py "$1" score
