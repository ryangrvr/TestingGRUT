#!/usr/bin/env bash
# Usage: bash replay.sh scratch. Under 10 minutes on four cores. Python 3.13, NumPy 2.3.5, SciPy, SymPy, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python mirror.py "$1" run
python mirror.py "$1" score
python after.py
python frames.py
