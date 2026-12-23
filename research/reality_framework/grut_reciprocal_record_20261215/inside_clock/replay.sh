#!/usr/bin/env bash
# Usage: bash replay.sh scratch. About 20 minutes on four cores. Python 3.13, NumPy 2.3.5, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python lot.py
python inside.py "$1" run
python inside.py "$1" score
python after.py "$1/after"          # written after the freeze: the two claims of the derivation, checked separately
