#!/usr/bin/env bash
# Usage: bash replay.sh scratch. About an hour and a quarter on four cores. Python 3.13, NumPy 2.3.5, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python once.py "$1" run
python once.py "$1" score
python after.py "$1/after"          # written after the first freeze: the derivation checked on raw worlds
python second/twice.py "$1/second" run
python second/twice.py "$1/second" score
python second/longer.py "$1/second" run      # written after the second scored run: why gates 5 to 7 failed
python second/longer.py "$1/second" read
