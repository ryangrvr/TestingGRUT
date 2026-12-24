#!/usr/bin/env bash
# Usage: bash replay.sh scratch. About four hours on four cores, the second half for the checks made after the score. Python 3.13, NumPy 2.3.5, SciPy, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python size.py "$1" power
python size.py "$1" run
python size.py "$1" score
python after.py "$1" run
python after.py "$1" far
python after.py "$1" last
python after.py "$1" read
