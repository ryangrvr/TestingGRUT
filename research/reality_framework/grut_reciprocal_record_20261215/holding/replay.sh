#!/usr/bin/env bash
# Usage: bash replay.sh scratch. About three and a half hours on four cores. Python 3.13, NumPy 2.3.5, SciPy, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python hold.py "$1" power
python hold.py "$1" trial
python hold.py "$1" start
python hold.py "$1" run
python hold.py "$1" typical
python hold.py "$1" score
python after.py "$1" run
python after.py "$1" read
