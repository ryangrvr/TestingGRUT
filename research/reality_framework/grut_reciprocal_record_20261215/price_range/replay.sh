#!/usr/bin/env bash
# Usage: bash replay.sh scratch. About five and a half hours on four cores. Python 3.13, NumPy 2.3.5, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python prices.py "$1" power
python prices.py "$1" start
python prices.py "$1" run a
python prices.py "$1" run b
python prices.py "$1" run c
python prices.py "$1" score
python after.py "$1"
