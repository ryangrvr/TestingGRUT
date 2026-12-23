#!/usr/bin/env bash
# Usage: bash replay.sh scratch. About two hours on four cores. Python 3.13, NumPy 2.3.5, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python growth.py "$1" power
python growth.py "$1" run 32000
python growth.py "$1" run 16000
python growth.py "$1" run small
python growth.py "$1" score
python after.py "$1"          # written after the scored run: why the settling gates failed
