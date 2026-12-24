#!/usr/bin/env bash
# Usage: bash replay.sh scratch [scratch of the four-dimensions charter] [scratch of the price-range charter]. About an hour and a half on four cores.
# The two other folders are the raw runs of those charters, for the last reading in after.py. Without them that reading is left out. Python 3.13, NumPy 2.3.5, SciPy, g++ 13.3.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python shortcuts.py "$1" power
python shortcuts.py "$1" trial
python shortcuts.py "$1" run
python shortcuts.py "$1" typical
python shortcuts.py "$1" score
python after.py "$@"
