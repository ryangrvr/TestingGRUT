#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
w=${1:-$(mktemp -d)}
mkdir -p "$w"
w=$(cd "$w" && pwd)
bash replay_core.sh "$w"
python circulation.py "$w" "$w"
python cooling.py "$w" "$w"
python chronology.py "$w"
python extension.py "$w"
python drive.py "$w" "$w"
for file in circulation cooling chronology extension drive; do cmp "$file.json" "$w/$file.json"; done
bash replay_band.sh "$w"
