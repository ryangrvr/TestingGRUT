#!/usr/bin/env bash
# Usage: bash replay.sh collective-scratch phase-scratch empty-scratch
# collective-scratch holds chart162..chart169 and slotslive{162..169}_256.log from collective_backreaction.
# phase-scratch holds chart 169 in core/ and chart 162 in second/core/, from phase_organized_cooling/setup_chart.py.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
c=$(cd "$1" && pwd);p=$(cd "$2" && pwd);mkdir -p "$3";w=$(cd "$3" && pwd)
# pulse.py looks for the collective histories beside the phase directory.
[[ $(readlink -f "$(dirname "$p")/collect") == "$(readlink -f "$c")" ]] || { echo "Link $c as $(dirname "$p")/collect" >&2;exit 2; }
python spin.py "$w"
python transfer.py "$c" "$w" forecast
cmp "$w/forecast.json" forecast.json
python thermal.py "$p" "$w"
python extra.py "$p" "$w" blank
python pulse.py "$p" "$w"
# pulse.py defines the stretched reference but its main block never calls it.
python -c "import sys;from pulse import *;target(*args())" "$p" "$w"
python quantum.py "$p" "$w"
python extra.py "$p" "$w" stretched
python clock.py "$p" "$w"
python delay.py "$p" "$w"
python timing_open.py "$w"
python transfer.py "$c" "$w" test
python transit.py "$p" "$w"
python dispersion.py "$w"
python score.py "$p" "$w"
python check_contacts.py "$w" 100000
python baseline.py "$w"
python verify.py "$w"
for f in scores transfer delay dispersion check_contacts baseline;do
    cmp "$w/$f.json" "$f.json" || { echo "Machine or replay differs for $f.json. Inspect before use." >&2;exit 1; }
done
