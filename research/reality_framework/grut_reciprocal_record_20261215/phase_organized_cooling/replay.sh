#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [[ $# != 1 && $# != 3 ]]; then
    echo "Usage: bash replay.sh scratch [collective-scratch impedance-scratch]" >&2
    exit 2
fi
mkdir -p "$1"
w=$(cd "$1" && pwd)
if [[ -n $(find "$w" -mindepth 1 -maxdepth 1 -print -quit) ]]; then
    echo "Use an empty scratch directory" >&2
    exit 2
fi
if [[ $# == 1 ]]; then
    p="$w/previous"
    bash ../collective_backreaction/replay.sh "$p"
    v="$p/parent"
else
    p=$(cd "$2" && pwd)
    v=$(cd "$3" && pwd)
fi
cmp "$p/growth_failure.json" ../collective_backreaction/growth_failure.json
python cut.py "$w"
python comparator.py "$w"
python line.py "$w"
python doublet.py "$w"
python boundary.py "$w"
python crossing.py "$w"
python spectrum.py "$v" "$w"
python setup_chart.py "$p" "$w"
python ensemble.py "$w"
python even_runs.py "$w"
python split_runs.py "$w" build
python split_runs.py "$w" windows
for j in 48 96; do python split_runs.py "$w" long "$j"; done
python overlap.py "$p" "$w"
python active.py "$w"
python refine.py "$w"
python gauge.py "$p" "$w"
python score.py "$w"
python verify.py "$w"
python figure.py "$w"
for f in *.json; do
    if ! cmp "$w/$f" "$f"; then
        echo "Machine or replay differs for $f. Inspect before using this reproduction." >&2
        exit 1
    fi
done
