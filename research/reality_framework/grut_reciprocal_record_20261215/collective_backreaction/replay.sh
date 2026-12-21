#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
w=${1:-$(mktemp -d)}
mkdir -p "$w"
w=$(cd "$w" && pwd)
if [[ $# -ge 2 ]]; then
    v=$(cd "$2" && pwd)
else
    v="$w/parent"
    bash ../impedance_matched_return/replay.sh "$v"
fi
if [[ "$w" == "$v" || "$w" == "$PWD" || -d "$w/return_runs" ]]; then
    echo "Supply a separate empty scratch directory for the collective experiment" >&2
    exit 1
fi
echo "Replay in $w using parent histories in $v"
python chart_inputs.py "$v" "$w"
python cluster.py "$w"
python campaign.py "$w" field
python thermal.py "$v" "$w"
python campaign.py "$w" bank control bath
python refine_cases.py "$w"
python sensitivity.py "$w"
python fine.py "$w"
python distance.py "$w"
python magnet.py "$v" "$w"
python dark.py "$w"
python bath_pulse.py "$w"
python emission.py "$v" "$w"
python maturity.py "$v" "$w"
python capacity.py "$w"
python growth_failure.py "$w"
python analyse.py "$w"
python analyse.py "$w" slots
python distant.py "$w"
python bank_modes.py "$w"
g++ -std=c++17 -O3 -ffp-contract=off gradient.cpp -o "$w/grad"
"$w/grad" "$w/chart6"
python compact.py "$w"
python verify.py "$w"
for file in *.json; do cmp "$file" "$w/$file"; done
python figure.py "$w"
