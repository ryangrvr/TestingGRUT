#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
w=$(mktemp -d "${TMPDIR:-/tmp}/grut-repair.XXXXXXXX")
printf 'Replay directory %s\n' "$w"
python ../emergent_vacuum/depth.py "$w" build
python ledger.py "$w/scaling" "$w"
python heating.py "$w"
python flux.py "$w"
python stored.py "$w/scaling" "$w"
for job in cold window controls; do python "$job.py" "$w/scaling" "$w"; done
for job in fresh symmetry probes returns; do python "$job.py" "$w"; done
python verify.py "$w"
python figure.py "$w"
for file in ledger.json heating.json flux.json stored.json cold.json window.json controls.json symmetry.json probes.json returns.json result.png; do
    cmp "$file" "$w/$file"
    printf 'Identical %s\n' "$file"
done
