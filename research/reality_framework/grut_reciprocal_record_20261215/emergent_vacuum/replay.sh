#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
folder=${1:-$(mktemp -d)}
mkdir -p "$folder"
root="$(cd "$folder" && pwd)"
w="$root/vac"
old=../micro_to_mobile_continuum
python "$old/rebuild.py" "$w"
python "$old/holdout.py" "$root/held"
check() {
    cmp "$1.json" "$w/$1.json"
    printf 'Identical %s\n' "$1"
}
python support.py "$w"; check supports
for name in scan fronts soft pressure predict magnetic controls; do
    python "$name.py" "$w"
    if test "$name" = predict; then check forecast; else check "$name"; fi
done
python transfer.py "$w" "$root/held"; check transfer
python examine.py "$w" "$root/held"; check defects
python ballot.py "$w"; check ballot
python local.py "$w"; check local
bash more.sh "$w"
