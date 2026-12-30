#!/bin/bash
# GRUT_ON_PAPER must point at .../on_paper of commit 776f8ab3. All but the last part take about a minute each on four cores.
set -e; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; : "${GRUT_ON_PAPER:?}"
C8="(8**.25,)*4"; C16="(16**.25,)*4"; R="(2,)*4"
case "${1:-small}" in
small) python3 sums.py > sums.txt; python3 forced.py > forced.txt; python3 classes.py > classes.txt
  (python3 flux_index.py rows "$R" & python3 flux_index.py chance "$C8" 1 & python3 flux_index.py chance "$C8" 2 & wait) > flux_index.txt
  (python3 three.py 6 -1 & python3 three.py 7 1 & python3 three.py 15 1 & python3 three.py 0 1 & wait) > three.txt
  (python3 refine.py 3 0 & python3 refine.py 3.5 0 & python3 refine.py 4 0 & wait) > refine.txt;;
rough) (python3 rough.py rows "$R" 1 .4645 "(1.,2.,4.,6.)" 0 50 & python3 rough.py rows "$R" 1 .4645 "(2.75,3.,3.75,5.)" 1 50 & python3 rough.py chance "$C8" 1 .4645 "(1.,2.,4.,6.)" 2 50 & python3 rough.py chance "$C16" 5 .4645 "(3.,4.,5.,6.)" 13 50 & wait) > rough.txt;;
clean) python3 clean.py; python3 score_clean.py > score_clean.txt # about a quarter of an hour
  python3 clean.py chance; python3 score_clean.py clean_chance_runs.json > score_clean_chance.txt;; # about seven minutes
esac
