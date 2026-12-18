#!/bin/bash
# Paper 1, version 2 (Results in Engineering revision): numbers, tables and figures added in v1.1.0.
# Needs the saved collapse runs of ../out (run ../run_all.sh first to recompute them). GNU Octave and Python 3
# with numpy, scipy and matplotlib. Runs the 17 gravity states 4 at a time (about 3 min on 4 cores).
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
OCT=${OCTAVE:-octave-cli}
PY=${PYTHON:-python3}
mkdir -p out tables figures
$OCT -q p1v2_post.m > out/post.log 2>&1
$OCT -q p1v2_bar_fine.m > out/barfine.log 2>&1
$OCT -q p1v2_is802.m 2>&1 | grep -v -e "^warning" -e "at line" -e "^ *$" > out/is802.txt
echo 1 5 6 7 8 9 10 11 13 14 19 20 21 22 23 24 25 | tr ' ' '\n' | xargs -P 4 -I{} sh -c "CASE={} $OCT -q p1v2_grav.m > out/grav{}.log 2>&1"
"$PY" -I p1v2_tables.py
"$PY" -I fig_p1v2.py
