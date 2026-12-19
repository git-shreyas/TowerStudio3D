#!/bin/sh
# Paper 1, v4: operator-guided reduction. Exports the condensed operator of the study tower and of the
# IS 802-sized tower (Octave), then solves it and trains the closure (Python 3 with numpy and scipy).
# All outputs go to out/. About 15 min for the exports and 10 min for the Python part (400 fragility samples).
cd "$(dirname "$0")/out"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
OCT=${OCTAVE:-octave-cli}; PY=${PYTHON:-python3}; V=..
TOWER=1 $OCT -q $V/export_op.m > export_t1.log 2>&1
for e in 0.5 1.0; do CLRS=2 ETA=$e TAG=_eta$e MODES=both TOWER=1 $OCT -q $V/export_op.m > export_eta$e.log 2>&1; done
CLRS="0 1 2 3 4" TOWER=2 $OCT -q $V/export_op.m > export_t2.log 2>&1
BARS="[48 15 14 10 11]" TOWER=2 CLRS=2 $OCT -q $V/export_bars.m > export_bars.log 2>&1
"$PY" -I $V/run_check.py > run_check.txt
"$PY" -I $V/run_nw.py > run_nw.txt
"$PY" -I $V/table_op.py > table_op.txt
"$PY" -I $V/closure.py > closure.txt
"$PY" -I $V/sized_test.py > sized_test.txt
"$PY" -I $V/bolts_sized.py > bolts_sized.txt
"$PY" -I $V/fragility.py 400 > fragility.txt
# revision (19 Dec 2026): all-member force functionals, code resistances, checks asked for in review
for t in 1 2; do TOWER=$t CLRS=2 MODES="both one" $OCT -q $V/export_all.m > export_all_t$t.log 2>&1; done
$OCT -q $V/pc_en.m > pc_en.log 2>&1
"$PY" -I $V/code_predict.py > code_predict.txt
"$PY" -I $V/fe_vs_code.py > fe_vs_code.txt
"$PY" -I $V/sized_split.py > sized_split.txt
"$PY" -I $V/revision_checks.py closure > closure_rev.txt
"$PY" -I $V/revision_checks.py reversal > reversal.txt
"$PY" -I $V/revision_checks.py scatter 400 > scatter.txt
