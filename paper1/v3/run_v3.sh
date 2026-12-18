#!/bin/sh
# Paper 1, v3 (closed-form model): IS 802 sizing, linear analyses of both towers, post-peak mechanism of the saved
# runs and the closed-form model with its two tables. About 1 min. The finite-element case 35 (dynamic-check
# robustness, about 1 to 2 h) is run separately: CASE=35 octave-cli p1v3_case.m
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
OCT=${OCTAVE:-octave-cli}; PY=${PYTHON:-python3}; mkdir -p out tables
$OCT -q p1v3_size.m > out/size.log 2>&1
$OCT -q p1v3_lin.m > out/lin.log 2>&1
$OCT -q p1v3_postpeak.m > out/postpeak.log 2>&1
"$PY" -I p1v3_model.py > /dev/null
