#!/bin/sh
# Runs the 29 collapse cases of paper 1 with GNU Octave, JOBS at a time (default 4).
# OCTAVE sets the Octave command (default octave-cli). Results go to out/caseNN.mat and out/caseNN.txt.
cd "$(dirname "$0")" || exit 1
OCTAVE=${OCTAVE:-octave-cli}
JOBS=${JOBS:-4}
export OCTAVE OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OUTDIR=out
mkdir -p out
seq 1 29 | xargs -P "$JOBS" -I{} sh -c 'CASE={} "$OCTAVE" -q p1_case.m > out/log{}.txt 2>&1; echo "case {} exit $?"'
