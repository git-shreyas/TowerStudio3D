#!/bin/sh
# Analyses with the bolted brace ends released in rotation (Section 5.10). Run from paper1/v5:
#   OCT=octave-cli sh run_v5.sh      (each case 13 to 80 min; case 54 is run without the dynamic check)
OCT=${OCT:-octave-cli}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for c in 51 52 53 55 56; do CASE=$c $OCT -q p1v5_case.m > out/case$c.log 2>&1 & done
CASE=54 NODYN=1 $OCT -q p1v5_case.m > out/case54.log 2>&1 &
wait
$OCT -q endrot_check.m > out/endrot_check.txt 2>&1
$OCT -q pinned_post.m > out/pinned_post.txt 2>&1
