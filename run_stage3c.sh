#!/bin/bash
# Stage 3c: rerun SL3 slab (namelist fix) after the phonons finish
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ROOT=/Users/6127qaz/q-e-qe-7.2/hf_ale; STATUS=$ROOT/stage3c.status; : > $STATUS
until grep -q ALLDONE $ROOT/stage3b.status; do sleep 60; done
cd $ROOT/slab; echo "START slab/SL3 $(date '+%F %T')" >> $STATUS
mpirun -np 6 /Users/6127qaz/q-e-qe-7.2/bin/pw.x -in SL3.in > SL3.out 2>&1
if grep -q "JOB DONE" SL3.out && grep -q "^!" SL3.out; then echo "DONE  slab/SL3 $(grep -E 'bfgs converged|End final' -c SL3.out) E=$(grep '^!' SL3.out | tail -1 | awk '{print $5}') $(date '+%F %T')" >> $STATUS; else echo "FAIL  slab/SL3 $(date '+%F %T')" >> $STATUS; fi
echo "ALLDONE $(date '+%F %T')" >> $STATUS
