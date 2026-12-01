#!/bin/bash
# Stage 3b: DFPT phonons of bulk solids (waits for stage 3 to finish)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
BIN=/Users/6127qaz/q-e-qe-7.2/bin
ROOT=/Users/6127qaz/q-e-qe-7.2/hf_ale
STATUS=$ROOT/stage3b.status
: > $STATUS
until grep -q ALLDONE $ROOT/stage3.status 2>/dev/null; do sleep 60; done
for s in TiO2_rutile Al2O3_corundum AlF3_alpha; do
  cd $ROOT/phon/$s || exit 1
  echo "START $s $(date '+%F %T')" >> $STATUS
  mpirun -np 6 $BIN/pw.x -in scf.in > scf.out 2>&1 && \
  mpirun -np 6 $BIN/ph.x -in ph.in > ph.out 2>&1 && \
  $BIN/q2r.x < q2r.in > q2r.out 2>&1 && \
  $BIN/matdyn.x < matdyn.in > matdyn.out 2>&1 && [ -s $s.dos ] \
    && echo "DONE  $s $(date '+%F %T')" >> $STATUS || echo "FAIL  $s $(date '+%F %T')" >> $STATUS
done
echo "ALLDONE $(date '+%F %T')" >> $STATUS
