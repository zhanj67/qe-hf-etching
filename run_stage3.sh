#!/bin/bash
# Stage 3: TiOF2, TiF3, O2 (relax + vibrations) and TiO2(110) slabs (SL1-SL3)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PW=/Users/6127qaz/q-e-qe-7.2/bin/pw.x
ROOT=/Users/6127qaz/q-e-qe-7.2/hf_ale
STATUS=$ROOT/stage3.status
: > $STATUS
run() { # dir name
  cd $ROOT/$1 || exit 1
  echo "START $1/$2 $(date '+%F %T')" >> $STATUS
  mpirun -np 6 $PW -in $2.in > $2.out 2>&1
  rc=$?
  if grep -q "JOB DONE" $2.out && ! grep -qE "Error|convergence NOT achieved" $2.out && grep -q "^!" $2.out; then
     conv=$(grep -qE "bfgs converged|End final coordinates" $2.out && echo converged || echo NOT-converged)
     echo "DONE  $1/$2 rc=$rc $conv E=$(grep '^!' $2.out | tail -1 | awk '{print $5}') Ry $(date '+%F %T')" >> $STATUS
  else
     echo "FAIL  $1/$2 rc=$rc $(date '+%F %T')" >> $STATUS
  fi
}
for m in TiOF2 TiF3 O2; do run mol $m; done
cd $ROOT; echo "START vib TiOF2 TiF3 O2 $(date '+%F %T')" >> $STATUS
if ../sinx-env/bin/python -I vib_mols.py TiOF2 TiF3 O2 > vib3.log 2>&1; then echo "DONE  vib3 $(date '+%F %T')" >> $STATUS; else echo "FAIL  vib3 $(date '+%F %T')" >> $STATUS; fi
for s in clean_scf clean SL1 SL2 SL3; do run slab $s; done
echo "ALLDONE $(date '+%F %T')" >> $STATUS
