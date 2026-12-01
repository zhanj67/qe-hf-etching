#!/bin/bash
# Stage 1: relax bulk solids (vc-relax) and gas molecules
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PW=/Users/6127qaz/q-e-qe-7.2/bin/pw.x
ROOT=/Users/6127qaz/q-e-qe-7.2/hf_ale
STATUS=$ROOT/stage1.status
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
for m in HF H2O AlF3 TiF4; do run mol $m; done
for b in TiO2_rutile Al2O3_corundum AlF3_alpha; do run bulk $b; done
echo "ALLDONE $(date '+%F %T')" >> $STATUS
