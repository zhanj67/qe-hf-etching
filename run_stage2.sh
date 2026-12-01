#!/bin/bash
# Stage 2: molecular vibrations (finite differences)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd /Users/6127qaz/q-e-qe-7.2/hf_ale
echo "START vib $(date '+%F %T')" > stage2.status
if ../sinx-env/bin/python -I vib_mols.py > vib.log 2>&1; then echo "DONE vib $(date '+%F %T')" >> stage2.status; else echo "FAIL vib $(date '+%F %T')" >> stage2.status; fi
echo "ALLDONE $(date '+%F %T')" >> stage2.status
