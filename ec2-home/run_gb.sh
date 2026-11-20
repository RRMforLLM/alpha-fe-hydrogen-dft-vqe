#!/bin/bash
export OMP_NUM_THREADS=1
export PYTHONFAULTHANDLER=1
cd ~
mpirun -np 8 gpaw python gpaw_workflow.py relaxcleaved gb > cr_gb_run.out 2>&1
echo "$(date +%T) exit code $?" >> run_gb.log
