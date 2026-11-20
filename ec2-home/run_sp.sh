#!/bin/bash
while pgrep -f run_cleave.sh > /dev/null; do sleep 60; done   # wait for the cleaves to finish
for n in gb gbH_0; do
  mpirun -np 8 gpaw python gpaw_workflow.py sp $n > sp_$n.out 2>&1
done
