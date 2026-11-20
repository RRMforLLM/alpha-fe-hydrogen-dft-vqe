#!/bin/bash
for n in gb gbH_0; do
  mpirun -np 8 gpaw python gpaw_workflow.py relaxcleaved $n > cr_$n.out 2>&1
done
