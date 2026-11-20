#!/bin/bash
for n in bulkH_0 gbH_0 gbH_1; do
  mpirun -np 8 gpaw python gpaw_workflow.py relax $n > relax_$n.out 2>&1
done
