#!/bin/bash
export OMP_NUM_THREADS=1
cd ~
for n in gb gbH_0; do
  python -c "import json,sys; sys.exit(0 if '${n}_cleaved_relaxed' in json.load(open('results.json')) else 1)" && continue
  mpirun -np 8 gpaw python gpaw_workflow.py relaxcleaved $n > cr_$n.out 2>&1
done
