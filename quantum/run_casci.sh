#!/bin/bash
# Step 2 on the lowest-spin-energy ROKS checkpoint of each cluster (+ GB+H 2S=17 for degeneracy check)
export OMP_NUM_THREADS=4 PYTHONFAULTHANDLER=1
PY=~/miniconda/envs/q-chem/bin/python
cd ~/quantum
for c in gb_R2_H_roks_newton_2S19 gb_R2_noH_roks_newton_2S18 bulk_R2_H_roks_newton_2S15 bulk_R2_noH_roks_newton_2S16 gb_R2_H_roks_newton_2S17; do
  ( $PY avas_casci.py $c.chk --fcidump ham_$c.npz > casci_$c.out 2>&1; echo "$(date +%T) $c rc=$?" ) &
done
wait; echo ALLDONE
