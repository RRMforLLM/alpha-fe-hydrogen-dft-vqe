#!/bin/bash
export OMP_NUM_THREADS=4 PYTHONFAULTHANDLER=1
PY=~/miniconda/envs/q-chem/bin/python
cd ~/quantum
for c in gb_R3_H_roks_newton_2S19 gb_R3_H_roks_newton_2S21 gb_R3_H_roks_newton_2S23 gb_R3_H_roks_newton_2S25 bulk_R3_H_roks_newton_2S23 bulk_R3_H_roks_newton_2S25 bulk_R3_H_roks_newton_2S27 bulk_R3_H_roks_newton_2S29; do
 for g in "1 1" "1 4" "2 2" "2 5" "3 8"; do set -- $g
  echo "$(date +%T) $c $1 $2"
  $PY avas_casci.py $c.chk --nocc $1 --nvir $2 --labels "0 H" --proj self > casci_${c}_$1_$2.out 2>&1 || echo "  FAIL rc=$?"
 done
done
echo ALLDONE
