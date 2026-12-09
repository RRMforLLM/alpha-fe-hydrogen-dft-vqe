#!/bin/bash
# re-run the two dipole single points after the main queue (PID 33618) exits
cd /home/ubuntu; source ~/miniconda/etc/profile.d/conda.sh && conda activate q-chem
while kill -0 33618 2>/dev/null; do sleep 60; done
run() {
  if [ "$1" = zpe ]; then K="zpe_$2"; else K="$3"; fi
  echo "$(date -u +%F_%T) start $K"
  mpirun -np 8 gpaw python conv.py "$@" >> conv_run.log 2>&1
  if grep -q "\"$K\"" results_conv.json 2>/dev/null; then echo "$(date -u +%F_%T) OK $K"; else echo "$(date -u +%F_%T) MISSING $K"; fi
}
export OMP_NUM_THREADS=1 PYTHONFAULTHANDLER=1
run sp gbH_0_cr_relaxed.xyz dip_gbH_0_cr slab dipole
run sp gb_cr_relaxed.xyz    dip_gb_cr    slab dipole
echo "$(date -u +%F_%T) ALLDONE2"
