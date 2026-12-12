#!/bin/bash
# Step 6.6 queue: 2x1 cell (sequential, 8 MPI ranks). Idempotent (skips keys already in results_wide.json).
export OMP_NUM_THREADS=1 PYTHONFAULTHANDLER=1
source ~/miniconda/etc/profile.d/conda.sh && conda activate q-chem
cd ~
run() {
  K="w_$2"; case "$1 $*" in *" slab"*) [ "$1" = sp ] && [[ "$2" != *cr* ]] && K="w_$2_k1";; esac
  echo "$(date -u +%F_%T) start $K"
  mpirun -np 8 gpaw python wide.py "$@" >> wide_run.log 2>&1
  if grep -q "\"$K\"" results_wide.json 2>/dev/null; then echo "$(date -u +%F_%T) OK $K"; else echo "$(date -u +%F_%T) MISSING $K"; fi
}
# segregation at half coverage first
run sp bulk
run sp gb
run relax bulkH
run relax gbH
# then W_sep / Rice-Wang
run sp gb slab
run sp gb_cr slab
run sp gbH slab relaxed
run relaxcr gbH_cr
echo "$(date -u +%F_%T) ALLDONE"
