#!/bin/bash
# Step 6 queue (sequential, 8 MPI ranks). Each task is idempotent (skips if key exists).
export OMP_NUM_THREADS=1 PYTHONFAULTHANDLER=1
source ~/miniconda/etc/profile.d/conda.sh && conda activate q-chem
cd ~
run() {
  if [ "$1" = zpe ]; then K="zpe_$2"; else K="$3"; fi
  echo "$(date -u +%F_%T) start $K"
  mpirun -np 8 gpaw python conv.py "$@" >> conv_run.log 2>&1
  if grep -q "\"$K\"" results_conv.json 2>/dev/null; then echo "$(date -u +%F_%T) OK $K"; else echo "$(date -u +%F_%T) MISSING $K"; fi
}
# 1. dipole correction on the cleaved slabs
run sp gbH_0_cr_relaxed.xyz dip_gbH_0_cr slab dipole
run sp gb_cr_relaxed.xyz    dip_gb_cr    slab dipole
# 2. H zero-point energies (bulk, GB, free surface)
run zpe bulkH_0
run zpe gbH_0
run zpe gbH_0_cr
# 3. cutoff 600 eV, then 4. k-mesh KD=35, on every geometry that enters dE_seg, W_sep, Rice-Wang
for set in "e600 ecut=600" "k35 kd=35"; do
  t=${set%% *}; opt=${set#* }
  run sp bulk_relaxed.xyz     ${t}_bulk     $opt
  run sp gb_relaxed.xyz       ${t}_gb       $opt
  run sp bulkH_0_relaxed.xyz  ${t}_bulkH_0  $opt
  run sp gbH_0_relaxed.xyz    ${t}_gbH_0    $opt
  run sp gb_relaxed.xyz       ${t}_gb_k1    $opt slab
  run sp gbH_0_relaxed.xyz    ${t}_gbH_0_k1 $opt slab
  run sp gb_cr_relaxed.xyz    ${t}_gb_cr    $opt slab
  run sp gbH_0_cr_relaxed.xyz ${t}_gbH_0_cr $opt slab
done
echo "$(date -u +%F_%T) ALLDONE"
