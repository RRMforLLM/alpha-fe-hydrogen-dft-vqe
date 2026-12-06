#!/bin/bash
export OMP_NUM_THREADS=1 PYTHONFAULTHANDLER=1
PY=~/miniconda/envs/q-chem/bin/python
cd ~/quantum
xargs -P ${NPAR:-10} -L 1 sh -c 'echo "$(date +%T) start $*"; '"$PY"' scf_sweep.py "$@" > "$(echo $* | tr " " _).out" 2>&1; echo "$(date +%T) done $* rc=$?"' _ < "$1"
echo ALLDONE $?
