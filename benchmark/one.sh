#!/bin/bash
# promise/one.sh <name> <script and args...>  : end-to-end run, RAM capped 18G, 600 s timeout, /usr/bin/time -v
R=/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast; W=$R/review/work
n=$1; shift
export PATH=$R/fresh/.venv/bin:$PATH TMPDIR=$W/promise/tmp/$n MSSPEC_REUSE_PHAGEN=0 OPENBLAS_NUM_THREADS=${OMP_NUM_THREADS:-1} PYTHONPATH=$R/${TREE:-edgedp_omp/src}
mkdir -p $TMPDIR; cd $W
systemd-run --user --scope -q -p MemoryMax=18G -p MemorySwapMax=0 /usr/bin/time -v timeout ${TO:-600} python "$@" > promise/runs/$n.log 2>&1; echo "$n rc=$?"; rm -rf $TMPDIR
