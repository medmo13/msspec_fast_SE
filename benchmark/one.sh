#!/bin/bash
# benchmark/one.sh <name> <script and args...> : one end-to-end run, wall clock and peak memory from /usr/bin/time -v.
# Environment: TREE (source tree relative to the repository, default code/src; the baselines are in work/trees/*/src,
# see baselines/make_trees.py), TO (time limit in s, default 600). Memory is capped at 18 GB when systemd-run exists.
# Needs the python of the environment in which the module was built (on PATH). Logs go to work/promise/runs.
H=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); W=$H/work
n=$1; shift
mkdir -p $W/promise/runs $W/promise/tmp/$n
export TMPDIR=$W/promise/tmp/$n MSSPEC_REUSE_PHAGEN=0 OPENBLAS_NUM_THREADS=${OMP_NUM_THREADS:-1} PYTHONPATH=$H/${TREE:-code/src}
ulimit -s unlimited; export OMP_STACKSIZE=${OMP_STACKSIZE:-512M}
cd $W
CAP=""; command -v systemd-run >/dev/null && CAP="systemd-run --user --scope -q -p MemoryMax=18G -p MemorySwapMax=0"
$CAP /usr/bin/time -v timeout ${TO:-600} python "$@" > promise/runs/$n.log 2>&1; rc=$?; echo "$n rc=$rc"; rm -rf $TMPDIR; exit $rc
