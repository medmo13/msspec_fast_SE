#!/bin/bash
# usage: run_all.sh <variant> <planes> <order>   variants: sgl dp dpd dbl
export PATH=/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/fresh/.venv/bin:$PATH
B=/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast; W=$B/review/work/dpdbl
export TMPDIR=$W/tmp OMP_NUM_THREADS=1 MSSPEC_REUSE_PHAGEN=0
v=$1; p=$2; o=$3; out=$W/runs/${v}_p${p}o${o}; mkdir -p $out
case $v in
 sgl) export PYTHONPATH=$B/edgedp_omp/src; unset MSSPEC_EDGEDP;;
 dp)  export PYTHONPATH=$B/edgedp_omp/src; export MSSPEC_EDGEDP=1;;
 dpd) export PYTHONPATH=$W/dpd_tree/src; export MSSPEC_EDGEDP=1;;
 dbl) export PYTHONPATH=$W/dbl_tree/src MSSPEC_DJCACHE=0; unset MSSPEC_EDGEDP;;
esac
cd $out; python $B/review/work/run_cell.py $p $o $out > run.log 2>&1
echo "exit $?" >> run.log
