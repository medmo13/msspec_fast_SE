#!/bin/bash
# Stereo maps for the paper (agreement only, not timed for the paper): full grid NT=46, NP=181,
# the four cases of fig_theta, three methods, one run at a time. Vanilla time limit 1800 s.
W=/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work; cd $W
export LMAXT=12 NT=46 NP=181
for c in "Al_fcc 3 1 6" "Ni_fcc 4 1 4" "Fe_bcc 5 3 4" "Al_fcc 5 8 3"; do set -- $c; m=$1; p=$2; ra=$3; o=$4; n=stfull_${m}_p${p}_ra${ra}_o${o}
 OMP_NUM_THREADS=1 MSSPEC_EDGEDP=1 RA=$ra promise/one.sh ${n}_dp1 promise/run_stereo.py $m $p $o promise/runs/${n}_dp1
 OMP_NUM_THREADS=8 TREE=pathfast_omp/src MSSPEC_PATHFAST=0 TO=1800 RA=$ra promise/one.sh ${n}_par8 promise/run_stereo.py $m $p $o promise/runs/${n}_par8
 OMP_NUM_THREADS=1 TREE=original/msspec_python3/src TO=1800 RA=$ra promise/one.sh ${n}_van1 promise/run_stereo.py $m $p $o promise/runs/${n}_van1
done
echo STFULLDONE
