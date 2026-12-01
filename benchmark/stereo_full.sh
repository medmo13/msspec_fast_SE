#!/bin/bash
# Stereo maps for the paper (agreement only, not timed): full grid NT=46, NP=181, the four cases of the polar-scan
# figure, three methods, one run at a time; vanilla and parallel runs are limited to 1800 s.
# Needs the baseline trees (python baselines/make_trees.py) built like code/src.
B=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); H=$(dirname $B); mkdir -p $H/work/promise/runs
export LMAXT=12 NT=46 NP=181
for c in "Al_fcc 3 1 6" "Ni_fcc 4 1 4" "Fe_bcc 5 3 4" "Al_fcc 5 8 3"; do set -- $c; m=$1; p=$2; ra=$3; o=$4; n=stfull_${m}_p${p}_ra${ra}_o${o}
 OMP_NUM_THREADS=1 MSSPEC_EDGEDP=1 RA=$ra $B/one.sh ${n}_dp1 $B/run_stereo.py $m $p $o promise/runs/${n}_dp1
 OMP_NUM_THREADS=8 TREE=work/trees/parallel/src MSSPEC_PATHFAST=0 TO=1800 RA=$ra $B/one.sh ${n}_par8 $B/run_stereo.py $m $p $o promise/runs/${n}_par8
 OMP_NUM_THREADS=1 TREE=work/trees/vanilla/src TO=1800 RA=$ra $B/one.sh ${n}_van1 $B/run_stereo.py $m $p $o promise/runs/${n}_van1
done
echo STFULLDONE
