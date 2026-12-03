#!/bin/bash
# Physics case: Cu fcc (001) hemispherical clusters, emitter in the third plane, Cu 2p, polar scan phi=0, lmax 12.
# Full inversion (exact reference) and the edge-recursion series against scattering order and Rehr-Albers truncation order.
# One run at a time. Output: work/promise/runs/phys_*/ (inv.npz, conv.npz) and logs. Resumable (skips finished folders).
P=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); B=$(dirname $P); H=$(dirname $B); mkdir -p $H/work/promise/runs
export LMAXT=12 OMP_NUM_THREADS=8
run() { n=$1; shift; [ -f $H/work/promise/runs/$n/done ] && return; "$@" && touch $H/work/promise/runs/$n/done; }
for ke in 297 120; do
  for pl in 4 5; do
    n=phys_inv_p${pl}_e${ke}; KE=$ke TREE=work/trees/vanilla/src TO=3600 run $n $B/one.sh $n $P/run_inv.py $pl promise/runs/$n
    n=phys_conv_p${pl}_e${ke}; KE=$ke MSSPEC_EDGEDP=1 TO=7200 run $n $B/one.sh $n $P/run_conv.py $pl 1,2,3,4,6,8 1,2,3,4,5,6,8,10 promise/runs/$n
  done
  n=phys_conv_p6_e${ke}; KE=$ke MSSPEC_EDGEDP=1 TO=7200 run $n $B/one.sh $n $P/run_conv.py 6 1,2,3 1,2,3,4,6,8 promise/runs/$n
done
echo PHYSDONE
