#!/bin/bash
# every condition, one line of JSON each; safe to run again (finished ones are skipped)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 BOX_D=6; mkdir -p runs
PY=${PY:-python3}
{ for s in $(seq 1 12); do echo straight 0 $s; for e in 0.0002 0.001 0.004 0.01 0.025; do echo walk $e $s; echo arc $e $s; done; done; } |
xargs -P 7 -L 1 bash -c 'o=runs/$0_$1_$2; [ -s $o.json ] || { '"$PY"' stack.py $0 $1 $2 $o.npz > $o.tmp 2>$o.err && mv $o.tmp $o.json; }'
echo "sweep ended, exit $?, $(ls runs/*.json | wc -l) of 132 done"
