#!/bin/bash
# the largest bend again, in the box size the paper uses (10 log-widths)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 BOX_D=10; mkdir -p big
PY=${PY:-python3}
{ for s in $(seq 1 6); do echo walk 0.025 $s; echo arc 0.025 $s; done; } |
xargs -P 7 -L 1 bash -c 'o=big/$0_$1_$2; [ -s $o.json ] || { '"$PY"' stack.py $0 $1 $2 $o.npz > $o.tmp 2>$o.err && mv $o.tmp $o.json; }'
echo "sweep ended, exit $?, $(ls big/*.json | wc -l) of 12 done"
