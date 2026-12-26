#!/bin/bash
# nine pieces for ten minutes (positive control: perfect hexagons exist there), then every eight-piece layout of hex(4)
cd "$(dirname "$0")"
while pgrep -x fast >/dev/null; do sleep 3; done
timeout 600 ./fast 4 9 5 1 27 > runs/fast_n4_r9_sample.log 2>&1
./fast 4 8 5 2 27 > runs/fast_n4_r8.log 2>&1
echo "exit $?" >> runs/fast_n4_r8.log
