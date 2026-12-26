#!/bin/bash
# Started 26 Dec 2026, 8:25 AM. Waits for the side-5 runs in /tmp/tae, then says whether a bigger grid shows anything new.
cd /tmp/tae; OUT=~/rebuilt/2612.12915-taeuber-arp/runs/bigger-grid.txt
while kill -0 $1 2>/dev/null || kill -0 $2 2>/dev/null || kill -0 $3 2>/dev/null; do sleep 20; done
{ date; echo "6 pieces, sides 3 to 4, 4 to 5:"; python3 -W ignore setcmp2.py f36.txt f46.txt; python3 -W ignore setcmp2.py f46.txt w56.txt
echo "7 pieces, sides 3 to 4, 4 to 5:"; python3 -W ignore setcmp2.py f37.txt f47.txt; grep COMPLETE w57.out || echo "side 5 DID NOT FINISH"; python3 -W ignore setcmp2.py f47.txt w57.txt
echo "8 pieces, sides 3 to 4, and side 4 to a random 1,500 of side 5's 116,912 parts:"; grep COMPLETE f48.out || echo "side 4 DID NOT FINISH"; python3 -W ignore setcmp2.py f38.txt f48.txt; grep COMPLETE s58.out || echo "the side 5 sample was cut off by its time limit"; python3 -W ignore setcmp2.py f48.txt s58.txt
grep -h PERFECT f48.out s58.out w57.out || echo "no PERFECT anywhere"; echo FINISHED; date; } > $OUT.new 2>&1; mv $OUT.new $OUT; cp w57.out ~/rebuilt/2612.12915-taeuber-arp/runs/wide_n5_r7.log; cp s58.out ~/rebuilt/2612.12915-taeuber-arp/runs/wide_n5_r8_sample.log
