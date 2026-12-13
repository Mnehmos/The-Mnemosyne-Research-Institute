#!/bin/bash
set -u; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for args in \
'fl256 flrw --R 2.4 --n 256 --t .43' 'fl512 flrw --R 2.4 --n 512 --t .43' 'fl1024 flrw --R 2.4 --n 1024 --t .43' \
'clate512 warm --n 512 --t 1.08 --late .75 --tag control' \
'clate1024 warm --n 1024 --t 1.08 --late .75 --tag control' \
'pHmid1024 warm --n 1024 --A .18 --L 1.42 --t .75 --late .67'; do
 set -- $args;python pg.py "$@" > "log_$1.txt" 2>&1 &
done
wait
for args in \
'dcross1024 dust --outer exact --n 1024 --late .82' 'dcross2048 dust --outer exact --n 2048 --late .82' \
'pcross1024 warm --n 1024 --t .65 --late .56 --late-r .62' \
'pcross2048 warm --n 2048 --t .65 --late .56 --late-r .62'; do
 set -- $args;python pg.py "$@" > "log_$1.txt" 2>&1 &
done;wait
