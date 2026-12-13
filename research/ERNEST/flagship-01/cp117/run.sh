#!/bin/bash
set -u; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
cc -O3 -fPIC -shared metric.c -o metric.so
for args in \
'd256 dust --outer exact --n 256' 'd512 dust --outer exact --n 512' 'd1024 dust --outer exact --n 1024' \
'd2048 dust --outer exact --n 2048' 'dwide dust --outer exact --n 1280 --R 7' 'ddt dust --outer exact --n 512 --cfl .11' \
't256 tov --outer exact --R 2 --n 256 --t .18' 't512 tov --outer exact --R 2 --n 512 --t .18' 't1024 tov --outer exact --R 2 --n 1024 --t .18' \
'p256 warm --n 256 --t .65 --late .62' 'p512 warm --n 512 --t .65 --late .62' 'p1024 warm --n 1024 --t .65 --late .62' \
'p2048 warm --n 2048 --t .65 --late .62' 'pwide warm --n 1280 --R 7 --t .65 --late .62' \
'pdt warm --n 512 --t .65 --late .62 --cfl .11' 'pcontre warm --n 1024 --t .65 --tag control --late .64' \
'plainGR warm --n 512 --t .86 --late .62' 'dHlow dust --n 1024 --outer exact --A .16 --L 1.40 --t .97' \
'pHlow warm --n 1024 --A .16 --L 1.40 --t .83 --late .74'; do
 set -- $args;python pg.py "$@" > "log_$1.txt" 2>&1 &
done
wait
