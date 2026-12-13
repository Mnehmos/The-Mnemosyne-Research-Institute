#!/bin/bash
set -u; cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for args in \
'b256 broad --n 256 --ra .64' 'b512 broad --n 512 --ra .64' 'b1024 broad --n 1024 --ra .64' \
'bg1024 broad --n 1024 --ra .64 --gravity gr' 'bwide broad --n 1280 --R 7. --ra .64' \
'bdt broad --n 512 --ra .64 --cfl .12' 'bc1024 broad --n 1024 --t 1.24 --tag control --ra .95' \
'bcg1024 broad --n 1024 --t 1.24 --tag control --ra .95 --gravity gr' \
'f256 flrw --n 256 --R 2. --t .43' 'f512 flrw --n 512 --R 2. --t .43' \
'f1024 flrw --n 1024 --R 2. --t .43' 'fg512 flrw --n 512 --R 2. --t .43 --gravity gr' \
'deep512 deep --n 512 --t .58' 'deepG512 deep --n 512 --t .58 --gravity gr' \
'dense512 dense --n 512 --t .46' 'denseG512 dense --n 512 --t .46 --gravity gr' \
's512 strong --n 512 --t 1.55 --ra .55 --save' 's1024 strong --n 1024 --t 1.55 --ra .55 --save' \
's2048 strong --n 2048 --t 1.55 --ra .55 --save' 'sg2048 strong --n 2048 --t 1.55 --ra .55 --save --gravity gr' \
'sp1024 strong --n 1024 --t 1.55 --ra .55 --save --energy split' \
'wide2048 strong --n 2560 --R 7. --t 1.55 --ra .55' \
'cross2048 strong --n 2048 --t 1.55 --ra .84 --rayL 1.22 --rayR 2.21 --save' \
'crossG2048 strong --n 2048 --t 1.55 --ra .84 --rayL 1.22 --rayR 2.21 --gravity gr --save'; do
  set -- $args; python scalar.py "$@" > "log_$1.txt" 2>&1 &
done
wait
