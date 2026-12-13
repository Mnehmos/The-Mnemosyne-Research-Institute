#!/bin/bash
set -u; cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for args in \
'f256 flrw --n 256 --R 2. --t .43' 'f512 flrw --n 512 --R 2. --t .43' 'f1024 flrw --n 1024 --R 2. --t .43' \
'fwide flrw --n 1280 --R 2.5 --t .43' 'heatdenseR dense --heat .02 --n 1024 --t .12' 'heatdenseG dense --heat .02 --n 1024 --t .12 --gravity gr' \
'near1024 near --heat .005 --n 1024 --t .36 --rayL .85 --rayR 2.2' \
'nearG1024 near --heat .005 --n 1024 --t .36 --rayL .85 --rayR 2.2 --gravity gr' \
'near512 near --heat .005 --n 512 --t .36 --rayL .85 --rayR 2.2' \
's4096 strong --n 4096 --t 1.55 --ra .55 --save' 'cross4096 strong --n 4096 --t 1.55 --ra .84 --rayL 1.22 --rayR 2.21' \
'bdense512 broad --heat .004 --n 512 --t 1.12 --ra .64'; do
 set -- $args; python scalar.py "$@" >"log_$1.txt" 2>&1 &
done; wait
