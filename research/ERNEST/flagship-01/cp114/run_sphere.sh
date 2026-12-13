#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for args in 'a256 already --n 256 --t 1.12 --ray-at .67' 'a512 already --n 512 --t 1.12 --ray-at .67' 'a1024 already --n 1024 --t 1.12 --ray-at .67' \
 'a1st already --n 1024 --t 1.12 --order 1 --ray-at .67' 'a512dt already --n 512 --t 1.12 --cfl .15 --ray-at .67' \
 'c512 already --tag control --n 512 --t 1.24' 's256 strong --n 256 --t .90' 's512 strong --n 512 --t .90' \
 's1024 strong --n 1024 --t .90' 'w512 warm --n 512 --t 1.12' 'w1024 warm --n 1024 --t 1.12' \
 't256 tov --R 2. --n 256 --t .36' 't512 tov --R 2. --n 512 --t .36' 't1024 tov --R 2. --n 1024 --t .36' \
 'f256 FLRW --R 2. --n 256 --t .46' 'f512 FLRW --R 2. --n 512 --t .46' 'f1024 FLRW --R 2. --n 1024 --t .46' ; do
  set -- $args; python sphere.py "$@" > "result_$1.log" 2>&1 || true
done
