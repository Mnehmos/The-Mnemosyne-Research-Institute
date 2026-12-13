#!/usr/bin/env bash
set -eu; cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
: > planar.jsonl
for k in contact weak standard strong; do
  for o in 1 2; do
    for n in 256 512 1024 2048; do
      python planar.py "$n" "$k" "$o" >> planar.jsonl 
    done
  done
done
