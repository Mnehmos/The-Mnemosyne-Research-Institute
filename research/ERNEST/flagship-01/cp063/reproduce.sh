#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python prefix.py
for R in 6 9; do
  for m in pure fill; do python design.py "$R" "$m" 20; done
  for m in pure mixed; do python center.py "$R" "$m"; done
  python center_budget.py "$R" pure
done
python audit.py fit_*.json
python complete.py center_6_pure.json center_9_pure.json
python complete.py center_6_mixed.json center_9_mixed.json
python complete.py reserve_6_pure.json reserve_9_pure.json
python local_certificate.py reserve_6_pure.json
python local_certificate.py reserve_9_pure.json
