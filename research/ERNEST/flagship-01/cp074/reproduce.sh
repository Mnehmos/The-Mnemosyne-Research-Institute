#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python angular.py > cases.jsonl
python energy.py > energy.jsonl
python tail.py > tail.jsonl
python reconstruct.py > profiles.jsonl
python shell.py > shell.jsonl
python wide_shell.py > wide_shell.jsonl
python radial_check.py > angular_checks.json
python split.py
