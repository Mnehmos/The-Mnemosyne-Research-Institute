export OPENBLAS_NUM_THREADS=1; python check.py > replay.json; cmp replay.json results.json
