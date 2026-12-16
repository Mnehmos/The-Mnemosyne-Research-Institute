OPENBLAS_NUM_THREADS=1 python check.py > reproduced.json
cmp reproduced.json results.json
