set -eu
export OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS
cp exact_roots.json exact_roots.expected
python exact_roots.py >/dev/null
cmp exact_roots.json exact_roots.expected; rm exact_roots.expected
python verify_runs.py
