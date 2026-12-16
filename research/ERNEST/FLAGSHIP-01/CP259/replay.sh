set -eu
export OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS
for f in certificates late adversaries; do cp "$f.json" "$f.expected"; done
python certify.py
python late.py
python adversary.py
python verify_mass.py
for f in certificates late adversaries; do cmp "$f.json" "$f.expected"; rm "$f.expected"; done
