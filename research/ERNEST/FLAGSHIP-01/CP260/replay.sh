set -eu
export OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS
for f in exact260 continuous; do cp "$f.json" "$f.expected"; done
python exact260.py >/dev/null
python continuous.py
for f in exact260 continuous; do cmp "$f.json" "$f.expected"; rm "$f.expected"; done
if [ $# -ge 1 ] && [ "$1" = upper_only ]; then exit; fi
cp lower.json lower.expected
python lower.py
cmp lower.json lower.expected
rm lower.expected
python check_numeric.py
python slab_witness.py
for i in 3 5; do
 g++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off "slab_$i.cpp" -o "slab_$i.exe"
 "./slab_$i.exe" > "slab_$i.replay"
 cmp "slab_$i.json" "slab_$i.replay"
 rm "slab_$i.exe" "slab_$i.replay"
done
