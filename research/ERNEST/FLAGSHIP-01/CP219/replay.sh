#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
w=$(mktemp -d);trap 'rm -rf "$w"' EXIT
sha256sum -c SHA256SUMS
python endpoint.py > "$w/endpoint_results.json"
cmp endpoint_results.json "$w/endpoint_results.json"
cp two_ray.py "$w"
(cd "$w"; python two_ray.py > two_ray.json)
cmp two_ray.json "$w/two_ray.json"
echo "CP219 exact endpoint and two-ray replay verified"
