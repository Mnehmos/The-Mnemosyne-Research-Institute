#!/usr/bin/env bash
# usage: tap_async.sh out.csv "ADQL"  — ESA Gaia archive async TAP job; polls until done (max ~60 min).
set -u
B=https://gea.esac.esa.int/tap-server/tap/async
LOC=$(curl -s -m 120 -o /dev/null -w "%{redirect_url}" -X POST "$B" --data-urlencode REQUEST=doQuery --data-urlencode LANG=ADQL --data-urlencode FORMAT=csv --data-urlencode PHASE=RUN --data-urlencode "QUERY=$2")
[ -z "$LOC" ] && { echo "submit failed"; exit 1; }
for i in $(seq 1 360); do
  P=$(curl -s -m 60 "$LOC/phase"); case "$P" in COMPLETED) break;; ERROR|ABORTED) echo "job $P"; curl -s -m 60 "$LOC/error" | head -c 800; exit 1;; esac; sleep 10
done
curl -s -m 900 -L "$LOC/results/result" -o "$1" -w "HTTP %{http_code}, %{size_download} bytes ($P)\n"
