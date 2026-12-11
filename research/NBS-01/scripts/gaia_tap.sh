#!/usr/bin/env bash
# Endpoint: ESA Gaia archive (gea.esac.esa.int). Gaia@AIP sync TAP was returning a maintenance page on 2026-12-11.
# usage: tap.sh out.csv "ADQL"   (ESA Gaia archive synchronous TAP, CSV). Fails if the reply is not CSV.
curl -s -G -m 900 https://gea.esac.esa.int/tap-server/tap/sync --data-urlencode REQUEST=doQuery --data-urlencode LANG=ADQL --data-urlencode FORMAT=csv --data-urlencode "QUERY=$2" -o "$1" -w "HTTP %{http_code}, %{size_download} bytes\n"
if head -c 200 "$1" | grep -qiE '<html|<\?xml|VOTABLE'; then echo "NOT CSV:"; head -c 800 "$1"; exit 1; fi
