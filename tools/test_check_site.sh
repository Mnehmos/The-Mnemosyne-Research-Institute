#!/usr/bin/env bash
# Regression test for tools/check_site.py: run from the site root with `bash tools/test_check_site.sh`.
# The PRIVATE-file guard must still fire when the checkout lives under a path containing "/lib".
set -u
SITE="$(cd "$(dirname "$0")/.." && pwd)"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
DEST="$TMP/var/lib/ci/site"; mkdir -p "$DEST"
(cd "$SITE" && tar --exclude=.git -cf - .) | (cd "$DEST" && tar -xf -)

python3 "$DEST/tools/check_site.py" >/dev/null || { echo "FAIL: clean copy should pass"; exit 1; }
touch "$DEST/papers/X_PRIVATE.md"
if python3 "$DEST/tools/check_site.py" >/dev/null; then echo "FAIL: PRIVATE file under /var/lib path not caught"; exit 1; fi
rm "$DEST/papers/X_PRIVATE.md"; touch "$DEST/lib/X_PRIVATE.js"
python3 "$DEST/tools/check_site.py" >/dev/null || { echo "FAIL: top-level lib/ should be skipped"; exit 1; }
echo "PASS"
