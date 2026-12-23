#!/bin/bash
# Run every examples/cities/*.study.json: stac -> cog -> run -> verify -> paper.
# Usage: tools/cities/run.sh [out-dir]   (default /tmp/cities)
# Needs a release binary at target/release/stratum. Live services required.
set -u
OUT="${1:-/tmp/cities}"
S="$(cd "$(dirname "$0")/../.." && pwd)/target/release/stratum"
mkdir -p "$OUT"
for study in examples/cities/*.study.json; do
  slug=$(basename "$study" .study.json)
  log="$OUT/$slug.log"
  {
    echo "== $slug =="
    echo "-- run:"
    timeout 600 "$S" run "$study" --out "$OUT/$slug.bundle" 2>&1 | tail -2
    echo "-- verify:"
    timeout 120 "$S" verify "$OUT/$slug.bundle" 2>&1 | tail -1
    echo "-- paper:"
    timeout 120 "$S" paper "$OUT/$slug.bundle" --out "$OUT/$slug.paper.pdf" 2>&1 | tail -1
  } > "$log" 2>&1
  echo "done $slug (see $log)"
done
echo ALL-DONE
