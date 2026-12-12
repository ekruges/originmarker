#!/bin/bash
# THE ORACLE TEST. Score an array, score it again with copy_number blanked, require byte equality.
#
# A grep of the source proves nothing: a column can be reached through a reader, a cache or a field
# map. This runs the whole detector twice on the same array and differs the two outputs, on a
# constructed positive and on a verified-clean negative, because a detector that read the oracle
# would be giving its best answers on exactly the positive.
#
# Run on the host: bash oracle.sh <array> <tag> <coords>
set -euo pipefail
array=$1; tag=$2; coords=$3
ref=/root/probe-reference.tsv
score() {
  pct exec 259 -- bash -lc "cd /root/originmarker && node --max-old-space-size=2800 \
    --experimental-strip-types audit/robles2/both.ts $tag $ref '$coords' 2>/dev/null"
}
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
# Magic bytes, never the file name: 26 arrays of this corpus are plain text behind a .gz name.
if head -c2 "$array" | od -An -tx1 | tr -d ' \n' | grep -qi '^1f8b'; then cat="zcat"; else cat="cat"; fi
$cat "$array" | score > "$d/plain.jsonl"
$cat "$array" | /srv/om/venv-plot/bin/python -I /srv/om/robles2/strip_cn.py 2>/dev/null | score > "$d/stripped.jsonl"
if diff -q "$d/plain.jsonl" "$d/stripped.jsonl" > /dev/null; then
  echo "$tag: identical with the oracle column blanked ($(wc -l < "$d/plain.jsonl") lines)"
else
  echo "$tag: THE DETECTOR READS THE ORACLE COLUMN"; diff "$d/plain.jsonl" "$d/stripped.jsonl" | head -5; exit 1
fi
