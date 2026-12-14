#!/bin/bash
# One array at a time, streamed from the host into the container, both detectors per coordinate.
#
# DECOMPRESSED ON THE HOST, by magic bytes and never by the file name: 26 arrays of this corpus are
# plain text behind a .gz name. The container then never holds the compressed copy and the
# decompressed one at once, which is what killed 21 of 45 cells when four shards ran together.
#
# Sharded by line so several can run at once. Run: runner.sh <list> <out> [shard] [shards] [ref]
set -u
list=$1; out=$2; shard=${3:-0}; shards=${4:-1}; ref=${5:-/root/probe-reference.tsv}
: > "$out"
n=0
while IFS=$'\t' read -r tag path coords; do
  n=$((n+1))
  [ $(( (n - 1) % shards )) -eq "$shard" ] || continue
  if [ ! -r "$path" ]; then echo "{\"kind\":\"error\",\"tag\":\"$tag\",\"why\":\"unreadable\"}" >> "$out"; continue; fi
  if head -c2 "$path" | od -An -tx1 | tr -d ' \n' | grep -qi '^1f8b'; then cat=zcat; else cat=cat; fi
  if ! $cat "$path" | pct exec 259 -- bash -lc \
      "cd /root/originmarker && node --max-old-space-size=2800 --experimental-strip-types audit/robles2/both.ts $tag $ref '$coords'" \
      2>/dev/null >> "$out"; then
    echo "{\"kind\":\"error\",\"tag\":\"$tag\",\"why\":\"scorer failed\"}" >> "$out"
  fi
done < "$list"
echo "shard $shard/$shards: $(grep -c '"kind":"cell"' "$out") arrays, $(grep -c '"kind":"error"' "$out") failed" >&2
