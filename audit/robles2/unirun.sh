#!/bin/bash
# The uniparental claim over the hand caller's whole-genome one-copy rows and her euploid controls.
set -u
cd /srv/om/robles2
: > uni.jsonl
while IFS=$'\t' read -r tag path klass; do
  if [ ! -r "$path" ]; then echo "{\"kind\":\"error\",\"tag\":\"$tag\"}" >> uni.jsonl; continue; fi
  if head -c2 "$path" | od -An -tx1 | tr -d ' \n' | grep -qi '^1f8b'; then cat=zcat; else cat=cat; fi
  out=$($cat "$path" | pct exec 259 -- bash -lc \
    "cd /root/originmarker && node --max-old-space-size=2800 --experimental-strip-types audit/robles2/uni.ts $tag" 2>/dev/null)
  if [ -n "$out" ]; then
    echo "$out" | sed "s/}$/,\"class\":\"$klass\"}/" >> uni.jsonl
  else
    echo "{\"kind\":\"error\",\"tag\":\"$tag\",\"class\":\"$klass\"}" >> uni.jsonl
  fi
done < unilist.tsv
echo "uni: $(grep -c '"band"' uni.jsonl) arrays read, $(grep -c '"kind":"error"' uni.jsonl) failed"
echo UNIDONE
