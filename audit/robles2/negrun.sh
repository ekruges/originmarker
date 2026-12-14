#!/bin/bash
# The verified-clean negatives, after the rest of the run frees the host. The threshold every other
# figure is read at comes off these, so they are run again rather than left at the failed attempt.
set -u
cd /srv/om/robles2
until grep -q ALLDONE all.log 2>/dev/null; do sleep 30; done
rm -f neg.[0-3].jsonl neg.jsonl
for s in 0 1 2 3; do bash runner.sh negatives.tsv "neg.$s.jsonl" "$s" 4 & done
wait
cat neg.[0-3].jsonl > neg.jsonl
echo "neg: $(grep -c '"kind":"cell"' neg.jsonl) arrays, $(grep -c '"kind":"site"' neg.jsonl) coordinates, $(grep -c '"kind":"error"' neg.jsonl) failed"
echo NEGDONE
