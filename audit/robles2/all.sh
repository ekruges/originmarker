#!/bin/bash
# The whole scored run, four shards at a time: the negatives first, because the threshold every
# other figure is read at comes off them. Four holds the host near a third of
# its twelve cores and its node heaps inside the memory it has to spare.
set -u
cd /srv/om/robles2
if pgrep -f "runne[r].sh" > /dev/null; then echo "a runner is already going; stop it first" >&2; exit 1; fi
go() {
  local list=$1 stem=$2
  for s in 0 1 2 3; do
    bash runner.sh "$list" "$stem.$s.jsonl" "$s" 4 &
  done
  wait
  cat "$stem".[0-3].jsonl > "$stem.jsonl"
  echo "$stem: $(grep -c '"kind":"cell"' "$stem.jsonl") arrays, $(grep -c '"kind":"site"' "$stem.jsonl") coordinates"
}
go negatives.tsv neg
go rows.tsv rows
go seta.tsv seta
echo ALLDONE
