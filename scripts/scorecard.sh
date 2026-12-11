#!/usr/bin/env bash
# The validation scorecard from public data, one command. Run from anywhere in a checkout.
#
#   scripts/scorecard.sh <data dir> <out dir>          every step below, in order
#   scripts/scorecard.sh <step> <data dir> <out dir>   one step:
#     prepare  fetch GSE148488 into <data dir> (2.6 GB; files already there are checked by sha256
#              and kept), link the arrays and their manifest into <out dir>, rebuild the father
#              from his eight pronuclei
#     jobs     write <out dir>/jobs.txt, the 30 suite jobs, one shell command a line, each run from
#              the checkout's root; earlier outputs are removed
#     run      run jobs.txt, OM_JOBS at a time
#     score    scorecard.json, scorecard.md, scorecard.tsv, and the verdict against
#              audit/validate/scorecards/<version>.json
#
# Environment:
#   OM_JOBS  jobs at once (default 2). A job holds up to about 3 GB, so allow 3 GB for each; the
#            rebuild of the father, which runs alone, up to 3.5 GB.
#   NODE     node 22 or later (default: node)
#   NODE_OPTIONS  left as the caller set it. Where the caller sets none, the script asks for a
#            4 GB V8 old space: the rebuild of the father needs about 3.5 GB of heap, and node
#            sizes its default old space from the memory of the machine it is on, so on a
#            smaller machine the rebuild aborts near the heap limit and no scorecard is made.
#
# The suite's jobs and their shards are fixed, so the outputs do not depend on OM_JOBS. Only public
# data is read: the arrays and series matrix of GSE148488 (audit/validate/public-arrays.tsv), Table
# S3 of Zuccaro 2020 and the shipped founder panel. The parts of audit/validate/run.sh that need a
# laboratory's own arrays are not run; the score step lists them.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
step=all
case ${1:-} in prepare|jobs|run|score) step=$1; shift ;; esac
if [ $# -ne 2 ]; then sed -n '2,20p' "$0"; exit 2; fi
mkdir -p "$1" "$2"
DATA=$(cd "$1" && pwd); OUT=$(cd "$2" && pwd)
case "$DATA$OUT" in *[[:space:]]*) echo "the data and out folders must have no spaces in their paths"; exit 2 ;; esac
NODE=${NODE:-node}
# A heap this script does not ask for is a heap node sizes from the host, which is why the
# documented command failed on a smaller machine. A caller who has chosen a value keeps it.
if [ -z "${NODE_OPTIONS:-}" ]; then export NODE_OPTIONS=--max-old-space-size=4096; fi
JOBS=${OM_JOBS:-2}
LIST=$ROOT/audit/validate/public-arrays.tsv
VERSION=$(sed -n 's/^VERSION = "\(.*\)"/\1/p' "$ROOT/originmarker/build_info.py")
PRONUCLEI="GSM4774680 GSM4774681 GSM4774682 GSM4774683 GSM4774684 GSM4774685 GSM4774686 GSM4774687"

need() {
  local v
  v=$("$NODE" -p 'process.versions.node.split(".")[0]' 2>/dev/null) || { echo "node not found (set NODE)"; exit 2; }
  [ "$v" -ge 22 ] || { echo "node $v found; node 22 or later is needed (set NODE)"; exit 2; }
  python3 -c 'import sys; sys.exit(sys.version_info < (3, 8))' 2>/dev/null || { echo "python 3.8 or later is needed"; exit 2; }
}

step_prepare() {
  python3 -I "$ROOT/audit/validate/fetch_public.py" "$DATA"
  rm -rf "$OUT/arrays" "$OUT/geo"; mkdir -p "$OUT/arrays" "$OUT/geo"
  # The harnesses read <GSM>.probes.gz; the manifest builder reads GEO's own file names.
  grep -v '^#' "$LIST" | tail -n +2 | while IFS=$'\t' read -r saved source _; do
    ln -s "$DATA/$saved" "$OUT/geo/$source"
    case $saved in *.probes.gz) ln -s "$DATA/$saved" "$OUT/arrays/$saved" ;; esac
  done
  python3 -I "$ROOT/audit/geo_trio_manifest.py" "$OUT/geo" > "$OUT/manifest.log"
  cp "$OUT/geo/trio_manifest_full.csv" "$OUT/arrays/"
  local p=() g
  for g in $PRONUCLEI; do p+=("$OUT/arrays/$g.probes.gz"); done
  (cd "$ROOT" && "$NODE" --experimental-strip-types cli/om.ts reconstruct "${p[@]}" --out "$OUT/father.probes") > "$OUT/father.log" 2>&1 \
    || { echo "the father could not be rebuilt; see $OUT/father.log"; exit 1; }
  echo "prepared: $(grep -c . "$OUT/arrays/trio_manifest_full.csv") manifest lines, father rebuilt from 8 pronuclei"
}

step_jobs() {
  local A=$OUT/arrays F=$OUT/father.probes S=$OUT/suite N="$NODE --experimental-strip-types"
  local held=1,3,4,6,7,8,10,11,12,14,15,16,17,19,20,22 s arm f
  rm -rf "$S"; mkdir -p "$S"
  {
    for s in 0 1 2 3 4 5 6 7 8; do echo "env OM_TRIOS=$A OM_FATHER=$F OM_CHROMS=$held $N audit/validate/constructed-gains.ts $s 9 $S/gains-heldout-$s.out > $S/gains-heldout-$s.log 2>&1"; done
    for s in 0 1 2 3 4 5; do echo "env OM_TRIOS=$A OM_FATHER=$F $N audit/validate/constructed-gains.ts $s 6 $S/gains-$s.out > $S/gains-$s.log 2>&1"; done
    for s in 0 1 2 3 4 5; do echo "env OM_TRIOS=$A OM_FATHER=$F $N audit/validate/invariance.ts $s 6 $S/invariance-$s.out > $S/invariance-$s.log 2>&1"; done
    for arm in two meas1 recon; do
      case $arm in two) f= ;; meas1) f=$A/GSM4472397.probes.gz ;; recon) f=$F ;; esac
      for s in 0 1 2; do echo "env OM_TRIOS=$A OM_FATHER=$f OM_PANEL_FILE=web/public/panel/founders-gse186441.tsv.gz OM_SHARDS=3 OM_SHARD=$s OM_TSV=$S/census-$arm-$s.tsv $N audit/refusal-census.ts > $S/census-$arm-$s.log 2>&1"; done
    done
  } > "$OUT/jobs.txt"
  echo "jobs: $(grep -c . "$OUT/jobs.txt") written to $OUT/jobs.txt"
}

step_run() {
  echo "running $(grep -c . "$OUT/jobs.txt") jobs, $JOBS at a time"
  (cd "$ROOT" && tr '\n' '\0' < "$OUT/jobs.txt" | xargs -0 -n 1 -P "$JOBS" nice -n 19 bash -c) \
    || { echo "a job failed; see the .log files in $OUT/suite"; exit 1; }
}

step_score() {
  local S=$OUT/suite f n bad=0
  # Exactly one finished pass per file, not merely a DONE at the end. Every record is appended, so a
  # second run over the same file leaves two complete sets and still ends in DONE, and the scorecard
  # counts rows, so that reads as doubled accuracy figures. Count the markers instead of the tail.
  for f in "$S"/gains-heldout-{0..8}.out "$S"/gains-{0..5}.out "$S"/invariance-{0..5}.out; do
    n=$(grep -c '^DONE$' "$f" 2>/dev/null || true); n=${n:-0}
    if [ "$n" != 1 ] || [ "$(tail -n 1 "$f" 2>/dev/null)" != DONE ]; then
      echo "not exactly one finished pass ($n DONE markers): $f"; bad=1
    fi
  done
  for f in "$S"/census-{two,meas1,recon}-{0..2}.tsv; do [ -s "$f" ] || { echo "missing: $f"; bad=1; }; done
  [ $bad -eq 0 ] || exit 1
  python3 -I "$ROOT/audit/validate/scorecard.py" \
    --census "$S/census-two" "$S/census-meas1" "$S/census-recon" \
    --invariance "$S"/invariance-*.out \
    --constructed "$S"/gains-[0-9].out --heldout "$S"/gains-heldout-*.out \
    --out "$OUT/scorecard.json" > "$OUT/report.txt"
  python3 -I "$ROOT/audit/validate/scorecard_table.py" table "$OUT/scorecard.json" "$OUT/scorecard" "$VERSION"
  echo "scorecard for $VERSION: $OUT/scorecard.json, $OUT/scorecard.md, $OUT/scorecard.tsv"
  echo "left out, because they need a laboratory's own arrays: the held-out rebuild of a laboratory"
  echo "  series (OM_S23), the no-parent survey of every array (OM_SURVEY_LIST), and the gains scored"
  echo "  with the run's other arrays (OM_UNITS). No scorecard line comes from them."
  local c=$ROOT/audit/validate/scorecards/$VERSION.json
  if [ -f "$c" ]; then
    python3 -I "$ROOT/audit/validate/scorecard_table.py" compare "$OUT/scorecard.json" "$c"
  else
    echo "no committed scorecard for $VERSION to compare with"
  fi
}

need
case $step in
  all) step_prepare; step_jobs; step_run; step_score ;;
  *) "step_$step" ;;
esac
