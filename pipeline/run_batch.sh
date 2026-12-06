#!/usr/bin/env bash
# Process several studies one after another. For each study: download runs ahead of processing
# (at most AHEAD runs ahead) while run_study.sh processes them.
# Usage: WORK=<root> bash run_batch.sh <study list file, one accession per line>
#   To run several lines in parallel, split the list and start several run_batch.sh
#   (never put the same study in two lists).
# A failing study does not stop the batch; it is recorded in $WORK/work/batch_failed.txt.
# CLEANUP defaults to 1 here: large intermediate files of a run are deleted once its counts pass
# the checks in cleanup_sample.sh. Set CLEANUP=0 to keep everything.
set -uo pipefail
P=$(cd "$(dirname "$0")" && pwd)
source "$P/config.sh"
LIST=$1
AHEAD=${AHEAD:-2}                 # pause downloads when this many runs are downloaded but not yet processed
MIN_FREE_GB=${MIN_FREE_GB:-150}   # pause downloads when free space under $WORK drops below this
export CLEANUP=${CLEANUP:-1}
mkdir -p "$WORK/work"

for STUDY in $(grep -v '^#' "$LIST" | awk '{print $1}'); do
  D=$WORK/work/$STUDY; R=$WORK/results/gse/$STUDY
  [ -s "$R/counts_featureCounts.txt" ] && { echo "[$(date '+%F %T')] $STUDY already done"; continue; }
  mkdir -p "$D" "$R"
  "$PY" -I -c "
import csv
print('\n'.join(r['run_accession'] for r in csv.DictReader(open('$RUNS_CSV')) if r['gse']=='$STUDY'))" > "$D/srr.txt"
  [ -s "$D/srr.txt" ] || { echo -e "$STUDY\tno runs in runs.csv" >> "$WORK/work/batch_failed.txt"; continue; }
  echo "[$(date '+%F %T')] $STUDY start ($(wc -l < "$D/srr.txt") runs)"

  # Prefetch: stay at most AHEAD runs ahead of processing, and check free disk space
  (
    for SRR in $(cat "$D/srr.txt"); do
      while :; do
        ahead=0
        for s in $(cat "$D/srr.txt"); do
          ls "$D/$s"/*.fastq.gz.ok >/dev/null 2>&1 && [ ! -s "$D/$s/fc_s0.txt.summary" ] && ahead=$((ahead+1))
        done
        free=$(df --output=avail -B G "$WORK" | tail -1 | tr -dc 0-9)
        [ "$ahead" -lt "$AHEAD" ] && [ "$free" -ge "$MIN_FREE_GB" ] && break
        sleep 30
      done
      bash "$P/fetch.sh" "$SRR" "$D" || echo "[$(date '+%F %T')] prefetch failed $SRR (run_study.sh will retry)"
    done
  ) >> "$D/prefetch.log" 2>&1 &
  PF=$!

  bash "$P/run_study.sh" "$D" "$R" >> "$D/run_study.log" 2>&1; rc=$?
  kill $PF 2>/dev/null; wait $PF 2>/dev/null
  if [ $rc -eq 0 ]; then
    echo "[$(date '+%F %T')] $STUDY done"
  else
    echo "[$(date '+%F %T')] $STUDY failed code=$rc -> $D/run_study.log"
    echo -e "$STUDY\trc=$rc\t$(date '+%F %T')" >> "$WORK/work/batch_failed.txt"
  fi
done
echo "[$(date '+%F %T')] end of list: $LIST"
