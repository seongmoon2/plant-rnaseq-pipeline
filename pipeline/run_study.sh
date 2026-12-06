#!/usr/bin/env bash
# One study: run_sample.sh for each run -> per-run strand call -> merge per-run featureCounts into one table
# -> tidy per-sample tables.
# Usage: [CLEANUP=1] WORK=<root> bash run_study.sh <study work dir (contains srr.txt)> <study results dir>
set -euo pipefail
P=$(cd "$(dirname "$0")" && pwd)
source "$P/config.sh"
OUT=$1; RES=$2; mkdir -p "$RES"
# Run-level filter (species = Arabidopsis thaliana, mean read length >= 20 bp, manual exclusions)
# rewrites srr.txt; the original list is kept in srr_all.txt.
"$PY" -I "$P/check_runs.py" study "$OUT"
T0=$(date +%s)
for SRR in $(cat "$OUT/srr.txt"); do
  D=$OUT/$SRR
  [ -s "$D/fc_s0.txt.summary" ] && continue
  if [ -s "$D/ReadsPerGene.out.tab" ] && [ -s "$D/Aligned.out.bam" ]; then
    bash "$P/count_sample.sh" "$SRR" "$OUT"
    [ "${CLEANUP:-0}" = 1 ] && bash "$P/cleanup_sample.sh" "$SRR" "$OUT"
  else
    bash "$P/run_sample.sh" "$SRR" "$OUT"
  fi
done
T1=$(date +%s)

# Strandedness is decided per run (a study can mix library types); ambiguous runs are counted unstranded (-s 0).
"$PY" -I "$P/infer_strand.py" "$OUT" | tee "$RES/strand.tsv"
echo "strand=per-run" > "$RES/strand_call.txt"
"$PY" -I "$P/merge_counts.py" "$OUT" "$RES/strand.tsv" "$RES/counts_featureCounts.txt"

S_OF=$RES/strand_runs.tsv
for SRR in $(cat "$OUT/srr.txt"); do
  S=$(awk -F'\t' -v r="$SRR" '$1==r{print $2}' "$S_OF")
  mkdir -p "$RES/logs/$SRR"
  cp "$OUT/$SRR/Log.final.out" "$OUT/$SRR/fastp.json" "$OUT/$SRR/fc_s$S.txt.summary" "$RES/logs/$SRR/"
done
# Tidy tables: counts.tsv (gene x sample), samples.tsv, runs.tsv
"$PY" -I "$P/tidy_counts.py" "$OUT" "$RES" "$(basename "$OUT")" || echo "tidy_counts failed (raw counts are fine)"
T2=$(date +%s)
echo "time_align_s=$((T1-T0)) time_count_s=$((T2-T1))" | tee "$RES/timing.txt"
