#!/usr/bin/env bash
# Delete the large intermediate files (.sra, FASTQ, trimmed FASTQ, BAM, temp dirs) of a run whose counts look valid.
# Without all checks passing nothing is deleted; the run is written to <study work dir>/cleanup_hold.txt for review.
# Kept: run.log, fastp.json/html, STAR Log.*, ReadsPerGene.out.tab, SJ.out.tab, fc_s*.txt(.summary)
# Every deleted path and its size is appended to <study work dir>/deleted.log.
# Usage: bash cleanup_sample.sh <run> <study work dir>
set -euo pipefail
SRR=$1; OUT=$2; D=$OUT/$SRR
hold() { echo -e "$SRR\t$1" >> "$OUT/cleanup_hold.txt"; echo "[$(date '+%F %T')] cleanup held $SRR: $1"; exit 0; }
[ -s "$D/Log.final.out" ] || hold "no STAR Log.final.out"
u=$(awk -F'|' '/Uniquely mapped reads number/{gsub(/[ \t]/,"",$2); print $2}' "$D/Log.final.out")
[ "${u:-0}" -gt 0 ] || hold "uniquely mapped 0"
for s in 0 1 2; do
  [ -s "$D/fc_s$s.txt.summary" ] || hold "no fc_s$s.txt.summary"
  n=$(grep -vc '^#\|^Geneid' "$D/fc_s$s.txt" || true)
  [ "$n" -gt 30000 ] || hold "fc_s$s.txt has $n gene rows"
done
a=$(awk '$1=="Assigned"{print $2}' "$D/fc_s0.txt.summary")
[ "${a:-0}" -gt 0 ] || hold "featureCounts -s 0 Assigned 0"
T=("$D/$SRR.sra" "$D"/*.fastq.gz "$D"/*.fastq.gz.bad "$D"/trim*.fq.gz "$D/Aligned.out.bam" "$D/fqd" "$D/fqd_tmp" "$D/_STARtmp")
freed=0
for f in "${T[@]}"; do
  [ -e "$f" ] || continue
  sz=$(du -sb "$f" | cut -f1); freed=$((freed+sz))
  rm -rf -- "$f"
  echo -e "$(date '+%F %T')\t$sz\t$f" >> "$OUT/deleted.log"
done
echo "[$(date '+%F %T')] cleaned $SRR ($(numfmt --to=iec $freed))"
