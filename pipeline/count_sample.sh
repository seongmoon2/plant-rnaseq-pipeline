#!/usr/bin/env bash
# One run's BAM -> featureCounts with all three strand settings (-s 0 unstranded, 1 forward, 2 reverse).
# All three are kept so the right one can be chosen after the BAM is deleted.
# Usage: WORK=<root> bash count_sample.sh <run> <study work dir>
set -euo pipefail
source "$(dirname "$0")/config.sh"
SRR=$1; OUT=$2; D=$OUT/$SRR
# run.log is appended across attempts, so an earlier 'layout: paired' may remain: use the last layout line only
PE=$(grep 'layout:' "$D/run.log" | tail -1 | grep -q 'layout: paired' && echo paired || true)
for s in 0 1 2; do
  featureCounts -T 8 -s $s ${PE:+-p --countReadPairs} -a "$GTF" -t exon -g gene_id \
    -o "$D/fc_s$s.txt" "$D/Aligned.out.bam" > "$D/fc_s$s.log" 2>&1
done
echo "[$(date '+%F %T')] counted $SRR"
