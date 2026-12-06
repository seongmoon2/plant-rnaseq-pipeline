#!/usr/bin/env bash
# One run (SRR/ERR/DRR): download FASTQ (fetch.sh) -> fastp -> STAR -> featureCounts (count_sample.sh)
# -> [CLEANUP=1: delete large intermediate files]
# Usage: [CLEANUP=1] WORK=<root> bash run_sample.sh <run> <study work dir>
# CLEANUP=0 (default): nothing is deleted; files that could be deleted are listed in <study work dir>/delete_list.txt.
# CLEANUP=1: delete intermediates once the counts pass the checks in cleanup_sample.sh.
set -euo pipefail
P=$(cd "$(dirname "$0")" && pwd)
source "$P/config.sh"
SRR=$1; OUT=$2
# Excluded runs are skipped (check_runs.py; exit 3 = excluded)
rc=0; "$PY" -I "$P/check_runs.py" run "$SRR" || rc=$?
[ $rc = 3 ] && exit 0
[ $rc = 0 ] || exit 1
D=$OUT/$SRR; mkdir -p "$D"
LOG=$D/run.log
exec > >(tee -a "$LOG") 2>&1
echo "[$(date '+%F %T')] start $SRR"

# 1. Download (AWS SRA mirror, ENA as fallback; read counts verified -> .ok)
bash "$P/fetch.sh" "$SRR" "$OUT"
FQ=()
for ok in "$D"/*.fastq.gz.ok; do FQ+=("${ok%.ok}"); done
# Paired if _1/_2 files exist, single if one file (decided from the actual files, not the declared layout)
R1=""; R2=""
for f in "${FQ[@]}"; do
  case $f in *_1.fastq.gz) R1=$f;; *_2.fastq.gz) R2=$f;; esac
done
if [ -z "$R1" ]; then R1=${FQ[0]}; R2=""; fi
# If read 2 is a short barcode/UMI read (mean of the first 1,000 reads < 20 bp), use read 1 as single-end.
#   Example: SRR21674534 has read 1 = 62 bp and read 2 = 8 bp barcode; as a pair fastp drops every read for length.
if [ -n "$R2" ]; then
  # head closes the pipe early (SIGPIPE under pipefail) -> || true. Unreadable -> -1 -> keep paired.
  L2=$( (gzip -dc "$R2" 2>/dev/null || true) | head -4000 | awk 'NR%4==2{s+=length($0);n++} END{print (n?int(s/n):-1)}' ) || true
  if [ -n "$L2" ] && [ "$L2" -ge 0 ] && [ "$L2" -lt 20 ]; then echo "read 2 mean ${L2} bp (< 20): treated as barcode, using read 1 only"; R2=""; fi
fi
# count_sample.sh and tidy_counts.py read this line
echo "layout: $([ -n "$R2" ] && echo paired || echo single) files: ${FQ[*]}"

# 2. fastp: adapter auto-detection + default quality filter
if [ -n "$R2" ]; then
  fastp -i "$R1" -I "$R2" -o "$D/trim_1.fq.gz" -O "$D/trim_2.fq.gz" --detect_adapter_for_pe \
    -w 8 -j "$D/fastp.json" -h "$D/fastp.html"
  TRIM=("$D/trim_1.fq.gz" "$D/trim_2.fq.gz")
else
  fastp -i "$R1" -o "$D/trim.fq.gz" -w 8 -j "$D/fastp.json" -h "$D/fastp.html"
  TRIM=("$D/trim.fq.gz")
fi

# 3. STAR: default parameters (no 2-pass). GeneCounts is produced only to infer strandedness.
STAR --runThreadN "$THREADS" --genomeDir "$STAR_IDX" \
  --readFilesIn "${TRIM[@]}" --readFilesCommand zcat \
  --outSAMtype BAM Unsorted --quantMode GeneCounts \
  --outFileNamePrefix "$D/"

# 4. featureCounts with -s 0/1/2
bash "$P/count_sample.sh" "$SRR" "$OUT"

# 5. Intermediate files
if [ "${CLEANUP:-0}" = 1 ]; then
  bash "$P/cleanup_sample.sh" "$SRR" "$OUT"
else
  { for f in "${FQ[@]}" "${TRIM[@]}" "$D/Aligned.out.bam"; do echo "$f"; done; } >> "$OUT/delete_list.txt"
fi
echo "[$(date '+%F %T')] done $SRR"
