#!/usr/bin/env bash
# Download one run as FASTQ -> <study work dir>/<run>/*.fastq.gz, plus a .ok marker once verified.
# 1st choice: NCBI SRA AWS mirror (.sra -> fasterq-dump). On failure: ENA fastq_ftp.
# Verification: number of reads in the FASTQ = ENA read_count (gzip -t alone did not catch a truncated FASTQ).
# Usage: WORK=<root> bash fetch.sh <run> <study work dir>
set -euo pipefail
source "$(dirname "$0")/config.sh"
SRR=$1; OUT=$2
# Excluded runs (other species, index runs, manual exclusions) are not downloaded
rc=0; "$PY" -I "$(dirname "$0")/check_runs.py" run "$SRR" || rc=$?
[ $rc = 3 ] && exit 0
[ $rc = 0 ] || exit 1
D=$OUT/$SRR; mkdir -p "$D"
# Lock so two processes never download the same run at once (this corrupted a FASTQ once)
exec 9>"$D/.fetch.lock"; flock 9
ls "$D"/*.fastq.gz.ok >/dev/null 2>&1 && { echo "$SRR already fetched"; exit 0; }
[ -s "$D/fc_s0.txt.summary" ] && { echo "$SRR already counted"; exit 0; }

# If the ENA API is briefly down (HTTP 500), retry 3 more times 5 min apart; then fall back to the read_count
# recorded in runs.csv. In that case the ENA download fallback is not available.
ENA="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$SRR&result=read_run&fields=read_count,fastq_ftp,fastq_md5"
META=""
for t in 1 2 3 4; do
  META=$(curl -sf --retry 3 "$ENA") && break
  META=""; echo "[$(date '+%F %T')] $SRR: no ENA API response ($t/4)"; [ $t -lt 4 ] && sleep 300
done
# A run not yet in ENA returns only the header line -> use only the row whose first field is this run
ROW=$(echo "$META" | awk -F'\t' -v s="$SRR" '$1==s' | head -1)
RC=$(echo "$ROW" | cut -f2)
if [ -z "$RC" ] || [ "$RC" = 0 ]; then
  RC=$("$PY" -I -c "
import csv,sys
print(next((r['read_count'] for r in csv.DictReader(open('$RUNS_CSV')) if r['run_accession']=='$SRR'), ''))")
  echo "$SRR: using read_count from runs.csv instead of the ENA API ($RC)"
fi
# If read_count is still 0/empty, the spot count inside the .sra is used in the AWS step below.

nreads() { pigz -dc "$1" | awk 'END{print NR/4}'; }
verify() {  # .ok only if the read count equals ENA read_count
  # single: one file = read_count. paired: _1 = _2 and (_1 + unpaired-read file) = read_count
  local n1="" n2="" nu=0 ok=1 f n
  for f in "$@"; do
    n=$(nreads "$f"); echo "$SRR $(basename "$f") reads=$n ena_read_count=$RC"
    case $f in *_1.fastq.gz) n1=$n;; *_2.fastq.gz) n2=$n;; *) nu=$((nu+n));; esac
  done
  if [ -n "$n1" ]; then
    # Some runs register read_count as single reads (= pairs x 2) instead of pairs: accepted too. _1 = _2 is still required.
    if [ "$n1" = "$n2" ] && [ $((n1+nu)) = "$RC" ]; then :
    elif [ "$n1" = "$n2" ] && [ $((2*n1+nu)) = "$RC" ]; then echo "$SRR: ENA read_count registered as pairs x 2 -> accepted"
    else ok=0; fi
    [ "$nu" -gt 0 ] && echo "$SRR: $nu unpaired reads are not aligned (only the $n1 pairs are used)"
  else
    [ "$nu" = "$RC" ] || ok=0
  fi
  [ $ok = 1 ] && for f in "$@"; do touch "$f.ok"; done
  [ $ok = 1 ]
}

# 1. AWS mirror
S3=https://sra-pub-run-odp.s3.amazonaws.com/sra/$SRR/$SRR
if curl -sfI "$S3" >/dev/null; then
  echo "[$(date '+%F %T')] $SRR: downloading from the AWS mirror"
  want=$(curl -sfI "$S3" | awk 'tolower($1)=="content-length:"{print $2+0}')
  # Connections drop mid-download (curl 56): resume where it stopped, up to 4 times
  for t in 1 2 3 4; do
    [ "$(stat -c %s "$D/$SRR.sra" 2>/dev/null || echo 0)" = "$want" ] && break
    curl -sf --retry 10 --retry-all-errors --retry-delay 30 -C - -o "$D/$SRR.sra" "$S3" || { echo "$SRR: AWS curl rc=$? ($t/4)"; sleep 60; }
  done
  [ "$(stat -c %s "$D/$SRR.sra")" = "$want" ] || { echo "$SRR: .sra size mismatch"; exit 1; }
  [ "${CLEANUP:-0}" = 1 ] || echo "$D/$SRR.sra" >> "$OUT/delete_list.txt"
  if [ -z "$RC" ] || [ "$RC" = 0 ]; then
    RC=$(vdb-dump --info "$D/$SRR.sra" | awk -F: '$1~/^SEQ/{gsub(/[ ,]/,"",$2); print $2}')
    echo "$SRR: no ENA read_count -> verifying against the .sra spot count $RC (.sra size matches AWS)"
    [ -n "$RC" ] && [ "$RC" != 0 ] || { echo "$SRR: cannot read the .sra spot count either"; exit 1; }
  fi
  FQ=()
  # Single vs paired is decided from the number of biological reads per spot in the .sra
  # (some runs have no ENA FASTQ). Use the maximum over the first 10,000 spots, because a single spot
  # misclassifies runs that mix paired and unpaired spots (SRR17036070).
  NBIO=$(vdb-dump -R 1-10000 -C READ_TYPE "$D/$SRR.sra" | awk '{n=gsub(/BIOLOGICAL/,"")} n>m{m=n} END{print m+0}')
  echo "$SRR: .sra biological reads per spot = $NBIO"
  if [ "$NBIO" -le 1 ]; then
    # Single read: compress on the fly without keeping the uncompressed FASTQ.
    # Some .sra store each spot as biological 150 + technical 0 bp, which split-3 with -Z rejects
    # -> --split-spot --skip-technical keeps only the biological read.
    fasterq-dump --split-spot --skip-technical -Z -f -e 8 -t "$D/fqd_tmp" "$D/$SRR.sra" | pigz -p 8 > "$D/$SRR.fastq.gz"
    FQ+=("$D/$SRR.fastq.gz")
  else
    # --split-3: paired -> <run>_1/_2 (same names as ENA)
    fasterq-dump --split-3 -f -e 8 -O "$D/fqd" -t "$D/fqd_tmp" "$D/$SRR.sra"
    for f in "$D"/fqd/*.fastq; do
      g=$D/$(basename "$f").gz
      pigz -p 8 -c "$f" > "$g"; FQ+=("$g")
      # Remove each uncompressed FASTQ right after compression (a 190M-pair run filled the disk otherwise)
      if [ "${CLEANUP:-0}" = 1 ]; then [ -s "$g" ] && rm -f -- "$f"; else echo "$f" >> "$OUT/delete_list.txt"; fi
    done
  fi
  [ "${CLEANUP:-0}" = 1 ] || echo "$D/fqd_tmp" >> "$OUT/delete_list.txt"
  verify "${FQ[@]}" && { echo "[$(date '+%F %T')] $SRR fetched (aws)"; exit 0; }
  echo "$SRR: read count mismatch on the AWS copy -> downloading again from ENA"
  for f in "${FQ[@]}"; do mv "$f" "$f.bad"; echo "$f.bad" >> "$OUT/delete_list.txt"; done
fi

# 2. ENA fallback (md5 + read count)
echo "[$(date '+%F %T')] $SRR: downloading from ENA"
IFS=';' read -ra U <<< "$(echo "$ROW" | cut -f3)"
IFS=';' read -ra M <<< "$(echo "$ROW" | cut -f4)"
# Without files or a read_count the verification is meaningless -> fail
[ ${#U[@]} -gt 0 ] && [ -n "$RC" ] && [ "$RC" != 0 ] || { echo "$SRR: no ENA FASTQ or read_count -> needs manual check"; exit 1; }
FQ=()
for i in "${!U[@]}"; do
  f=$D/$(basename "${U[$i]}")
  curl -sf --retry 5 -C - -o "$f" "https://${U[$i]}" || true
  # On md5 mismatch (a resumed download can append to a corrupt part), delete and download again from scratch,
  # up to 4 times; each attempt resumes after dropped connections and is md5-checked.
  if ! echo "${M[$i]}  $f" | md5sum -c - ; then
    ok=0
    for t in 1 2 3 4; do
      echo "$SRR: $(basename "$f") md5 mismatch -> delete and download again ($t/4)"; rm -f -- "$f"
      curl -sf --retry 10 --retry-all-errors --retry-delay 30 -C - -o "$f" "https://${U[$i]}" || echo "$SRR: curl rc=$? ($t/4)"
      echo "${M[$i]}  $f" | md5sum -c - && { ok=1; break; }
      sleep 60
    done
    [ $ok = 1 ] || { echo "$SRR: $(basename "$f") failed 4 times -> needs manual check (try chunk_dl.sh)"; exit 1; }
  fi
  FQ+=("$f")
done
verify "${FQ[@]}" || { echo "$SRR: ENA read count mismatch too -> needs manual check"; exit 1; }
echo "[$(date '+%F %T')] $SRR fetched (ena)"
