#!/usr/bin/env bash
# Download a large file in 100 MB pieces (HTTP Range), join them and check the md5.
# Used by hand for large ENA FASTQ files that fetch.sh could not get: ENA was slow and dropped connections,
# and a resumed download (curl -C) once produced a file of the right size with corrupt content.
# Each piece must have exactly the expected size, and the whole file is checked by md5 at the end.
# Usage: bash chunk_dl.sh <URL> <size in bytes> <md5> <output file> [partial file already downloaded (optional)]
#   The output file is created only if the md5 matches. Pieces stay in <output file>.parts/ (not deleted).
#   If the md5 fails and a partial file was used, the pieces taken from it are downloaded again and checked once more.
set -uo pipefail
URL=$1; SIZE=$2; MD5=$3; OUT=$4; PREFIX=${5:-}
CH=${CH:-100000000}; JOBS=${JOBS:-3}
P=$OUT.parts; mkdir -p "$P"
N=$(( (SIZE + CH - 1) / CH ))
log() { echo "[$(date '+%F %T')] $(basename "$OUT"): $*"; }

# Reuse only the complete pieces of the partial file
if [ -n "$PREFIX" ] && [ -s "$PREFIX" ]; then
  k=$(( $(stat -c %s "$PREFIX") / CH ))
  for ((i=0; i<k; i++)); do
    [ -s "$P/$i" ] || dd if="$PREFIX" of="$P/$i.tmp" bs=1M iflag=skip_bytes,count_bytes skip=$((i*CH)) count=$CH status=none && mv "$P/$i.tmp" "$P/$i" && echo "$i" >> "$P/from_prefix"
  done
  log "$k pieces taken from the partial file"
fi

get_chunk() {  # $1 = piece number
  i=$1; a=$((i*CH)); b=$(( a+CH-1 < SIZE-1 ? a+CH-1 : SIZE-1 )); want=$((b-a+1))
  [ "$(stat -c %s "$P/$i" 2>/dev/null || echo 0)" = "$want" ] && return 0
  for t in $(seq 1 50); do
    curl -s --max-time 3600 -r $a-$b -o "$P/$i.tmp" "$URL"
    [ "$(stat -c %s "$P/$i.tmp" 2>/dev/null || echo 0)" = "$want" ] && { mv "$P/$i.tmp" "$P/$i"; echo "[$(date '+%F %T')] piece $i/$((N-1)) done"; return 0; }
    sleep 30
  done
  echo "[$(date '+%F %T')] piece $i failed 50 times"; return 1
}
export -f get_chunk; export URL SIZE CH P N

fetch_all() { seq 0 $((N-1)) | xargs -P "$JOBS" -I{} bash -c 'get_chunk {}'; }
check() {
  for ((i=0; i<N; i++)); do [ -s "$P/$i" ] || { log "piece $i missing"; return 2; }; done
  m=$(for ((i=0; i<N; i++)); do cat "$P/$i"; done | md5sum | cut -d' ' -f1)
  log "md5 $m expected $MD5"; [ "$m" = "$MD5" ]
}
assemble() { for ((i=0; i<N; i++)); do cat "$P/$i"; done > "$OUT.tmp" && mv "$OUT.tmp" "$OUT" && log "complete $(stat -c %s "$OUT") B"; }

log "start ($N pieces, $JOBS in parallel)"
fetch_all
if check; then assemble; exit 0; fi
if [ -s "$P/from_prefix" ]; then
  log "md5 mismatch -> downloading again the pieces taken from the partial file"
  while read i; do mv "$P/$i" "$P/$i.prefix_bad"; done < "$P/from_prefix"; mv "$P/from_prefix" "$P/from_prefix.used"
  fetch_all
  if check; then assemble; exit 0; fi
fi
log "failed: md5 still does not match -> needs manual check"; exit 1
