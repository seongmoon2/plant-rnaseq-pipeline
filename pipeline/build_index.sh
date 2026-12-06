#!/usr/bin/env bash
# Build the STAR index once.
# Usage: WORK=<root> bash build_index.sh
# Expects $REF/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa(.gz) and $REF/Arabidopsis_thaliana.TAIR10.63.gtf(.gz)
# from Ensembl Plants release 63.
set -euo pipefail
source "$(dirname "$0")/config.sh"

[ -s "$GENOME_FA" ] || zcat "$GENOME_FA.gz" > "$GENOME_FA"
[ -s "$GTF" ] || zcat "$GTF.gz" > "$GTF"
mkdir -p "$STAR_IDX"

# genomeSAindexNbases = min(14, log2(135e6)/2 - 1) ~= 12 (STAR manual, small genomes)
# sjdbOverhang 149 = read length 150 - 1 (also works for other read lengths)
STAR --runMode genomeGenerate \
  --runThreadN "$THREADS" \
  --genomeDir "$STAR_IDX" \
  --genomeFastaFiles "$GENOME_FA" \
  --sjdbGTFfile "$GTF" \
  --sjdbOverhang 149 \
  --genomeSAindexNbases 12 \
  --outFileNamePrefix "$STAR_IDX/"
