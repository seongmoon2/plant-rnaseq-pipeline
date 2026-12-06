# Shared settings for the preprocessing pipeline (fastp -> STAR -> featureCounts).
# Every script sources this file. Override any value with an environment variable.

# Optional conda environment that provides STAR, fastp, featureCounts (subread), sra-tools and pigz.
# See env/rnaseq_explicit.txt. If unset, the tools must already be on PATH.
if [ -n "${RNASEQ_ENV:-}" ]; then export PATH=$RNASEQ_ENV/bin:$PATH; fi

# Python 3 with pandas (used by the helper scripts)
PY=${PY:-python3}

# Working root. Layout:
#   $WORK/metadata/  runs.csv (run list), exclude_manual.tsv, run_info.tsv (NCBI cache), optional qc_flags.tsv, dup_samples.tsv
#   $WORK/ref/       genome FASTA, GTF and STAR index
#   $WORK/work/      per-study, per-run intermediate files
#   $WORK/results/   per-study counts (results/gse/<study>/) and the final matrix (results/final/)
: "${WORK:?set WORK to the working root directory}"
export WORK
META=$WORK/metadata
RUNS_CSV=$META/runs.csv

# Reference: Ensembl Plants release 63, Arabidopsis thaliana TAIR10 genome + GTF (Araport11 gene build)
REF=${REF:-$WORK/ref}
GENOME_FA=$REF/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa
GTF=$REF/Arabidopsis_thaliana.TAIR10.63.gtf
STAR_IDX=$REF/star_idx_TAIR10_e63

THREADS=${THREADS:-16}
