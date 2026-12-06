# Arabidopsis abiotic-stress RNA-seq: uniform preprocessing pipeline

Reprocesses public *Arabidopsis thaliana* RNA-seq runs (GEO / SRA / ENA) with one pipeline,
from raw reads to a single gene × sample raw count matrix:

```
download (SRA AWS mirror, ENA fallback, read-count check)
  -> fastp (adapter auto-detection, default quality filter)
  -> STAR 2.7.11b (TAIR10, Ensembl Plants 63, default parameters, no 2-pass)
  -> featureCounts 2.1.1 (exon / gene_id, -s 0/1/2, strand chosen per run)
  -> per-study tables -> one final matrix
```

## Tools

| Tool | Version |
|---|---|
| STAR | 2.7.11b |
| featureCounts (subread) | 2.1.1 |
| fastp | 1.4.0 |
| sra-tools (fasterq-dump, vdb-dump) | 3.4.1 |
| pigz | 2.8 |
| Python helper scripts | Python 3.13, pandas 2.2, numpy 2.1 |

The exact conda environment (linux-64) is in `env/rnaseq_explicit.txt`:
`conda create -p <prefix> --file env/rnaseq_explicit.txt`, then `export RNASEQ_ENV=<prefix>`.
Also needed: `curl`, `flock`, `md5sum`, GNU coreutils.

## Reference

Ensembl Plants release 63, *Arabidopsis thaliana* TAIR10:
`Arabidopsis_thaliana.TAIR10.dna.toplevel.fa` and `Arabidopsis_thaliana.TAIR10.63.gtf` (Araport11 gene build),
placed in `$WORK/ref/`. Build the index once with `pipeline/build_index.sh`.

## Decisions made by the pipeline

- **Run filter** (`check_runs.py`): NCBI SRA organism must be *Arabidopsis thaliana*
  (some GEO series mix other species); runs with mean read length < 20 bp (barcode/index runs) are excluded;
  `metadata/exclude_manual.tsv` adds manual decisions (`allow` or a reason to exclude).
- **Layout**: decided from the downloaded files, not the declared layout. If read 2 is shorter than 20 bp
  (barcode/UMI), read 1 is used as single-end.
- **Strandedness, per run** (`infer_strand.py`): from STAR `ReadsPerGene.out.tab`, forward fraction
  > 0.8 → `-s 1`, < 0.2 → `-s 2`, 0.4–0.6 → `-s 0`, otherwise ambiguous → counted as `-s 0`.
  featureCounts is run with all three settings, so the choice can be changed without realigning.
- **Samples**: runs of the same GEO sample (GSM) are summed. A sample registered in two series is kept once.
- **QC**: samples with < 5 M assigned reads or < 50 % uniquely mapped reads, and samples listed as
  duplicates, are **flagged, not removed**, in `samples_meta.tsv`.

## Layout of `$WORK`

```
$WORK/
├── metadata/
│   ├── runs.csv            run list (required columns: run_accession, gse, gsm, read_count; optional: stress)
│   ├── exclude_manual.tsv  manual decisions (columns: run, category, reason; category 'allow' = use)
│   ├── run_info.tsv        NCBI runinfo cache (written by check_runs.py)
│   ├── qc_flags.tsv        optional manual QC notes (columns: gsm, flag)
│   └── dup_samples.tsv     optional duplicate samples (columns: sample, reason)
├── ref/                    genome, GTF, STAR index
├── work/<study>/<run>/     per-run intermediate files
└── results/
    ├── gse/<study>/        counts.tsv (gene × sample), samples.tsv, runs.tsv, strand.tsv, strand_runs.tsv, logs/
    └── final/              counts_matrix.tsv.gz, samples_meta.tsv, build_log.md
```

`gse` is the study accession (GEO series, or SRA/ENA project when there is no series).
A folder `<study>_add` holds further samples of `<study>` and is reported under the original study name.

## Run list included in this repository (`metadata/`)

- `runs.csv`: the 8,174 runs considered (346 study entries, 4 of them `_add` folders). Six runs of GSE69077 are also listed under its
  SuperSeries GSE81496; `build_matrix.py` keeps each sample once.
- `exclude_manual.tsv`: 535 manual decisions: 514 exclusions (non-Illumina platform, other species,
  not RNA-seq, polysome libraries, abnormal read statistics) and 21 runs explicitly allowed.
  Together with the automatic rules in `check_runs.py`, 574 runs are excluded and 7,600 runs enter the final matrix.

Copy `metadata/` to `$WORK/metadata/` to reproduce the dataset.
`run_info.tsv` (NCBI cache) is not included; `check_runs.py` queries NCBI and writes it.

## Usage

```bash
export WORK=/path/to/work_root
export RNASEQ_ENV=/path/to/conda/env      # optional, if the tools are not on PATH
export THREADS=16

bash pipeline/build_index.sh                            # once
echo GSE102950 > studies.txt                            # one study per line
nohup bash pipeline/run_batch.sh studies.txt > batch.log 2>&1 &
python -I pipeline/build_matrix.py                      # after all studies are done
```

- Re-running skips runs and studies that are already finished.
- Several `run_batch.sh` can run in parallel on different study lists (never the same study twice).
- `run_batch.sh` deletes large intermediate files (.sra, FASTQ, BAM) once a run's counts pass the checks in
  `cleanup_sample.sh`; set `CLEANUP=0` to keep them (files are then only listed in `delete_list.txt`).
- Failed studies are listed in `$WORK/work/batch_failed.txt`; runs held back from cleanup in
  `work/<study>/cleanup_hold.txt`.

## Scripts (`pipeline/`)

| Script | What it does |
|---|---|
| `config.sh` | shared settings (paths, reference, threads) |
| `build_index.sh` | STAR index |
| `run_batch.sh` | process a list of studies, downloading ahead |
| `run_study.sh` | one study: all runs → per-run strand → merged counts → tidy tables |
| `run_sample.sh` | one run: download → fastp → STAR → featureCounts |
| `fetch.sh` | download one run and verify the read count |
| `chunk_dl.sh` | manual helper: download a large file in 100 MB pieces and check md5 |
| `count_sample.sh` | featureCounts with -s 0/1/2 |
| `cleanup_sample.sh` | delete intermediates after checks |
| `check_runs.py` | per-run filter |
| `infer_strand.py` | per-run strandedness |
| `merge_counts.py` | merge per-run counts, each with its own strand |
| `tidy_counts.py` | per-study `counts.tsv`, `samples.tsv`, `runs.tsv` |
| `build_matrix.py` | final matrix and sample table |
| `compare_original.py` | validation against an original author count table |

## Validation

On GSE212019 the heat/control log2 fold changes from this pipeline agreed with those from the authors'
count table (Pearson r = 0.997 for both genotypes, wild type and hd2b hd2c; 12 of 12 samples matched their own author column; `compare_original.py`).
