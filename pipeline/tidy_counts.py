#!/usr/bin/env python3
"""Turn one study's merged counts into easy-to-use tables.
  counts.tsv  : gene x sample (GSM) raw counts. Runs of the same sample are summed; excluded runs are left out.
                Columns: Geneid, Length, samples...
  samples.tsv : one row per sample: study, runs, layout, strand, read numbers, mapping rate, assignment rate, exclusion
  runs.tsv    : the same per run
The merged counts_featureCounts.txt is left unchanged.
Excluded runs (check_runs.py: other species, index runs, manual exclusions) stay in samples.tsv / runs.tsv with the
reason in the 'exclude' column. qc_flag = metadata/qc_flags.tsv (columns gsm, flag; optional, set by a person).
Run -> sample (GSM) and 'stress' come from metadata/runs.csv (columns run_accession, gse, gsm, stress);
a run missing there keeps its run accession as the sample name.
Usage: python -I tidy_counts.py <study work dir> <study results dir> <study>"""
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_runs

out_dir, res_dir, study = sys.argv[1:4]
WORK = os.environ["WORK"]

meta = {}
rl = pd.read_csv(f"{WORK}/metadata/runs.csv", dtype=str, keep_default_na=False)
if "stress" not in rl.columns:
    rl["stress"] = ""
for r in rl[rl.gse == study].itertuples():
    meta[r.run_accession] = dict(gsm=r.gsm, stress=r.stress)

m = pd.read_csv(f"{res_dir}/counts_featureCounts.txt", sep="\t", comment="#", index_col=0)
length = m["Length"]
c = m.iloc[:, 5:]
c.columns = [p.rstrip("/").split("/")[-2] for p in c.columns]  # .../<run>/Aligned.out.bam -> run
strand = open(f"{res_dir}/strand_call.txt").read().strip().split("=")[-1]
_sr = f"{res_dir}/strand_runs.tsv"  # per-run strand written by merge_counts.py
strand_of = pd.read_csv(_sr, sep="\t", dtype=str).set_index("run").strand.to_dict() if os.path.exists(_sr) else {}


def star(srr):
    d = {}
    for line in open(f"{out_dir}/{srr}/Log.final.out"):
        if "|" in line:
            k, v = line.split("|", 1)
            d[k.strip()] = v.strip()
    return d


runs = []
for srr in c.columns:
    s = star(srr)
    fp = json.load(open(f"{out_dir}/{srr}/fastp.json"))
    # run.log is appended across attempts: use the last layout line only (as count_sample.sh does)
    lay = [l for l in open(f"{out_dir}/{srr}/run.log") if "layout:" in l]
    md = meta.get(srr, dict(gsm=srr, stress=""))
    runs.append(dict(
        srr=srr, gsm=md["gsm"], gse=study, stress=md["stress"],
        layout="paired" if lay and "layout: paired" in lay[-1] else "single", strand=strand_of.get(srr, strand),
        reads_raw=fp["summary"]["before_filtering"]["total_reads"],
        reads_after_fastp=fp["summary"]["after_filtering"]["total_reads"],
        star_input=int(s["Number of input reads"]),
        uniq_pct=float(s["Uniquely mapped reads %"].rstrip("%")),
        multi_pct=float(s["% of reads mapped to multiple loci"].rstrip("%")),
        assigned=int(c[srr].sum()),
    ))
runs = pd.DataFrame(runs)
runs["assigned_pct_of_star_input"] = (runs.assigned / runs.star_input * 100).round(2)
info, man = check_runs.load_info(), check_runs.manual()


def excl(srr):
    try:
        return check_runs.verdict(srr, info, man) or ""
    except KeyError:
        return ""


runs["exclude"] = runs.srr.map(excl)
qc = f"{WORK}/metadata/qc_flags.tsv"
qc = pd.read_csv(qc, sep="\t").groupby("gsm").flag.agg("; ".join) if os.path.exists(qc) else pd.Series(dtype=str)
runs["qc_flag"] = runs.gsm.map(qc).fillna("")

keep = runs[runs.exclude == ""]
g = c[keep.srr].T.groupby(keep.set_index("srr").gsm).sum().T  # sum runs per sample (excluded runs left out)
g = g[[x for x in dict.fromkeys(keep.gsm)]]
pd.concat([length, g], axis=1).to_csv(f"{res_dir}/counts.tsv", sep="\t")


def per_gsm(runs):
    agg = runs.groupby("gsm", sort=False).agg(
        gse=("gse", "first"), runs=("srr", ";".join), stress=("stress", "first"),
        layout=("layout", "first"), strand=("strand", "first"), reads_raw=("reads_raw", "sum"),
        star_input=("star_input", "sum"), assigned=("assigned", "sum"),
        exclude=("exclude", lambda x: "; ".join(dict.fromkeys(v for v in x if v))), qc_flag=("qc_flag", "first"))
    w = runs.groupby("gsm", sort=False).apply(lambda d: pd.Series(dict(
        uniq_pct=round((d.uniq_pct * d.star_input).sum() / d.star_input.sum(), 2),
        multi_pct=round((d.multi_pct * d.star_input).sum() / d.star_input.sum(), 2))), include_groups=False)
    agg = agg.join(w)
    agg["assigned_pct_of_star_input"] = (agg.assigned / agg.star_input * 100).round(2)
    return agg


# Used samples first, then excluded runs per sample (a sample with only some runs excluded gets two rows)
agg = pd.concat([per_gsm(keep)] + ([per_gsm(runs[runs.exclude != ""])] if (runs.exclude != "").any() else []))
agg.to_csv(f"{res_dir}/samples.tsv", sep="\t")
runs.to_csv(f"{res_dir}/runs.tsv", sep="\t", index=False)
print(f"tidy {study}: {g.shape[0]} genes x {g.shape[1]} samples ({len(keep)} runs used, {len(runs) - len(keep)} excluded)")
