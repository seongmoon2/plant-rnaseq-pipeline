#!/usr/bin/env python3
"""Combine the per-study run counts into one final matrix.
Input:  results/gse/<study>/counts_featureCounts.txt (one column per run, per-run strand) and runs.tsv (run -> GSM, QC)
        metadata/exclude_manual.tsv (manual exclusions; category 'allow' = use)
        [optional] metadata/dup_samples.tsv - samples with identical content (columns sample, reason); flagged only
Output (results/final/):
  counts_matrix.tsv.gz : gene x sample raw counts (rows Geneid, columns = GSM/SRX/ERX/DRX). Excluded runs are left out;
                         runs of the same sample are summed
  samples_meta.tsv     : one row per sample: study, runs, layout, strand, read numbers, QC, flags
  build_log.md         : summary numbers
Rules:
  - excluded run: exclude_manual.tsv (category not 'allow') or the 'exclude' column of runs.tsv
  - a folder <study>_add holds more samples of <study> -> reported under the original study name (counts are not added)
  - a sample present in two studies (e.g. a SuperSeries and its SubSeries) is kept once, from the first study;
    the other study goes into 'also_in'
  - low QC (assigned < 5M or uniquely mapped < 50%) and duplicates are **flagged, not removed**; the decision is left
    to the downstream analysis
Usage: WORK=<root> python -I build_matrix.py"""
import glob
import os
import re

import pandas as pd

WORK = os.environ["WORK"]
RES = f"{WORK}/results/gse"
OUT = f"{WORK}/results/final"
QC_MIN_ASSIGNED, QC_MIN_UNIQ = 5_000_000, 50.0
RUN_RE = re.compile(r"((?:SRR|ERR|DRR)\d+)")

man = pd.read_csv(f"{WORK}/metadata/exclude_manual.tsv", sep="\t", dtype=str)
man_ex = dict(zip(man.loc[man.category != "allow", "run"], man.loc[man.category != "allow", "category"]))
dup_f = f"{WORK}/metadata/dup_samples.tsv"
dups = pd.read_csv(dup_f, sep="\t", dtype=str).set_index("sample")["reason"].to_dict() if os.path.exists(dup_f) else {}

genes = None
cols, meta, seen = {}, [], {}
n_run_total = n_run_ex = 0
for d in sorted(glob.glob(f"{RES}/*/")):
    study_dir = os.path.basename(d.rstrip("/"))
    fc = f"{d}counts_featureCounts.txt"
    if not os.path.exists(fc):
        continue
    study = study_dir[:-4] if study_dir.endswith("_add") else study_dir
    runs = pd.read_csv(f"{d}runs.tsv", sep="\t", dtype=str).set_index("srr")
    for c in ["gsm", "exclude", "stress", "layout", "strand", "reads_raw", "star_input", "uniq_pct"]:
        if c not in runs.columns:
            runs[c] = None
    m = pd.read_csv(fc, sep="\t", comment="#", index_col=0)
    m = m.drop(columns=["Chr", "Start", "End", "Strand", "Length"])
    m.columns = [RUN_RE.search(c).group(1) for c in m.columns]
    if genes is None:
        genes = m.index
    assert m.index.equals(genes), f"gene order differs: {study_dir}"
    for run in m.columns:
        n_run_total += 1
        r = runs.loc[run] if run in runs.index else None
        why = man_ex.get(run) or (r["exclude"] if r is not None and isinstance(r["exclude"], str) and r["exclude"] else None)
        if why:
            n_run_ex += 1
            continue
        gsm = r["gsm"] if r is not None and isinstance(r["gsm"], str) else run
        key = gsm
        if key in seen and seen[key]["study"] != study:
            seen[key]["also_in"].add(study)
            continue
        if key not in seen:
            seen[key] = {"study": study, "study_dir": [study_dir], "runs": [], "also_in": set(), "rows": []}
            cols[key] = m[run].astype("int64")
        else:
            cols[key] = cols[key] + m[run].astype("int64")
            if study_dir not in seen[key]["study_dir"]:
                seen[key]["study_dir"].append(study_dir)
        seen[key]["runs"].append(run)
        seen[key]["rows"].append(r)

for s, v in seen.items():
    rows = [r for r in v["rows"] if r is not None]
    num = lambda c: pd.to_numeric(pd.Series([r[c] for r in rows]), errors="coerce")
    assigned = int(cols[s].sum())
    uniq = float((num("uniq_pct") * num("star_input")).sum() / num("star_input").sum()) if rows else float("nan")
    first = rows[0] if rows else {}
    qc_low = assigned < QC_MIN_ASSIGNED or uniq < QC_MIN_UNIQ
    meta.append({
        "sample": s, "study": v["study"], "study_dir": ";".join(v["study_dir"]), "also_in": ";".join(sorted(v["also_in"])),
        "runs": ";".join(v["runs"]), "n_runs": len(v["runs"]),
        "stress_survey": first.get("stress", ""),
        "layout": ";".join(sorted({r["layout"] for r in rows if isinstance(r["layout"], str)})),
        "strand": ";".join(sorted({str(r["strand"]) for r in rows})),
        "reads_raw": int(num("reads_raw").sum()), "assigned": assigned,
        "uniq_pct": round(uniq, 2), "assigned_pct": round(100 * assigned / num("star_input").sum(), 2) if rows else None,
        "qc_low": qc_low, "dup": s in dups, "dup_reason": dups.get(s, ""),
    })

os.makedirs(OUT, exist_ok=True)
meta = pd.DataFrame(meta).sort_values(["study", "sample"])
mat = pd.DataFrame(cols, index=genes)[meta["sample"].tolist()]
mat.index.name = "Geneid"
mat.to_csv(f"{OUT}/counts_matrix.tsv.gz", sep="\t", compression="gzip")
meta.to_csv(f"{OUT}/samples_meta.tsv", sep="\t", index=False)

by = meta["stress_survey"].value_counts()
log = [
    f"Created: {pd.Timestamp.now():%Y-%m-%d}", "", "# Final matrix build log (written by build_matrix.py)", "",
    f"- genes {mat.shape[0]:,} x samples {mat.shape[1]:,} - studies {meta.study.nunique()}",
    f"- runs: total {n_run_total:,} - excluded {n_run_ex:,} - used {int(meta.n_runs.sum()):,}",
    f"- samples present in two studies: {int((meta.also_in != '').sum())} (kept from the first study only)",
    f"- flags (not removed): low QC {int(meta.qc_low.sum())} (assigned < {QC_MIN_ASSIGNED/1e6:.0f}M or uniquely mapped "
    f"< {QC_MIN_UNIQ:.0f}%) - duplicates {int(meta.dup.sum())}"
    + ("" if dups else " (no duplicate list: metadata/dup_samples.tsv)"),
    f"- samples with neither flag: {int((~meta.qc_low & ~meta.dup).sum()):,}", "",
    "stress (run-list annotation, not final labels): " + " - ".join(f"{k} {v:,}" for k, v in by.head(8).items()),
]
open(f"{OUT}/build_log.md", "w", encoding="utf-8").write("\n".join(log) + "\n")
print("\n".join(log))
