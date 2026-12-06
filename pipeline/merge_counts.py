#!/usr/bin/env python3
"""Merge the per-run featureCounts tables of one study, each run with its own strand setting.
Why per run: a single study-level (majority) strand setting gave near-zero counts for runs of the opposite
strandedness, and half the reads for unstranded runs counted as stranded, in studies that mix library types.
Strand: the per-run call in strand.tsv (infer_strand.py output); 'ambiguous' -> 0 (unstranded).
Output: <output> (featureCounts layout: Geneid, Chr, Start, End, Strand, Length, one column per run) + <output>.summary
        + strand_runs.tsv in the same folder (run, strand used, raw call)
Usage: python -I merge_counts.py <study work dir> <strand.tsv> <output counts_featureCounts.txt>"""
import os
import re
import sys

import pandas as pd

out_dir, strand_tsv, out_f = sys.argv[1:4]
call = {}
for line in open(strand_tsv):
    f = line.rstrip("\n").split("\t")
    m = re.search(r"-s (\S+)", f[-1])
    if m:
        s = m.group(1)
        call[f[0]] = (s[0] if s[0] in "012" else "0", f[-1])
srrs = open(os.path.join(out_dir, "srr.txt")).read().split()
miss = [x for x in srrs if x not in call]
if miss:
    sys.exit(f"runs missing from strand.tsv: {' '.join(miss)}")
cols, summ, ann, rows = [], [], None, []
for srr in srrs:
    s, raw = call[srr]
    f = os.path.join(out_dir, srr, f"fc_s{s}.txt")
    d = pd.read_csv(f, sep="\t", comment="#", index_col=0)
    if ann is None:
        ann = d.iloc[:, :5]
    elif not d.index.equals(ann.index):
        sys.exit(f"{srr}: gene order differs (was the GTF changed?)")
    # column name = <study work dir>/<run>/Aligned.out.bam, as featureCounts names it
    cols.append(d.iloc[:, 5].rename(os.path.join(out_dir, srr, "Aligned.out.bam")))
    summ.append(pd.read_csv(f + ".summary", sep="\t", index_col=0).iloc[:, 0].rename(cols[-1].name))
    rows.append(dict(run=srr, strand=s, call=raw.replace("-> ", "")))
with open(out_f, "w") as fh:
    fh.write("# merged by merge_counts.py - per-run strand (strand_runs.tsv)\n")
    pd.concat([ann] + cols, axis=1).to_csv(fh, sep="\t")
pd.concat(summ, axis=1).to_csv(out_f + ".summary", sep="\t")
pd.DataFrame(rows).to_csv(os.path.join(os.path.dirname(out_f), "strand_runs.tsv"), sep="\t", index=False)
n = pd.Series([r["strand"] for r in rows]).value_counts().to_dict()
print(f"merged {len(cols)} runs, {len(ann)} genes, per-run strand {n}")
