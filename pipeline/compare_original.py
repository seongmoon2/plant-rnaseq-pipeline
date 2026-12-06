#!/usr/bin/env python3
"""Compare our counts with the original authors' count table for the same samples (validation).
Usage: python -I compare_original.py <counts_featureCounts.txt> <authors' counts.txt> <samples.csv> <output tsv>
samples.csv columns: gsm, srr, label (heat/control), genotype. Its row order must equal the column order of the
authors' table (check this by hand for each series).
Reports per sample: Spearman on raw counts, Pearson on log counts, and whether the most similar authors' column
(centred log-CPM) is the sample's own column; then heat/control log2FC agreement per genotype."""
import sys

import numpy as np
import pandas as pd

ours_f, orig_f, samples_f, out_f = sys.argv[1:5]
ours = pd.read_csv(ours_f, sep="\t", comment="#", index_col=0).iloc[:, 5:]
ours.columns = [c.split("/")[-2] for c in ours.columns]  # .../<run>/Aligned.out.bam -> run
orig = pd.read_csv(orig_f, sep="\t", index_col=0)
smp = pd.read_csv(samples_f)
smp["orig_col"] = orig.columns[: len(smp)]

genes = ours.index.intersection(orig.index)
rows = []
for _, r in smp.iterrows():
    a, b = ours.loc[genes, r.srr], orig.loc[genes, r.orig_col]
    keep = (a > 0) | (b > 0)
    rows.append({
        "gsm": r.gsm, "srr": r.srr, "orig_col": r.orig_col, "label": r.label,
        "ours_total": int(ours[r.srr].sum()), "orig_total": int(orig[r.orig_col].sum()),
        "spearman": a[keep].rank().corr(b[keep].rank()),
        "pearson_log": np.corrcoef(np.log1p(a), np.log1p(b))[0, 1],
    })
res = pd.DataFrame(rows)


# Sample swap check: for each of our samples, the most similar authors' column (should be its own).
# log of raw counts pulls matches toward shallow columns -> CPM, expressed genes only, and centre each gene
# so that sample-specific differences rather than the shared expression profile drive the match.
def cpm(m):
    return m / m.sum() * 1e6


ca, cb = cpm(ours.loc[genes, smp.srr]), cpm(orig.loc[genes, smp.orig_col])
k = (ca.mean(axis=1) >= 10) & (cb.mean(axis=1) >= 10)
za, zb = np.log2(ca[k] + 1), np.log2(cb[k] + 1)
za, zb = za.sub(za.mean(axis=1), axis=0), zb.sub(zb.mean(axis=1), axis=0)
cc = pd.DataFrame(np.corrcoef(za.T.values, zb.T.values)[: len(smp), len(smp):],
                  index=smp.srr, columns=smp.orig_col)
res["self_centered_r"] = [cc.loc[s, o] for s, o in zip(smp.srr, smp.orig_col)]
res["best_orig_col"] = cc.idxmax(axis=1).values
res["self_is_best"] = res.best_orig_col == res.orig_col
res.to_csv(out_f, sep="\t", index=False)
print(f"genes ours={len(ours)} orig={len(orig)} shared={len(genes)}")
print(res.to_string(index=False))

# heat vs control log2FC agreement per genotype (mean CPM; genes with mean CPM >= 10 on both sides)
co, cr = cpm(ours.loc[genes, smp.srr]), cpm(orig.loc[genes, smp.orig_col])
for g, s in smp.groupby("genotype"):
    h, c = s[s.label == "heat"], s[s.label == "control"]
    fo = np.log2((co[h.srr].mean(axis=1) + 1) / (co[c.srr].mean(axis=1) + 1))
    fr = np.log2((cr[h.orig_col].mean(axis=1) + 1) / (cr[c.orig_col].mean(axis=1) + 1))
    k = (co[s.srr].mean(axis=1) >= 10) & (cr[s.orig_col].mean(axis=1) >= 10)
    print(f"[{g}] heat/control log2FC  genes={k.sum()}  pearson={np.corrcoef(fo[k], fr[k])[0,1]:.3f}"
          f"  spearman={fo[k].rank().corr(fr[k].rank()):.3f}")
