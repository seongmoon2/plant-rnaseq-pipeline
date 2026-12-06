#!/usr/bin/env python3
"""Infer library strandedness of each run from STAR ReadsPerGene.out.tab.
Columns of that file: gene, unstranded, read 1 on the gene strand (forward), read 1 on the opposite strand (reverse).
Rule (a common rule of thumb, not taken from a publication): forward fraction > 0.8 -> -s 1,
< 0.2 -> -s 2, 0.4-0.6 -> -s 0 (unstranded), anything else -> ambiguous (counted as -s 0 by merge_counts.py).
Only runs listed in <study work dir>/srr.txt are used (excluded runs may still have folders).
Usage: python -I infer_strand.py <study work dir>   (prints a TSV to stdout)"""
import os
import sys

d = sys.argv[1]
use = set(open(os.path.join(d, "srr.txt")).read().split())
for f in sorted(os.path.join(d, r, "ReadsPerGene.out.tab") for r in use):
    if not os.path.exists(f):
        continue
    s1 = s2 = 0
    for line in open(f):
        if line.startswith("N_"):
            continue
        _, _, a, b = line.split()
        s1 += int(a)
        s2 += int(b)
    frac = s1 / (s1 + s2) if s1 + s2 else float("nan")
    call = ("1(forward)" if frac > 0.8 else "2(reverse)" if frac < 0.2
            else "0(unstranded)" if 0.4 <= frac <= 0.6 else "ambiguous")
    print(f"{f.split(os.sep)[-2]}\tstrand1={s1}\tstrand2={s2}\tfrac1={frac:.3f}\t-> -s {call}")
