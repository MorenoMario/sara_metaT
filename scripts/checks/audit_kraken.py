#!/usr/bin/env python3
"""Auditoría Kraken2/Bracken: % de géneros sospechosos por muestra en rRNA y mRNA."""
from pathlib import Path
import csv
P = Path("/home/mmoreno/Usandizaga_metaT"); T = P / "results/09_taxonomy"
meta = {r["sample"]: r["group"] for r in csv.DictReader(open(P / "config/samples.tsv"), delimiter="\t")}
def rep(f):
    d = {}
    for l in open(f):
        a = l.rstrip("\n").split("\t")
        d[(a[3], a[5].strip())] = float(a[0])
    return d
print("sample\tgroup\trRNA_U%\trRNA_Bact%\trRNA_Euk%\trRNA_Klebsiella%\trRNA_Endomicrobium%\tmRNA_Bact%\tmRNA_Klebsiella%\tmRNA_Cobetia%")
for s in meta:
    r, m = rep(T / f"rrna/{s}.k2report"), rep(T / f"mrna/{s}.k2report")
    g = lambda d, k, n: d.get((k, n), 0.0)
    print(f"{s}\t{meta[s]}\t{g(r,'U','unclassified'):.1f}\t{g(r,'D','Bacteria'):.1f}\t{g(r,'D','Eukaryota'):.1f}\t"
          f"{g(r,'G','Klebsiella'):.1f}\t{g(r,'G','Endomicrobium'):.1f}\t{g(m,'D','Bacteria'):.1f}\t{g(m,'G','Klebsiella'):.2f}\t{g(m,'G','Cobetia'):.2f}")
