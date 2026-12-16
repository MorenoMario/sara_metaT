#!/usr/bin/env python3
"""Auditoría: flujo de lecturas por muestra (fastp -> RiboDetector -> Salmon) y consistencias."""
import json, csv, statistics as st
from pathlib import Path
P = Path("/home/mmoreno/Usandizaga_metaT"); R = P / "results"
samples = [r["sample"] for r in csv.DictReader(open(P/"config/samples.tsv"), delimiter="\t")]
meta = {r["sample"]: r for r in csv.DictReader(open(P/"config/samples.tsv"), delimiter="\t")}
rr = {}
for l in open(R/"rrna_counts.tsv"):
    s, a, b = l.split()[:3]; rr.setdefault(s, []).append((int(a), int(b)))
asg = {r["sample"]: r for r in csv.DictReader(open(R/"20_counts/organism_assignment_summary.tsv"), delimiter="\t")}
rows = []
for s in samples:
    fp = json.load(open(R/f"04_qc/{s}.fastp.json"))["summary"]
    before = fp["before_filtering"]["total_reads"] // 2; after = fp["after_filtering"]["total_reads"] // 2
    mi = json.load(open(R/f"07_salmon/{s}/aux_info/meta_info.json"))
    lf = json.load(open(R/f"07_salmon/{s}/lib_format_counts.json"))
    non, rib = rr[s][-1]
    rows.append(dict(s=s, g=meta[s]["group"], raw=before, trim=after, pct_trim=100*after/before, nonrRNA=non, rRNA=rib,
        sum_ok=(non + rib == after), dup_rr=len(rr[s]), proc=mi["num_processed"], proc_ok=(mi["num_processed"] == non),
        mapped=mi["percent_mapped"], decoy=100*mi.get("num_decoy_fragments", 0)/mi["num_processed"],
        lib=lf["expected_format"], compat=lf["compatible_fragment_ratio"], strand_bias=lf["strand_mapping_bias"],
        host=float(asg[s]["host_reads"]), pct_host=float(asg[s]["pct_host"]), pct_epi=float(asg[s]["pct_epi"])))
h = "sample group raw_pairs trimmed %kept nonrRNA rRNA% sum_ok proc_ok %mapped %decoy lib compat host_reads %host %epi".split()
print("\t".join(h))
for r in rows:
    print("\t".join(map(str, [r["s"], r["g"], r["raw"], r["trim"], f'{r["pct_trim"]:.1f}', r["nonrRNA"],
        f'{100*r["rRNA"]/r["trim"]:.1f}', r["sum_ok"], r["proc_ok"], f'{r["mapped"]:.1f}', f'{r["decoy"]:.1f}', r["lib"],
        f'{r["compat"]:.3f}', int(r["host"]), f'{r["pct_host"]:.1f}', f'{r["pct_epi"]:.2f}'])))
print("\nentradas duplicadas en rrna_counts.tsv:", [r["s"] for r in rows if r["dup_rr"] > 1])
print("fallan suma nonrRNA+rRNA==trimmed:", [r["s"] for r in rows if not r["sum_ok"]])
print("fallan Salmon processed==nonrRNA:", [r["s"] for r in rows if not r["proc_ok"]])
print("library types:", {r["lib"] for r in rows}, " compat min:", min(r["compat"] for r in rows))
hr = [r["host"] for r in rows]; print("host reads: min %d mediana %d max %d (ratio %.1f)" % (min(hr), st.median(hr), max(hr), max(hr)/min(hr)))
