#!/usr/bin/env python3
"""Genera docs/RESULTS.md a partir de results/tables/ (salida de scripts/R/30_export_tables.R).
Uso: python3 -I scripts/make_results_md.py   (lectura de tablas pequeñas; no requiere Slurm)"""
import csv, math, statistics as st, collections, re, os, glob

P = "/home/mmoreno/Usandizaga_metaT"
T = f"{P}/results/tables"
R = f"{P}/results"


def rd(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def num(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def f(x, d=2, pct=False):
    v = num(x)
    if v is None:
        return "–"
    if pct:
        v *= 100
    s = f"{v:,.{d}f}"
    return s.replace(",", "X").replace(".", ",").replace("X", ".")


def p_fmt(x):
    v = num(x)
    if v is None:
        return "–"
    return f"{v:.1e}".replace(".", ",") if v < 0.001 else f(v, 3)


def table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c).replace("|", "\\|") for c in r) + " |" for r in rows]
    return "\n".join(out)


def gname(r):
    n = (r.get("Preferred_name") or "").strip()
    d = (r.get("Description") or "").strip()
    if n in ("", "NA"):
        n = ""
    if d in ("", "NA"):
        d = ""
    d = d[:70] + ("…" if len(d) > 70 else "")
    return (f"*{n}* — {d}" if n else d) or "sin anotación"


L = []
add = L.append
add("# Resultados — metatranscriptómica *Gracilaria chilensis* × *Acrochaetium humile*\n")
add("Documento generado automáticamente por `scripts/make_results_md.py` a partir de `results/tables/` "
    "(salida de `scripts/R/30_export_tables.R`). Métodos en [METHODS.md](METHODS.md); registro de decisiones en "
    "[ANALYSIS_LOG.md](ANALYSIS_LOG.md); auditoría en [AUDITORIA.md](AUDITORIA.md).\n")
add("**Abreviaturas.** Fases: F = gametofito femenino, M = gametofito masculino, T = tetrasporofito. "
    "Fenotipo: S = sensible, R = resistente. Tratamiento: C = control, I = infectado (inoculado con *A. humile*). "
    "FDR = Benjamini–Hochberg. NES = puntuación de enriquecimiento normalizada (fgsea; negativo = reprimido en el "
    "primer término del contraste respecto del segundo, p.ej. I < C).\n")

# ------------------------------------------------------------------ 1. QC
qc = rd(f"{T}/01_QC/sample_QC_summary.tsv")
qc.sort(key=lambda r: int(r["sample_id"]))
add("## 1. Control de calidad por muestra\n")
rows = []
for r in qc:
    rows.append([r["sample"], r["phase"], r["phenotype"][0], r["treatment"][0], f(r["RQN"], 1),
                 f(num(r["reads_raw"]) / 2e6, 1), f(r["pct_retained"], 1), f(r["q30_trimmed"], 1, pct=True),
                 f(r["pct_rRNA"], 1), f(r["pct_host"], 1), f(r["pct_epi"], 2), f(r["pct_unassigned"], 1),
                 f(r["TIN_median"], 1), f(r["epiphyte_load"], 2, pct=True)])
add(table(["Muestra", "Fase", "Fen.", "Trat.", "RQN", "Pares crudos (M)", "% retenido fastp", "% Q30 tras recorte",
           "% rRNA", "% hospedero", "% epífito", "% sin asignar", "TIN mediano", "Carga epífito (%)"], rows))
tot = sum(num(r["reads_raw"]) for r in qc) / 2
add(f"\nTotal: {f(tot/1e6,1)} M de pares (35 muestras). % hospedero, % epífito y % sin asignar se calculan sobre "
    "las lecturas no ribosomales procesadas por Salmon. La carga del epífito usa solo genes específicos de *A. humile* "
    "(ausentes en controles).\n")

# ------------------------------------------------------------------ 2. DESeq2 hospedero
add("## 2. Expresión diferencial del hospedero (DESeq2)\n")
add("Modelo de medias por celda `~ 0 + group` (12 grupos). Genes analizados: 7.567 (≥ 10 lecturas en ≥ 3 muestras). "
    "DEG = FDR < 0,05; ↑/↓ = además |log2FC contraído (ashr)| > 1.\n")
ds = rd(f"{T}/02_DESeq2_host/DEG_summary.tsv")
sens = {r["contrast"]: r for r in rd(f"{T}/02_DESeq2_host/TIN_sensitivity/sensitivity_TIN_summary.tsv")}
desc = {"A": "I vs C", "B": "S vs R", "C": "(I−C)S − (I−C)R"}
rows = []
for r in ds:
    c = r["contrast"]; s = sens.get(c)
    rows.append([f"`{c}`", desc[c[0]], r["any_fdr05"], r["up"], r["down"],
                 s["DEG_TIN"] if s else "", s["overlap"] if s else "", f(s["cor_log2FC"], 2) if s else ""])
add(table(["Contraste", "Comparación", "DEG (FDR < 0,05)", "↑", "↓", "DEG con TIN", "Solapamiento", "r log2FC (con/sin TIN)"], rows))
add("")
for nm, lab in [("LRT_any_treatment_effect", "cualquier efecto del tratamiento (completo vs `~ fase * fenotipo`)"),
                ("LRT_3way_interaction", "interacción triple fase × fenotipo × tratamiento")]:
    x = rd(f"{T}/02_DESeq2_host/{nm}_DESeq2_results.tsv")
    n = sum(1 for r in x if (num(r["padj"]) or 1) < 0.05)
    add(f"- **LRT, {lab}:** {n} genes con FDR < 0,05.")
add("")
x = [r for r in rd(f"{T}/02_DESeq2_host/LRT_3way_interaction_DESeq2_results.tsv") if (num(r["padj"]) or 1) < 0.05]
add("**Genes con interacción triple significativa**\n")
add(table(["Gen", "baseMean", "padj", "Anotación"], [[r["gene"], f(r["baseMean"], 0), p_fmt(r["padj"]), gname(r)] for r in x]))
add("")

# Top genes por contraste
add("### 2.1 Genes principales por contraste\n")
add("Hasta 10 genes inducidos y 10 reprimidos por contraste (FDR < 0,05, ordenados por log2FC contraído). "
    "Listas completas en `results/tables/02_DESeq2_host/<contraste>_DEG_padj05.tsv`.\n")
for fpath in sorted(glob.glob(f"{T}/02_DESeq2_host/*_DEG_padj05.tsv")):
    c = os.path.basename(fpath).replace("_DEG_padj05.tsv", "")
    x = rd(fpath)
    if not x:
        continue
    add(f"<details><summary><b>{c}</b> — {len(x)} DEG</summary>\n")
    for lab, sel in [("Inducidos", sorted([r for r in x if num(r["log2FoldChange_ashr"]) > 0], key=lambda r: -num(r["log2FoldChange_ashr"]))[:10]),
                     ("Reprimidos", sorted([r for r in x if num(r["log2FoldChange_ashr"]) < 0], key=lambda r: num(r["log2FoldChange_ashr"]))[:10])]:
        if sel:
            add(f"\n**{lab}**\n")
            add(table(["Gen", "log2FC (ashr)", "padj", "Anotación"],
                      [[r["gene"], f(r["log2FoldChange_ashr"], 2), p_fmt(r["padj"]), gname(r)] for r in sel]))
    add("\n</details>\n")

# PCA
pca = rd(f"{T}/02_DESeq2_host/PCA_vst_top1000.tsv")
add("### 2.2 PCA (vst, 1.000 genes más variables)\n")
grp = collections.defaultdict(list)
for r in pca:
    grp[(r["phase"], r["phenotype"][0], r["treatment"][0])].append((num(r["PC1"]), num(r["PC2"])))
add(table(["Fase", "Fen.", "Trat.", "PC1 medio", "PC2 medio"],
          [[k[0], k[1], k[2], f(st.mean(v[0] for v in vs), 1), f(st.mean(v[1] for v in vs), 1)] for k, vs in sorted(grp.items())]))
add("\nPC1 separa infectados de controles en F y T (los machos infectados quedan junto a los controles); PC2 separa "
    "S (positivo) de R (negativo) en todas las fases, eje que coincide con el origen geográfico de las cepas. "
    "Figura: `results/21_DE_host/pca_vst.pdf`.\n")

# ------------------------------------------------------------------ 3. Conjuntos y rutas
add("## 3. Conjuntos de genes y rutas (fgsea)\n")
fg = rd(f"{T}/04_genesets_pathways/fgsea_curated_all_contrasts.tsv")
sets = sorted({r["pathway"] for r in fg}); cons = sorted({r["contrast"] for r in fg})
size = {r["pathway"]: r["size"] for r in fg}
idx = {(r["pathway"], r["contrast"]): r for r in fg}
add("### 3.1 Conjuntos curados ligados a las hipótesis (NES; Holm dentro de cada familia de contrastes)\n")
add("`*` p_Holm < 0,05; `**` < 0,01; `***` < 0,001.\n")
def star(p):
    v = num(p)
    return "" if v is None or v >= 0.05 else ("***" if v < 0.001 else "**" if v < 0.01 else "*")
rows = []
for c in cons:
    rows.append([f"`{c}`"] + [(f(idx[(s, c)]["NES"], 2) + star(idx[(s, c)]["p_holm"])) if (s, c) in idx else "–" for s in sets])
add(table(["Contraste"] + [f"{s} (n={size[s]})" for s in sets], rows))
add("\nComposición de cada conjunto (dominios Pfam) en METHODS.md §2.6.6; genes miembros con su log2FC/padj en todos "
    "los contrastes en `results/tables/04_genesets_pathways/curated_sets_genes_by_contrast.tsv`.\n")

# genes clave de ROS scavenging
cg = rd(f"{T}/04_genesets_pathways/curated_sets_genes_by_contrast.tsv")
A = [c for c in cons if c.startswith("A_")]
add("### 3.2 Genes de eliminación de ROS con respuesta a la infección\n")
add("Genes del conjunto `ROS_scavenging` con FDR < 0,05 en al menos un contraste I vs C (log2FC; `·` = no significativo).\n")
rows = []
for r in cg:
    if r["set"] != "ROS_scavenging":
        continue
    sig = [c for c in A if (num(r.get(f"padj_{c}")) or 1) < 0.05]
    if not sig:
        continue
    rows.append([r["gene"], gname(r)] + [(f(r[f"log2FoldChange_{c}"], 1) if c in sig else "·") for c in A])
rows.sort(key=lambda x: sum(1 for v in x[2:] if v != "·"), reverse=True)
add(table(["Gen", "Anotación"] + [c.replace("_IvsC", "").replace("A_", "") for c in A], rows))
add("")

for lib, k in [("KEGG", 8), ("GO", 8)]:
    x = rd(f"{T}/04_genesets_pathways/fgsea_{lib}_all_contrasts.tsv")
    add(f"### 3.{3 if lib=='KEGG' else 4} {lib}: términos principales por contraste (FDR < 0,05)\n")
    add(f"Hasta {k} términos por contraste ordenados por padj. Tabla completa: `fgsea_{lib}_all_contrasts.tsv`.\n")
    by = collections.defaultdict(list)
    for r in x:
        if (num(r["padj"]) or 1) < 0.05:
            by[r["contrast"]].append(r)
    for c in cons:
        s = sorted(by.get(c, []), key=lambda r: num(r["padj"]))
        if not s:
            continue
        add(f"<details><summary><b>{c}</b> — {len(s)} términos</summary>\n")
        add(table(["ID", "Término", "NES", "padj", "n"],
                  [[r["pathway"], (r["term_name"] if r["term_name"] not in ("", "NA") else "–"), f(r["NES"], 2), p_fmt(r["padj"]), r["size"]] for r in s[:k]]))
        add("\n</details>\n")

# ------------------------------------------------------------------ 4. Epífito
add("## 4. Epífito (*A. humile*)\n")
ld = rd(f"{T}/03_epiphyte/epiphyte_load_per_sample.tsv")
add("### 4.1 Carga de infección (genes específicos del epífito)\n")
g = collections.defaultdict(list)
for r in ld:
    if r["treatment"] == "Infected":
        g[(r["phase"], r["phenotype"])].append(num(r["load"]) * 100)
add(table(["Fase", "Fenotipo", "n", "Carga media (%)", "Rango (%)"],
          [[k[0], k[1], len(v), f(st.mean(v), 2), f"{f(min(v),2)}–{f(max(v),2)}"] for k, v in sorted(g.items())]))
ctrl = [num(r["epi_reads"]) for r in ld if r["treatment"] == "Control"]
add(f"\nControles: {int(sum(1 for v in ctrl if v == 0))} de {len(ctrl)} con 0 lecturas de genes específicos "
    f"(máx. {int(max(ctrl))}).\n")
em = rd(f"{T}/03_epiphyte/load_S_vs_R_by_phase_emmeans.tsv")
add("**GLM cuasibinomial `carga ~ fase * fenotipo` (infectados, n = 18):** fase F = 3,17, p = 0,079; fenotipo F = 1,31, "
    "p = 0,27; fase × fenotipo F = 0,61, p = 0,56.\n")
add(table(["Fase", "Odds ratio S/R", "IC 95 %", "p", "p Holm (3 fases)"],
          [[r["phase"], f(r["odds.ratio"], 2), f"{f(r['asymp.LCL'],2)}–{f(r['asymp.UCL'],2)}", p_fmt(r["p.value"]),
            p_fmt(r["p.value_holm_across_phases"])] for r in em]))
add("")
add("### 4.2 Expresión del epífito sobre hospederos S vs R\n")
rows = []
for fp in sorted(glob.glob(f"{T}/03_epiphyte/Ahum_*_onS_vs_onR_DESeq2_results.tsv")):
    x = rd(fp); ph = os.path.basename(fp).split("_")[1]
    sig = [r for r in x if (num(r["padj"]) or 1) < 0.05]
    rows.append([ph, len(x), len(sig), "; ".join(f"{r['gene']} ({f(r['log2FoldChange'],1)}; {gname(r)})" for r in sig) or "–"])
add(table(["Fase", "Genes analizados", "FDR < 0,05", "Genes"], rows))
cz = rd(f"{T}/03_epiphyte/Ahum_CAZymes_agar_cellwall_expression.tsv")
bgd = {r["gene"]: r for r in rd(f"{T}/03_epiphyte/Ahum_gene_background_specificity.tsv")}
for r in cz:
    b = bgd.get(r["gene"], {}); r["cpm_inf"] = num(b.get("mean_cpm_infected")); r["cpm_ctl"] = num(b.get("max_cpm_control")); r["spec"] = b.get("epi_specific", "")
cz.sort(key=lambda r: -(r["cpm_inf"] or 0))
add(f"\n**CAZymes del epífito potencialmente activas sobre la pared/agar** ({len(cz)} genes; dbCAN ≥ 2 herramientas o "
    "sulfatasas). CPM sobre lecturas de hospedero + epífito. «Específico» = sin señal en controles (usable como "
    "marcador del epífito); los no específicos pueden incluir mapeo cruzado con genes del hospedero. La anotación de un gen Trinity reúne la de todos sus ORFs, por eso puede mezclar descripciones. "
    "Las 20 más expresadas en infectados:\n")
add(table(["Gen", "CAZy (dbCAN)", "CPM medio infectados", "CPM máx. controles", "Específico", "Anotación"],
          [[r["gene"], r["CAZyme_dbCAN"] or "–", f(r["cpm_inf"], 2), f(r["cpm_ctl"], 2), "sí" if r["spec"] == "TRUE" else "no", gname(r)] for r in cz[:20]]))
add("")

# ------------------------------------------------------------------ 5. Microbiota
add("## 5. Microbiota del holobionte (Kraken2/Bracken)\n")
add("rRNA → SILVA 138.1; mRNA no asignado por Salmon → core_nt (NCBI). Solo géneros de Bacteria/Archaea, sin "
    "cloroplasto ni mitocondria, presentes en ≥ 3 muestras. **La fracción mRNA (bacterias activas) es la principal**: "
    "la de rRNA está dominada por *Klebsiella* y *Endomicrobium*, géneros implausibles en un alga marina y ausentes "
    "entre los activos (probable contaminación de reactivos o asignación errónea).\n")
meta = {r["sample"]: r for r in qc}
for frac, lab in [("mrna", "mRNA — bacterias activas (core_nt)"), ("rrna", "rRNA — bacterias presentes (SILVA)")]:
    D = f"{T}/05_kraken_bracken/{frac}"
    add(f"### 5.{1 if frac=='mrna' else 2} {lab}\n")
    cl = rd(f"{D}/kraken2_classification_summary.tsv")
    pc = [num(r["pct_classified"]) for r in cl]
    add(f"Lecturas clasificadas por Kraken2: {f(min(pc),1)}–{f(max(pc),1)} % (mediana {f(st.median(pc),1)} %).\n")
    rel = rd(f"{D}/microbiota_genus_relabund_pct.tsv")
    ss = [k for k in rel[0] if k != "genus"]
    mean = {}
    for t in ("Control", "Infected"):
        s2 = [s for s in ss if meta[s]["treatment"] == t]
        mean[t] = {r["genus"]: st.mean(num(r[s]) for s in s2) for r in rel}
    top = sorted(rel, key=lambda r: -(mean["Control"][r["genus"]] + mean["Infected"][r["genus"]]))[:15]
    add(table(["Género", "% medio control", "% medio infectado"],
              [[f"*{r['genus']}*", f(mean['Control'][r['genus']], 1), f(mean['Infected'][r['genus']], 1)] for r in top]))
    al = rd(f"{D}/alpha_diversity_per_sample.tsv")
    h = {t: [num(r["shannon"]) for r in al if r["treatment"] == t] for t in ("Control", "Infected")}
    add(f"\n**Shannon:** control {f(st.mean(h['Control']),2)} ({f(min(h['Control']),2)}–{f(max(h['Control']),2)}); "
        f"infectado {f(st.mean(h['Infected']),2)} ({f(min(h['Infected']),2)}–{f(max(h['Infected']),2)}).\n")
    pm = open(f"{D}/{frac}_permanova.txt").read()
    rows = []
    for line in pm.splitlines():
        m = re.match(r"^(phase|phenotype|treatment|phase:phenotype|phase:treatment|phenotype:treatment|phase:phenotype:treatment|Residual)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s*([\d.]*)\s*([\d.]*)", line)
        if m:
            rows.append([m.group(1), m.group(2), f(m.group(4), 3), f(m.group(5), 2) if m.group(5) else "", f(m.group(6), 4) if m.group(6) else ""])
    add("**PERMANOVA (distancia de Aitchison, términos secuenciales, 9.999 permutaciones)**\n")
    add(table(["Término", "gl", "R²", "F", "p"], rows))
    bd = re.search(r"Groups\s+\d+\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s+\d+\s+([\d.]+)", open(f"{D}/{frac}_betadisper.txt").read())
    if bd:
        add(f"\nHomogeneidad de dispersión (betadisper): F = {f(bd.group(1),2)}, p = {f(bd.group(2),3)}.\n")
    sg = rd(f"{D}/ANCOMBC2_IvsC_significant.tsv")
    add("**ANCOM-BC2, infectado vs control dentro de cada fenotipo (ajustado por fase).** Géneros con q < 0,05, "
        "robustos y que pasan la prueba de sensibilidad; log-FC natural.\n")
    rows = []
    for pt in ("Resistant", "Sensitive"):
        x = [r for r in sg if r["phenotype"] == pt and r["robust"] == "TRUE" and r["passed_ss"] == "TRUE"]
        up = sorted([r for r in x if num(r["lfc_Infected"]) > 0], key=lambda r: -num(r["lfc_Infected"]))
        dn = sorted([r for r in x if num(r["lfc_Infected"]) < 0], key=lambda r: num(r["lfc_Infected"]))
        rows.append([pt, len(up), ", ".join(f"*{r['taxon']}* ({f(r['lfc_Infected'],1)})" for r in up) or "–",
                     len(dn), ", ".join(f"*{r['taxon']}* ({f(r['lfc_Infected'],1)})" for r in dn) or "–"])
    add(table(["Fenotipo", "n ↑", "Aumentan con la infección", "n ↓", "Disminuyen con la infección"], rows))
    add("")

# ------------------------------------------------------------------ 6. Síntesis
add("## 6. Síntesis (preliminar)\n")
add("1. La infección por *A. humile* provoca una respuesta transcripcional amplia del hospedero (45 % de los genes "
    "responden al tratamiento en el LRT), dominada por represión: ribosoma y traducción, cloroplasto/fotosíntesis, "
    "metabolismo del carbono y metabolitos secundarios.\n"
    "2. La maquinaria de eliminación de ROS se reprime con la infección en 5 de 6 grupos fase × fenotipo; la "
    "producción de ROS (NADPH oxidasa), las oxilipinas y la halogenación no cambian.\n"
    "3. Sensibles y resistentes responden casi igual a la infección (familia C: 0–22 genes; interacción triple: 4 "
    "genes). Las diferencias S/R son sobre todo constitutivas y están confundidas con el origen geográfico.\n"
    "4. La carga del epífito tiende a ser mayor en S que en R en las tres fases, sin significación estadística.\n"
    "5. La infección reorganiza la comunidad bacteriana activa: desplaza a *Cobetia* (dominante en controles) y "
    "favorece a Flavobacteriaceae y otros degradadores de polisacáridos; el tratamiento explica ~20 % de la "
    "variación de la comunidad.\n"
    "6. Los gametofitos masculinos responden menos en todos los niveles y podrían constituir un lote técnico aparte "
    "(por confirmar).\n")
add("Advertencias de diseño e interpretación: ver METHODS.md («Design limitations») y AUDITORIA.md §4.\n")

open(f"{P}/docs/RESULTS.md", "w").write("\n".join(L) + "\n")
print("docs/RESULTS.md escrito:", len(L), "bloques")
