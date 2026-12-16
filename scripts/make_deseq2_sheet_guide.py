#!/usr/bin/env python3
"""Genera results/tables/02_DESeq2_host/LEEME_hojas_y_muestras.txt:
guía de cada hoja de DESeq2_host.xlsx con las muestras exactas que entran en cada comparación.
Lee colData.tsv, DEG_summary.tsv, TIN_sensitivity/sensitivity_TIN_summary.tsv y los LRT.
Uso: python3 -I scripts/make_deseq2_sheet_guide.py
"""
import csv
from pathlib import Path

D = Path("/home/mmoreno/Usandizaga_metaT/results/tables/02_DESeq2_host")
OUT = D / "LEEME_hojas_y_muestras.txt"

PHASE = {"F": "Gametofito femenino (haploide)", "M": "Gametofito masculino (haploide)",
         "T": "Tetrasporofito (diploide)"}
PHEN = {"S": "Sensible", "R": "Resistente"}
TRT = {"C": "Control", "I": "Infectado"}


def read_tsv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


samples = read_tsv(D / "colData.tsv")
groups = {}
for s in samples:
    groups.setdefault(s["group"], []).append(s)
summ = {r["contrast"]: r for r in read_tsv(D / "DEG_summary.tsv")}
tin = {r["contrast"]: r for r in read_tsv(D / "TIN_sensitivity" / "sensitivity_TIN_summary.tsv")}


def n_sig(fname):
    rows = read_tsv(D / fname)
    return sum(1 for r in rows if r["padj"] not in ("NA", "") and float(r["padj"]) < 0.05), len(rows)


def fmt_rqn(x):
    return "NA (falló FA)" if x in ("NA", "") else x


def group_block(g, label):
    ph, pt, tr = g.split("_")
    ss = groups.get(g, [])
    lines = [f"    {label}: {g} = {PHASE[ph]} · {PHEN[pt]} · {TRT[tr]}  (n = {len(ss)})"]
    for s in ss:
        lines.append(f"        - {s['sample']:<9} réplica {s['bio_replicate']}  cepa {s['strain_origin']:<13}"
                     f" RQN {fmt_rqn(s['RQN']):<14} TIN {float(s['TIN']):.1f}")
    return lines


def ids(g):
    return ", ".join(s["sample_id"] for s in groups.get(g, []))


L = []
W = L.append
W("=" * 100)
W("GUÍA DE HOJAS Y MUESTRAS — DESeq2_host.xlsx  (carpeta 02_DESeq2_host/)")
W("Proyecto: metatranscriptómica Gracilaria chilensis (hospedero) × Acrochaetium humile (epífito)")
W("Generado por scripts/make_deseq2_sheet_guide.py a partir de colData.tsv y DEG_summary.tsv")
W("=" * 100)
W("")
W("1. CÓMO SE CONSTRUYEN LAS COMPARACIONES")
W("-" * 100)
W("""Modelo DESeq2: ~ 0 + group  (12 grupos = fase × fenotipo × tratamiento; modelo de medias por celda).
Conteos: Salmon (índice dual Gchi + Ahum) -> tximport; solo genes del hospedero (Gchi), 7.567 genes
probados tras el filtro de expresión.

IMPORTANTE: el modelo se ajusta UNA vez con las 35 muestras. Todas las muestras contribuyen a la
normalización (size factors) y a la estimación de la dispersión de cada gen, pero cada contraste
compara SOLO las medias de los grupos indicados abajo. Por eso, aunque un contraste "use" 6 muestras,
su significancia se apoya en la variabilidad estimada con las 35.

Nombre de hoja = FAMILIA _ FASE _ GRUPO FIJO _ COMPARACIÓN
  Familia A  : efecto de la infección (Infectado vs Control) dentro de fase × fenotipo   (6 hojas)
  Familia B  : diferencia entre fenotipos (Sensible vs Resistente) dentro de fase × tratamiento (6 hojas)
  Familia C  : interacción (I−C)_S − (I−C)_R dentro de cada fase: ¿responde distinto S que R? (3 hojas)
  LRT        : pruebas globales de razón de verosimilitud (2 hojas)
  DEG_summary: conteo de genes significativos por contraste (1 hoja)
Fases: F = gametofito femenino · M = gametofito masculino · T = tetrasporofito
Fenotipo: S = Sensible · R = Resistente      Tratamiento: C = Control · I = Infectado

Signo del log2FoldChange (lado "+" vs lado "−" de cada contraste):
  A_*_IvsC        : + = más expresado en INFECTADO   ; − = más expresado en CONTROL (reprimido por infección)
  B_*_SvsR        : + = más expresado en SENSIBLE    ; − = más expresado en RESISTENTE
  C_*_interaction : + = la infección sube el gen más en S que en R (o lo baja menos en S que en R)

Columnas de cada hoja de contraste:
  gene                 ID del gen (Gchi|GchilNNNN)
  baseMean             media de conteos normalizados en las 35 muestras
  log2FoldChange       cambio log2 (MLE, sin contraer): 1 = doble, −1 = mitad
  lfcSE                error estándar del log2FoldChange
  stat                 estadístico de Wald
  pvalue               valor p sin corregir
  padj                 valor p ajustado Benjamini-Hochberg (FDR) dentro del contraste; DEG si padj < 0,05
                       (NA = gen excluido por filtrado independiente o por outlier de Cook)
  log2FoldChange_ashr  log2FC contraído con ashr (más conservador en genes poco expresados) -> el que conviene reportar
  Preferred_name ... CAZyme_dbCAN   anotación funcional (eggNOG-mapper, Pfam, dbCAN)

OJO: las hojas del Excel (A_*, B_*, C_*, LRT_*) contienen SOLO los genes con padj < 0,05.
La tabla completa (los 7.567 genes, incluidos los no significativos) está en los TSV de esta carpeta:
  <hoja>_DESeq2_results.tsv  = todos los genes probados
  <hoja>_DEG_padj05.tsv      = solo genes con padj < 0,05 (= contenido de la hoja del Excel)
""")

W("2. MUESTRAS POR GRUPO (35 en total)")
W("-" * 100)
for ph in "FMT":
    for pt in "SR":
        for tr in "CI":
            g = f"{ph}_{pt}_{tr}"
            L.extend(group_block(g, "Grupo"))
W("")
W("Notas sobre las muestras:")
W("  · M_S_C (machos sensibles control) tiene n = 2 (Usand64, Usand65); no hay réplica 1 (la muestra 63 no se")
W("    secuenció por ARN degradado, RQN 1,4 en el informe UNAB). Los contrastes que usan este grupo (A_M_S_IvsC, B_M_C_SvsR, C_M_interaction)")
W("    tienen menos potencia.")
W("  · Usand72 y Usand73 (M_R_C): falló la carga en FragmentAnalyzer, no tienen RQN; sí tienen TIN y se")
W("    incluyeron en todos los análisis.")
W("  · Las infectadas F (S y R) y T sensibles tienen RQN bajo (3,0–4,3), pero TIN alto (85–95): el ARN de")
W("    los transcritos mapeados está íntegro. Ver la sensibilidad a TIN más abajo.")
W("  · Cepa (strain_origin): los Resistentes son todos de Caleta Lenga; los Sensibles son de Niebla y Corral.")
W("    Por lo tanto 'fenotipo' y 'origen de la cepa' están confundidos y no se pueden separar.")
W("")

W("3. DETALLE HOJA POR HOJA")
W("-" * 100)
k = 0


def deg_line(nm):
    s = summ[nm]
    t = f"    Resultado: {s['any_fdr05']} genes con padj < 0,05  (de ellos, |log2FC_ashr| > 1: {s['up']} arriba, {s['down']} abajo)"
    return t


for ph in "FMT":
    for pt in "RS":
        nm = f"A_{ph}_{pt}_IvsC"
        k += 1
        gi, gc = f"{ph}_{pt}_I", f"{ph}_{pt}_C"
        W(f"[{k:02d}] Hoja {nm}")
        W(f"    Pregunta: ¿qué genes cambian con la infección en {PHASE[ph].lower()} {PHEN[pt].lower()}?")
        W(f"    Contraste: media({gi}) − media({gc})")
        L.extend(group_block(gi, "Lado + "))
        L.extend(group_block(gc, "Lado − "))
        W(f"    Muestras usadas: {len(groups[gi]) + len(groups[gc])}  (IDs {ids(gi)} vs {ids(gc)})")
        W(deg_line(nm))
        t = tin.get(nm)
        if t:
            W(f"    Sensibilidad TIN (mismo contraste + TIN como covariable): {t['DEG_TIN']} DEG; "
              f"{t['overlap']} compartidos con el análisis base; r(log2FC) = {float(t['cor_log2FC']):.2f}")
            W(f"      -> tabla: TIN_sensitivity/{nm}_TINadj_DESeq2_results.tsv")
        W("")

for ph in "FMT":
    for tr in "CI":
        nm = f"B_{ph}_{tr}_SvsR"
        k += 1
        gs, gr = f"{ph}_S_{tr}", f"{ph}_R_{tr}"
        W(f"[{k:02d}] Hoja {nm}")
        W(f"    Pregunta: ¿qué genes difieren entre Sensible y Resistente en {PHASE[ph].lower()} {TRT[tr].lower()}?")
        if tr == "C":
            W("    (diferencia basal entre cepas/fenotipos, sin epífito)")
        else:
            W("    (diferencia entre fenotipos bajo infección)")
        W(f"    Contraste: media({gs}) − media({gr})")
        L.extend(group_block(gs, "Lado + "))
        L.extend(group_block(gr, "Lado − "))
        W(f"    Muestras usadas: {len(groups[gs]) + len(groups[gr])}  (IDs {ids(gs)} vs {ids(gr)})")
        W(deg_line(nm))
        W("")

for ph in "FMT":
    nm = f"C_{ph}_interaction"
    k += 1
    W(f"[{k:02d}] Hoja {nm}")
    W(f"    Pregunta: en {PHASE[ph].lower()}, ¿la respuesta a la infección difiere entre Sensible y Resistente?")
    W(f"    Contraste: [media({ph}_S_I) − media({ph}_S_C)] − [media({ph}_R_I) − media({ph}_R_C)]")
    W("    Es la diferencia entre las hojas A_%s_S_IvsC y A_%s_R_IvsC, probada formalmente." % (ph, ph))
    n = 0
    for g, lab in ((f"{ph}_S_I", "S infectado  (+)"), (f"{ph}_S_C", "S control    (−)"),
                   (f"{ph}_R_I", "R infectado  (−)"), (f"{ph}_R_C", "R control    (+)")):
        L.extend(group_block(g, lab))
        n += len(groups[g])
    W(f"    Muestras usadas: {n} (los 4 grupos de la fase)")
    W(deg_line(nm))
    W("")

k += 1
n, tot = n_sig("LRT_any_treatment_effect_DESeq2_results.tsv")
W(f"[{k:02d}] Hoja LRT_any_treatment_effect")
W("    Pregunta: ¿qué genes responden a la infección en AL MENOS UN grupo (cualquier fase o fenotipo)?")
W("    Modelo completo: ~ phase * phenotype * treatment   vs   reducido: ~ phase * phenotype")
W("    (se eliminan el tratamiento y todas sus interacciones)")
W("    Muestras usadas: las 35.")
W(f"    Resultado: {n} de {tot} genes con padj < 0,05.")
W("    Ojo: en una LRT el padj es lo interpretable. La columna log2FoldChange corresponde solo al último")
W("    coeficiente del modelo completo (un término de interacción) y NO resume el efecto de la infección.")
W("    Para el tamaño/dirección del efecto, mirar las hojas A_*.")
W("")
k += 1
n, tot = n_sig("LRT_3way_interaction_DESeq2_results.tsv")
W(f"[{k:02d}] Hoja LRT_3way_interaction")
W("    Pregunta: ¿hay genes cuya respuesta a la infección depende a la vez de la fase Y del fenotipo?")
W("    (análogo al término F de 3 vías del ANOVA del manuscrito)")
W("    Modelo completo: ~ phase * phenotype * treatment   vs   reducido: ~ (phase + phenotype + treatment)^2")
W("    Muestras usadas: las 35.")
W(f"    Resultado: {n} de {tot} genes con padj < 0,05.")
W("    Misma advertencia sobre la columna log2FoldChange que en la hoja anterior.")
W("")
k += 1
W(f"[{k:02d}] Hoja DEG_summary")
W("    Una fila por contraste (A, B, C):")
W("      any_fdr05 = genes con padj < 0,05 (sin umbral de magnitud)")
W("      up        = padj < 0,05 y log2FoldChange_ashr >  1 (más del doble en el lado +)")
W("      down      = padj < 0,05 y log2FoldChange_ashr < −1 (menos de la mitad en el lado +)")
W("    Por eso up + down suele ser bastante menor que any_fdr05.")
W("")
W("4. RESUMEN RÁPIDO")
W("-" * 100)
W(f"    {'Hoja':<28}{'Lado +':<12}{'Lado −':<22}{'n muestras':<12}{'padj<0,05':>10}")
for nm, r in summ.items():
    fam = nm[0]
    ph = nm.split("_")[1]
    if fam == "A":
        pt = nm.split("_")[2]
        plus, minus = [f"{ph}_{pt}_I"], [f"{ph}_{pt}_C"]
    elif fam == "B":
        tr = nm.split("_")[2]
        plus, minus = [f"{ph}_S_{tr}"], [f"{ph}_R_{tr}"]
    else:
        plus, minus = [f"{ph}_S_I", f"{ph}_R_C"], [f"{ph}_S_C", f"{ph}_R_I"]
    nn = sum(len(groups[g]) for g in plus + minus)
    W(f"    {nm:<28}{'+'.join(plus):<12}{'+'.join(minus):<22}{nn:<12}{r['any_fdr05']:>10}")
for f, lab in (("LRT_any_treatment_effect_DESeq2_results.tsv", "LRT_any_treatment_effect"),
               ("LRT_3way_interaction_DESeq2_results.tsv", "LRT_3way_interaction")):
    n, _ = n_sig(f)
    W(f"    {lab:<28}{'(global)':<12}{'':<22}{35:<12}{n:>10}")
W("")
W("Otros archivos de la carpeta:")
W("  colData.tsv                      metadatos de las 35 muestras tal como entraron a DESeq2 (incluye RQN y TIN)")
W("  counts_raw_filtered.tsv          conteos estimados (tximport) de los genes probados")
W("  counts_normalized.tsv            conteos normalizados por DESeq2")
W("  normalization_factors_tximport.tsv  factores de normalización gen × muestra (tximport, longitud + profundidad)")
W("  vst_blind.tsv                    expresión transformada (VST, blind) usada en el PCA")
W("  PCA_vst_top1000.tsv              coordenadas PCA (1.000 genes más variables)")
W("  all_contrasts_log2FC_padj_wide.tsv  log2FoldChange (sin contraer) y padj de los 15 contrastes en una sola tabla ancha")
W("  TIN_sensitivity/                 familia A reajustada con TIN como covariable")

OUT.write_text("\n".join(L) + "\n", encoding="utf-8")
print(f"Escrito {OUT} ({len(L)} líneas)")
