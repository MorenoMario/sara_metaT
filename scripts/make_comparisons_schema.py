#!/usr/bin/env python3
"""Esquema de las comparaciones de DESeq2 (hospedero) con las preguntas que responde cada una.
Lee colData.tsv y DEG_summary.tsv; escribe results/tables/06_tablas_legibles/Esquema_comparaciones.svg
Uso: python3 -I scripts/make_comparisons_schema.py
"""
import csv
from pathlib import Path
from html import escape

P = Path("/home/mmoreno/Usandizaga_metaT/results/tables")
OUT = P / "06_tablas_legibles" / "Esquema_comparaciones.svg"
OUT.parent.mkdir(parents=True, exist_ok=True)


def tsv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


meta = tsv(P / "02_DESeq2_host" / "colData.tsv")
deg = {r["contrast"]: int(r["any_fdr05"]) for r in tsv(P / "02_DESeq2_host" / "DEG_summary.tsv")}


def n_lrt(f):
    return sum(1 for r in tsv(P / "02_DESeq2_host" / f) if r["padj"] not in ("", "NA") and float(r["padj"]) < 0.05)


lrt1, lrt2 = n_lrt("LRT_any_treatment_effect_DESeq2_results.tsv"), n_lrt("LRT_3way_interaction_DESeq2_results.tsv")
grp = {}
for s in meta:
    grp.setdefault(s["group"], []).append(s["sample_id"])
fmt = lambda n: f"{n:,}".replace(",", ".")

# colores (claros, legibles impresos)
C_BOX = {"C": ("#EEF5FB", "#3A78B5", "#0C447C"), "I": ("#FCEDE8", "#C0532E", "#712B13")}
A_COL, B_COL, C_COL = "#C0532E", "#5B4FB8", "#0F6E56"
W, H = 1500, 1060
o = []
add = o.append
add(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
    'font-family="Helvetica, Arial, sans-serif">')
add('<defs>'
    + "".join(f'<marker id="m{n}" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" '
              f'orient="auto-start-reverse"><path d="M1 1L9 5L1 9z" fill="{c}"/></marker>'
              for n, c in (("A", A_COL), ("B", B_COL)))
    + '</defs>')
add(f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>')


def text(x, y, s, size=15, weight="normal", fill="#222", anchor="start", italic=False):
    st = ' font-style="italic"' if italic else ""
    add(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
        f'text-anchor="{anchor}"{st}>{escape(s)}</text>')


text(W / 2, 42, "Comparaciones de expresión diferencial del hospedero (Gracilaria chilensis) y la pregunta que responde cada una",
     22, "bold", anchor="middle")
text(W / 2, 70, "Cada caja es un grupo de muestras (números = muestras Usand). Las flechas son las comparaciones; "
     "el número junto a cada una es la cantidad de genes que cambian (FDR < 0,05).", 15, fill="#555", anchor="middle")

PH = [("F", "HEMBRA (gametofito femenino, n)"), ("M", "MACHO (gametofito masculino, n)"), ("T", "TETRASPOROFITO (2n)")]
num = {"A": {("F", "R"): 1, ("F", "S"): 2, ("M", "R"): 3, ("M", "S"): 4, ("T", "R"): 5, ("T", "S"): 6},
       "B": {("F", "C"): 1, ("F", "I"): 2, ("M", "C"): 3, ("M", "I"): 4, ("T", "C"): 5, ("T", "I"): 6},
       "C": {"F": 1, "M": 2, "T": 3}}
BW, BH = 170, 78
for i, (ph, title) in enumerate(PH):
    x0, y0 = 35 + i * 485, 100
    add(f'<rect x="{x0}" y="{y0}" width="465" height="560" rx="14" fill="#FAFAF7" stroke="#B4B2A9" stroke-width="1"/>')
    text(x0 + 232, y0 + 32, title, 17, "bold", anchor="middle")
    text(x0 + 135, y0 + 62, "CONTROL", 13, "bold", "#0C447C", "middle")
    text(x0 + 375, y0 + 62, "INFECTADO", 13, "bold", "#712B13", "middle")
    cols = {"C": x0 + 50, "I": x0 + 290}
    rows = {"S": y0 + 80, "R": y0 + 300}
    for pt, ptl in (("S", "Sensible"), ("R", "Resistente")):
        for tr, trl in (("C", "Control"), ("I", "Infectado")):
            g = f"{ph}_{pt}_{tr}"
            fill, stroke, tc = C_BOX[tr]
            x, y = cols[tr], rows[pt]
            add(f'<rect x="{x}" y="{y}" width="{BW}" height="{BH}" rx="8" fill="{fill}" stroke="{stroke}" stroke-width="1.2"/>')
            text(x + BW / 2, y + 24, f"{ptl} · {trl}", 15, "bold", tc, "middle")
            text(x + BW / 2, y + 46, ", ".join(grp[g]), 14, fill=tc, anchor="middle")
            text(x + BW / 2, y + 66, f"n = {len(grp[g])}" + ("  (falta réplica 1)" if len(grp[g]) < 3 else ""), 12, fill=tc, anchor="middle")
    # A: flechas horizontales Control -> Infectado
    for pt, ptl in (("S", "sensible"), ("R", "resistente")):
        y = rows[pt] + BH / 2; k = num["A"][(ph, pt)]
        add(f'<line x1="{cols["C"] + BW + 4}" y1="{y}" x2="{cols["I"] - 6}" y2="{y}" stroke="{A_COL}" stroke-width="2.5" marker-end="url(#mA)"/>')
        text(x0 + 255, y - 10, f"A{k}", 15, "bold", A_COL, "middle")
        text(x0 + 255, y + 22, fmt(deg[f"A_{ph}_{pt}_IvsC"]) + " genes", 12, fill=A_COL, anchor="middle")
    # B: flechas verticales S <-> R
    for tr in ("C", "I"):
        x = cols[tr] + BW / 2; k = num["B"][(ph, tr)]
        add(f'<line x1="{x}" y1="{rows["S"] + BH + 6}" x2="{x}" y2="{rows["R"] - 6}" stroke="{B_COL}" stroke-width="2.5" '
            'marker-start="url(#mB)" marker-end="url(#mB)" stroke-dasharray="7 4"/>')
        dx, anc = (12, "start") if tr == "C" else (-12, "end")
        text(x + dx, rows["S"] + BH + 62, f"B{k}", 15, "bold", B_COL, anc)
        text(x + dx, rows["S"] + BH + 80, fmt(deg[f"B_{ph}_{tr}_SvsR"]) + " genes", 12, fill=B_COL, anchor=anc)
    # C: interacción
    k = num["C"][ph]; yc = y0 + 410
    add(f'<rect x="{x0 + 20}" y="{yc}" width="425" height="130" rx="10" fill="#E1F5EE" stroke="{C_COL}" stroke-width="1.2"/>')
    text(x0 + 35, yc + 26, f"C{k} · Interacción: ¿la infección afecta distinto a S que a R?", 14, "bold", C_COL)
    text(x0 + 35, yc + 50, f"= (cambio A{num['A'][(ph, 'S')]} en Sensible) − (cambio A{num['A'][(ph, 'R')]} en Resistente)", 14, fill="#085041")
    text(x0 + 35, yc + 72, f"Usa las 4 cajas de la fase ({sum(len(grp[f'{ph}_{a}_{b}']) for a in 'SR' for b in 'CI')} muestras).", 13, fill="#085041")
    text(x0 + 35, yc + 100, f"Resultado: {fmt(deg[f'C_{ph}_interaction'])} genes", 15, "bold", C_COL)
    text(x0 + 35, yc + 120, "(si es 0: S y R responden igual a la infección)" if deg[f"C_{ph}_interaction"] == 0
         else "(pocos genes: S y R responden casi igual)", 12, fill="#085041", italic=True)

# Leyenda / preguntas
y = 690
add(f'<rect x="35" y="{y}" width="1430" height="345" rx="14" fill="#FFFFFF" stroke="#B4B2A9" stroke-width="1"/>')
text(55, y + 32, "Qué pregunta responde cada tipo de comparación", 18, "bold")
rowsL = [
    (A_COL, "A1–A6", "Flecha horizontal (Control → Infectado), en un mismo fenotipo y fase.",
     "¿Qué genes cambian con la infección?  log2 positivo = sube en infectado; negativo = baja (reprimido)."),
    (B_COL, "B1–B6", "Flecha vertical punteada (Sensible ↔ Resistente), en un mismo tratamiento y fase.",
     "¿En qué se diferencian las cepas? En Control: diferencia basal. En Infectado: diferencia bajo infección. log2 + = más alto en Sensible."),
    (C_COL, "C1–C3", "Compara las dos flechas A de una fase (la de arriba menos la de abajo).",
     "¿El fenotipo cambia la RESPUESTA a la infección? Es la prueba directa de 'resistente responde distinto que sensible'."),
    ("#444441", "LRT1", f"Prueba global con las 35 muestras ({fmt(lrt1)} genes).",
     "¿El gen responde a la infección en AL MENOS UNO de los 6 grupos? (dice si hay efecto, no dónde ni cuánto)."),
    ("#444441", "LRT2", f"Prueba global con las 35 muestras ({fmt(lrt2)} genes).",
     "¿La respuesta a la infección depende a la vez de la fase Y del fenotipo? (interacción triple)."),
]
for j, (col, lab, how, q) in enumerate(rowsL):
    yy = y + 70 + j * 52
    add(f'<rect x="55" y="{yy - 18}" width="80" height="28" rx="6" fill="{col}"/>')
    text(95, yy + 1, lab, 15, "bold", "#FFFFFF", "middle")
    text(150, yy - 2, how, 14, fill="#444")
    text(150, yy + 18, q, 14, "bold", col if col != "#444441" else "#222")
text(55, y + 330, "Notas: n = 3 por grupo salvo Macho Sensible Control (n = 2). Todas las Resistentes son de Caleta Lenga y las "
     "Sensibles de Niebla/Corral (fenotipo y cepa no se separan). El modelo DESeq2 se ajusta con las 35 muestras.", 12.5, fill="#555")
add("</svg>")
OUT.write_text("\n".join(o), encoding="utf-8")
print("Escrito", OUT)
