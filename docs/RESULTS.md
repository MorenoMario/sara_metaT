# Resultados — metatranscriptómica *Gracilaria chilensis* × *Acrochaetium humile*

Documento generado automáticamente por `scripts/make_results_md.py` a partir de `results/tables/` (salida de `scripts/R/30_export_tables.R`). Métodos en [METHODS.md](METHODS.md); registro de decisiones en [ANALYSIS_LOG.md](ANALYSIS_LOG.md); auditoría en [AUDITORIA.md](AUDITORIA.md).

**Abreviaturas.** Fases: F = gametofito femenino, M = gametofito masculino, T = tetrasporofito. Fenotipo: S = sensible, R = resistente. Tratamiento: C = control, I = infectado (inoculado con *A. humile*). FDR = Benjamini–Hochberg. NES = puntuación de enriquecimiento normalizada (fgsea; negativo = reprimido en el primer término del contraste respecto del segundo, p.ej. I < C).

## 1. Control de calidad por muestra

| Muestra | Fase | Fen. | Trat. | RQN | Pares crudos (M) | % retenido fastp | % Q30 tras recorte | % rRNA | % hospedero | % epífito | % sin asignar | TIN mediano | Carga epífito (%) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Usand57 | F | S | C | 5,7 | 23,3 | 90,5 | 97,1 | 29,7 | 13,9 | 0,67 | 77,3 | 89,2 | 0,00 |
| Usand58 | F | S | C | 7,4 | 20,8 | 88,2 | 97,0 | 13,9 | 15,0 | 0,77 | 73,0 | 91,6 | 0,00 |
| Usand59 | F | S | C | 6,8 | 16,9 | 91,5 | 97,1 | 10,5 | 14,3 | 0,72 | 71,6 | 92,5 | 0,00 |
| Usand60 | T | S | C | 7,4 | 18,4 | 82,5 | 97,0 | 11,9 | 7,1 | 0,33 | 87,0 | 87,7 | 0,00 |
| Usand61 | T | S | C | 7,2 | 17,8 | 91,3 | 97,0 | 11,0 | 11,4 | 0,55 | 75,9 | 92,6 | 0,00 |
| Usand62 | T | S | C | 6,6 | 19,9 | 81,7 | 97,1 | 27,2 | 14,7 | 0,70 | 74,7 | 89,4 | 0,00 |
| Usand64 | M | S | C | 4,8 | 17,6 | 84,0 | 97,1 | 18,4 | 8,9 | 0,49 | 84,0 | 88,3 | 0,00 |
| Usand65 | M | S | C | 4,7 | 17,6 | 90,2 | 97,0 | 28,6 | 10,8 | 0,53 | 81,0 | 89,4 | 0,00 |
| Usand66 | F | R | C | 5,8 | 25,3 | 90,8 | 97,2 | 52,2 | 9,6 | 0,69 | 82,2 | 83,5 | 0,00 |
| Usand67 | F | R | C | 6,9 | 17,3 | 90,1 | 96,9 | 23,4 | 18,0 | 1,07 | 68,2 | 89,0 | 0,00 |
| Usand68 | F | R | C | 5,6 | 23,9 | 91,9 | 97,2 | 13,1 | 5,6 | 0,33 | 90,1 | 82,4 | 0,00 |
| Usand69 | T | R | C | 7,0 | 19,6 | 79,6 | 97,0 | 20,1 | 21,3 | 1,15 | 64,1 | 89,8 | 0,00 |
| Usand70 | T | R | C | 6,6 | 21,3 | 81,7 | 97,0 | 16,8 | 12,0 | 0,63 | 78,3 | 90,7 | 0,00 |
| Usand71 | T | R | C | 6,8 | 16,1 | 84,1 | 97,1 | 19,0 | 9,7 | 0,53 | 79,7 | 89,4 | 0,00 |
| Usand72 | M | R | C | – | 20,4 | 65,2 | 97,2 | 20,3 | 6,7 | 0,69 | 85,6 | 84,6 | 0,00 |
| Usand73 | M | R | C | – | 14,5 | 89,9 | 97,0 | 55,4 | 14,7 | 0,78 | 74,7 | 82,8 | 0,00 |
| Usand74 | M | R | C | 7,1 | 20,7 | 91,2 | 97,0 | 51,5 | 14,0 | 0,78 | 75,6 | 86,1 | 0,00 |
| Usand76 | F | S | I | 3,0 | 19,7 | 86,6 | 97,1 | 30,6 | 8,6 | 1,15 | 79,8 | 94,0 | 3,70 |
| Usand77 | F | S | I | 3,2 | 17,2 | 90,4 | 97,0 | 16,1 | 10,8 | 1,63 | 75,7 | 93,6 | 5,49 |
| Usand78 | F | S | I | 3,3 | 16,9 | 90,7 | 97,0 | 9,8 | 13,0 | 0,68 | 72,1 | 94,9 | 0,69 |
| Usand79 | F | R | I | 3,2 | 19,0 | 87,9 | 97,1 | 18,5 | 12,4 | 1,12 | 75,2 | 92,4 | 1,92 |
| Usand80 | F | R | I | 3,9 | 18,0 | 90,6 | 97,1 | 15,9 | 7,7 | 0,81 | 82,2 | 93,3 | 2,61 |
| Usand81 | F | R | I | 4,1 | 15,9 | 85,9 | 97,1 | 15,5 | 13,4 | 1,10 | 74,3 | 90,3 | 1,25 |
| Usand82 | T | S | I | 4,3 | 18,0 | 92,2 | 97,1 | 48,5 | 7,9 | 1,07 | 85,3 | 85,3 | 4,08 |
| Usand83 | T | S | I | 3,4 | 31,7 | 84,1 | 97,1 | 48,0 | 10,7 | 1,49 | 79,2 | 90,9 | 3,20 |
| Usand84 | T | S | I | 3,4 | 17,8 | 79,2 | 97,1 | 25,3 | 10,8 | 0,71 | 79,3 | 90,9 | 0,14 |
| Usand85 | T | R | I | 5,8 | 16,4 | 92,8 | 97,1 | 18,8 | 12,0 | 0,95 | 76,6 | 90,5 | 1,32 |
| Usand86 | T | R | I | 6,6 | 20,5 | 87,2 | 97,1 | 18,5 | 11,5 | 1,29 | 77,8 | 90,1 | 2,81 |
| Usand87 | T | R | I | 10,0 | 15,8 | 88,0 | 97,0 | 12,5 | 7,5 | 0,75 | 82,2 | 89,2 | 1,63 |
| Usand103 | M | S | I | 8,2 | 19,0 | 78,5 | 97,0 | 20,9 | 12,6 | 1,04 | 74,4 | 92,5 | 1,68 |
| Usand104 | M | S | I | 9,1 | 12,4 | 90,5 | 96,8 | 13,1 | 18,4 | 1,29 | 64,1 | 91,8 | 1,23 |
| Usand105 | M | S | I | 4,1 | 12,2 | 90,0 | 96,8 | 20,8 | 13,1 | 0,92 | 72,9 | 90,5 | 1,12 |
| Usand106 | M | R | I | 7,2 | 23,0 | 63,7 | 97,1 | 22,4 | 12,7 | 1,15 | 73,6 | 89,4 | 0,47 |
| Usand107 | M | R | I | 9,3 | 17,3 | 79,7 | 96,9 | 13,9 | 15,6 | 1,05 | 68,9 | 92,3 | 0,32 |
| Usand108 | M | R | I | 9,5 | 18,1 | 80,7 | 96,9 | 13,0 | 14,9 | 1,10 | 69,0 | 90,7 | 0,49 |

Total: 660,3 M de pares (35 muestras). % hospedero, % epífito y % sin asignar se calculan sobre las lecturas no ribosomales procesadas por Salmon. La carga del epífito usa solo genes específicos de *A. humile* (ausentes en controles).

## 2. Expresión diferencial del hospedero (DESeq2)

Modelo de medias por celda `~ 0 + group` (12 grupos). Genes analizados: 7.567 (≥ 10 lecturas en ≥ 3 muestras). DEG = FDR < 0,05; ↑/↓ = además |log2FC contraído (ashr)| > 1.

| Contraste | Comparación | DEG (FDR < 0,05) | ↑ | ↓ | DEG con TIN | Solapamiento | r log2FC (con/sin TIN) |
|---|---|---|---|---|---|---|---|
| `A_F_R_IvsC` | I vs C | 1777 | 127 | 466 | 749 | 707 | 0,59 |
| `A_F_S_IvsC` | I vs C | 1254 | 45 | 310 | 964 | 885 | 0,93 |
| `A_M_R_IvsC` | I vs C | 567 | 25 | 96 | 39 | 38 | 0,73 |
| `A_M_S_IvsC` | I vs C | 243 | 27 | 42 | 139 | 128 | 0,93 |
| `A_T_R_IvsC` | I vs C | 830 | 62 | 200 | 847 | 812 | 0,96 |
| `A_T_S_IvsC` | I vs C | 1653 | 111 | 387 | 1636 | 1596 | 0,97 |
| `B_F_C_SvsR` | S vs R | 337 | 35 | 14 |  |  |  |
| `B_F_I_SvsR` | S vs R | 20 | 12 | 4 |  |  |  |
| `B_M_C_SvsR` | S vs R | 633 | 210 | 121 |  |  |  |
| `B_M_I_SvsR` | S vs R | 125 | 44 | 16 |  |  |  |
| `B_T_C_SvsR` | S vs R | 34 | 14 | 11 |  |  |  |
| `B_T_I_SvsR` | S vs R | 131 | 14 | 15 |  |  |  |
| `C_F_interaction` | (I−C)S − (I−C)R | 1 | 1 | 0 |  |  |  |
| `C_M_interaction` | (I−C)S − (I−C)R | 22 | 14 | 6 |  |  |  |
| `C_T_interaction` | (I−C)S − (I−C)R | 0 | 0 | 0 |  |  |  |

- **LRT, cualquier efecto del tratamiento (completo vs `~ fase * fenotipo`):** 3424 genes con FDR < 0,05.
- **LRT, interacción triple fase × fenotipo × tratamiento:** 4 genes con FDR < 0,05.

**Genes con interacción triple significativa**

| Gen | baseMean | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil6300 | 30 | 0,005 | sin anotación |
| Gchi\|Gchil563 | 168 | 0,025 | ZIP Zinc transporter family protein |
| Gchi\|Gchil4310 | 30 | 0,037 | sin anotación |
| Gchi\|Gchil4867 | 43 | 0,046 | sin anotación |

### 2.1 Genes principales por contraste

Hasta 10 genes inducidos y 10 reprimidos por contraste (FDR < 0,05, ordenados por log2FC contraído). Listas completas en `results/tables/02_DESeq2_host/<contraste>_DEG_padj05.tsv`.

<details><summary><b>A_F_R_IvsC</b> — 1777 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil3712 | 10,14 | 2,3e-06 | *Trx-f* — cell redox homeostasis |
| Gchi\|Gchil9493 | 2,37 | 5,0e-11 | sin anotación |
| Gchi\|Gchil4832 | 1,95 | 4,6e-07 | *UGDH1* — UDP-glucose 6-dehydrogenase activity |
| Gchi\|Gchil8598 | 1,87 | 6,1e-07 | sin anotación |
| Gchi\|Gchil6733 | 1,76 | 1,5e-06 | sin anotación |
| Gchi\|Gchil10169 | 1,75 | 6,5e-04 | sin anotación |
| Gchi\|Gchil8628 | 1,72 | 2,6e-06 | sin anotación |
| Gchi\|Gchil2694 | 1,72 | 3,2e-04 | sin anotación |
| Gchi\|Gchil7331 | 1,69 | 3,8e-11 | FAD binding |
| Gchi\|Gchil2499 | 1,68 | 4,0e-04 | ATPase activity, coupled to transmembrane movement of substances |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil899 | -22,60 | 1,1e-17 | sin anotación |
| Gchi\|Gchil3150 | -3,94 | 2,0e-26 | O-methyltransferase activity |
| Gchi\|Gchil1542 | -3,70 | 6,1e-42 | regulation of tocopherol cyclase activity |
| Gchi\|Gchil8678 | -3,67 | 1,4e-29 | Ankyrin repeats (many copies) |
| Gchi\|Gchil7569 | -3,47 | 2,3e-19 | reveille |
| Gchi\|Gchil1828 | -3,14 | 1,7e-36 | ATPase activity, coupled to transmembrane movement of substances |
| Gchi\|Gchil3435 | -3,05 | 1,1e-15 | sin anotación |
| Gchi\|Gchil9259 | -3,00 | 2,8e-20 | transcription, DNA-templated |
| Gchi\|Gchil5237 | -2,94 | 3,5e-13 | Beta-lactamase superfamily domain |
| Gchi\|Gchil6295 | -2,92 | 1,5e-14 | *TMEM189* — B domain of TMEM189, localisation domain |

</details>

<details><summary><b>A_F_S_IvsC</b> — 1254 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil6388 | 2,61 | 4,0e-06 | sin anotación |
| Gchi\|Gchil1791 | 1,63 | 1,0e-05 | acetylglucosaminyltransferase activity |
| Gchi\|Gchil2694 | 1,56 | 4,8e-04 | sin anotación |
| Gchi\|Gchil6387 | 1,50 | 5,3e-04 | sin anotación |
| Gchi\|Gchil8598 | 1,44 | 6,3e-05 | sin anotación |
| Gchi\|Gchil1849 | 1,33 | 0,002 | sin anotación |
| Gchi\|Gchil5253 | 1,32 | 1,2e-04 | sin anotación |
| Gchi\|Gchil4086 | 1,31 | 4,0e-05 | sin anotación |
| Gchi\|Gchil6390 | 1,27 | 8,8e-05 | sin anotación |
| Gchi\|Gchil1529 | 1,25 | 6,0e-04 | *DHAR1* — glutathione S-transferase |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil4007 | -3,93 | 2,0e-22 | two-component response regulator |
| Gchi\|Gchil8678 | -3,77 | 1,1e-29 | Ankyrin repeats (many copies) |
| Gchi\|Gchil5237 | -3,60 | 1,5e-18 | Beta-lactamase superfamily domain |
| Gchi\|Gchil9259 | -3,35 | 2,0e-24 | transcription, DNA-templated |
| Gchi\|Gchil1542 | -3,18 | 1,8e-31 | regulation of tocopherol cyclase activity |
| Gchi\|Gchil3150 | -3,16 | 5,4e-17 | O-methyltransferase activity |
| Gchi\|Gchil7569 | -3,15 | 5,8e-16 | reveille |
| Gchi\|Gchil1828 | -3,04 | 1,7e-33 | ATPase activity, coupled to transmembrane movement of substances |
| Gchi\|Gchil7135 | -2,99 | 6,7e-17 | *GCLC* — glutamate-cysteine ligase activity |
| Gchi\|Gchil4277 | -2,91 | 1,6e-28 | regulation of endocannabinoid signaling pathway |

</details>

<details><summary><b>A_M_R_IvsC</b> — 567 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil7697 | 1,87 | 0,003 | sin anotación |
| Gchi\|Gchil6746 | 1,59 | 3,6e-09 | *DLD* — dihydrolipoyl dehydrogenase activity |
| Gchi\|Gchil3799 | 1,50 | 8,5e-07 | ATPase activity, coupled to transmembrane movement of substances |
| Gchi\|Gchil3101 | 1,46 | 2,9e-04 | sin anotación |
| Gchi\|Gchil1537 | 1,38 | 0,004 | sin anotación |
| Gchi\|Gchil1699 | 1,34 | 5,2e-04 | sin anotación |
| Gchi\|Gchil4824 | 1,21 | 1,6e-04 | Domain of unknown function (DUF1995) |
| Gchi\|Gchil1058 | 1,21 | 0,002 | sin anotación |
| Gchi\|Gchil9283 | 1,19 | 0,005 | Chlorophyll A-B binding protein |
| Gchi\|Gchil8642 | 1,18 | 6,2e-06 | 4Fe-4S single cluster domain of Ferredoxin I |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil895 | -26,24 | 4,3e-21 | sin anotación |
| Gchi\|Gchil1052 | -4,82 | 3,6e-09 | calcium ion binding |
| Gchi\|Gchil8703 | -4,79 | 7,1e-05 | sin anotación |
| Gchi\|Gchil1048 | -4,17 | 8,0e-06 | calcium ion binding |
| Gchi\|Gchil333 | -3,82 | 3,0e-04 | Belongs to the peptidase C1 family |
| Gchi\|Gchil2281 | -3,39 | 1,4e-04 | sin anotación |
| Gchi\|Gchil3213 | -3,07 | 3,7e-05 | sin anotación |
| Gchi\|Gchil2274 | -3,00 | 2,2e-04 | sin anotación |
| Gchi\|Gchil8320 | -2,93 | 1,4e-04 | sin anotación |
| Gchi\|Gchil2903 | -2,70 | 1,4e-04 | sin anotación |

</details>

<details><summary><b>A_M_S_IvsC</b> — 243 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil9060 | 22,91 | 7,4e-08 | protein ubiquitination |
| Gchi\|Gchil4022 | 20,29 | 4,0e-11 | *SUP35* — cytoplasmic translational termination |
| Gchi\|Gchil879 | 4,05 | 6,2e-07 | *NRT2.2* — cellular response to nitrate |
| Gchi\|Gchil5900 | 2,62 | 7,7e-08 | sin anotación |
| Gchi\|Gchil7078 | 2,22 | 3,6e-06 | *NIA1* — Nitrate reductase is a key enzyme involved in the first step of nitrat… |
| Gchi\|Gchil2288 | 2,17 | 6,3e-04 | sin anotación |
| Gchi\|Gchil6756 | 2,14 | 4,0e-05 | *ABTB1* — Voltage gated chloride channel |
| Gchi\|Gchil4797 | 1,74 | 1,5e-04 | calcium-dependent cysteine-type endopeptidase activity |
| Gchi\|Gchil7816 | 1,72 | 0,002 | sin anotación |
| Gchi\|Gchil1876 | 1,64 | 2,8e-04 | sin anotación |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil2274 | -5,70 | 7,7e-08 | sin anotación |
| Gchi\|Gchil10326 | -3,69 | 2,6e-06 | sin anotación |
| Gchi\|Gchil7739 | -1,91 | 2,4e-04 | sin anotación |
| Gchi\|Gchil9469 | -1,82 | 1,7e-06 | ubiquitin modification-dependent histone binding |
| Gchi\|Gchil5751 | -1,82 | 7,2e-05 | sin anotación |
| Gchi\|Gchil5905 | -1,77 | 1,5e-04 | sin anotación |
| Gchi\|Gchil1603 | -1,71 | 0,002 | sin anotación |
| Gchi\|Gchil4186 | -1,61 | 4,4e-04 | *NUAK2* — NUAK family, SNF1-like kinase, 2 |
| Gchi\|Gchil9385 | -1,59 | 1,9e-04 | *ST13* — FAM10 family protein At4g22670-like |
| Gchi\|Gchil8141 | -1,42 | 0,001 | sin anotación |

</details>

<details><summary><b>A_T_R_IvsC</b> — 830 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil7238 | 22,17 | 1,9e-09 | *FBA1* — fructose-bisphosphate aldolase activity |
| Gchi\|Gchil7241 | 5,99 | 2,8e-06 | CP12 |
| Gchi\|Gchil879 | 2,78 | 3,1e-06 | *NRT2.2* — cellular response to nitrate |
| Gchi\|Gchil1058 | 2,23 | 3,6e-07 | sin anotación |
| Gchi\|Gchil9031 | 2,00 | 1,5e-06 | *HSPA5* — ATP binding |
| Gchi\|Gchil4086 | 1,82 | 8,7e-08 | sin anotación |
| Gchi\|Gchil7816 | 1,74 | 7,9e-05 | sin anotación |
| Gchi\|Gchil1377 | 1,65 | 2,8e-05 | sin anotación |
| Gchi\|Gchil4804 | 1,65 | 1,2e-06 | *UBA5* — ThiF family |
| Gchi\|Gchil2619 | 1,64 | 3,9e-05 | *MET14* — Catalyzes the synthesis of activated sulfate |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil2274 | -5,63 | 1,0e-10 | sin anotación |
| Gchi\|Gchil8703 | -4,69 | 1,0e-05 | sin anotación |
| Gchi\|Gchil11008 | -4,23 | 3,2e-10 | sin anotación |
| Gchi\|Gchil3150 | -3,98 | 2,4e-25 | O-methyltransferase activity |
| Gchi\|Gchil9259 | -3,72 | 3,4e-29 | transcription, DNA-templated |
| Gchi\|Gchil4007 | -3,52 | 2,9e-17 | two-component response regulator |
| Gchi\|Gchil1542 | -3,40 | 5,0e-35 | regulation of tocopherol cyclase activity |
| Gchi\|Gchil925 | -3,31 | 5,2e-07 | sin anotación |
| Gchi\|Gchil8678 | -3,31 | 2,0e-23 | Ankyrin repeats (many copies) |
| Gchi\|Gchil7569 | -3,30 | 4,5e-17 | reveille |

</details>

<details><summary><b>A_T_S_IvsC</b> — 1653 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil7238 | 22,11 | 3,0e-09 | *FBA1* — fructose-bisphosphate aldolase activity |
| Gchi\|Gchil879 | 3,81 | 8,8e-11 | *NRT2.2* — cellular response to nitrate |
| Gchi\|Gchil3883 | 2,38 | 3,7e-06 | sin anotación |
| Gchi\|Gchil4412 | 2,30 | 2,2e-06 | sin anotación |
| Gchi\|Gchil9404 | 2,29 | 6,0e-05 | *AMT3* — Ammonium transporter |
| Gchi\|Gchil10665 | 2,18 | 1,1e-06 | histone deacetylation |
| Gchi\|Gchil4643 | 2,12 | 6,0e-06 | sin anotación |
| Gchi\|Gchil1735 | 2,00 | 9,3e-08 | sin anotación |
| Gchi\|Gchil3276 | 1,98 | 5,3e-04 | sin anotación |
| Gchi\|Gchil10542 | 1,96 | 8,8e-10 | *DET1* — protein binding, bridging involved in substrate recognition for ubiqui… |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil4007 | -4,16 | 1,9e-23 | two-component response regulator |
| Gchi\|Gchil2274 | -4,10 | 3,4e-08 | sin anotación |
| Gchi\|Gchil7569 | -4,04 | 3,8e-24 | reveille |
| Gchi\|Gchil5237 | -3,98 | 2,3e-21 | Beta-lactamase superfamily domain |
| Gchi\|Gchil11008 | -3,73 | 3,8e-09 | sin anotación |
| Gchi\|Gchil1542 | -3,49 | 4,7e-35 | regulation of tocopherol cyclase activity |
| Gchi\|Gchil3150 | -3,46 | 7,4e-20 | O-methyltransferase activity |
| Gchi\|Gchil4037 | -3,42 | 1,8e-09 | sin anotación |
| Gchi\|Gchil6295 | -3,40 | 9,0e-15 | *TMEM189* — B domain of TMEM189, localisation domain |
| Gchi\|Gchil3435 | -3,36 | 5,2e-16 | sin anotación |

</details>

<details><summary><b>B_F_C_SvsR</b> — 337 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil10766 | 10,05 | 1,0e-28 | *UPM1* — Tetrapyrrole (Corrin/Porphyrin) Methylases |
| Gchi\|Gchil3712 | 9,62 | 6,1e-05 | *Trx-f* — cell redox homeostasis |
| Gchi\|Gchil10336 | 8,42 | 2,3e-05 | sin anotación |
| Gchi\|Gchil10337 | 7,77 | 1,3e-04 | sin anotación |
| Gchi\|Gchil10338 | 6,54 | 8,3e-04 | sin anotación |
| Gchi\|Gchil2830 | 6,52 | 1,0e-17 | WD repeat-containing protein |
| Gchi\|Gchil10340 | 4,67 | 0,002 | sin anotación |
| Gchi\|Gchil6692 | 1,81 | 5,0e-06 | *TPS1* — Removes the phosphate from trehalose 6-phosphate to produce free treha… |
| Gchi\|Gchil8243 | 1,69 | 1,6e-05 | *AGO2* — Mortierella verticillata NRRL 6337 |
| Gchi\|Gchil1687 | 1,69 | 9,3e-06 | *TUBGCP3* — ADP binding |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil2401 | -7,12 | 9,8e-08 | sin anotación |
| Gchi\|Gchil3320 | -5,89 | 0,001 | *RPL31* — ribosomal protein |
| Gchi\|Gchil10165 | -2,72 | 6,8e-05 | sin anotación |
| Gchi\|Gchil6619 | -1,91 | 8,3e-05 | Histone H2A |
| Gchi\|Gchil3429 | -1,65 | 0,003 | sin anotación |
| Gchi\|Gchil8949 | -1,45 | 3,2e-04 | sin anotación |
| Gchi\|Gchil2092 | -1,30 | 0,004 | sin anotación |
| Gchi\|Gchil4119 | -1,17 | 9,4e-04 | *UBC20* — UEV domain |
| Gchi\|Gchil3768 | -1,16 | 0,003 | sin anotación |
| Gchi\|Gchil9147 | -1,15 | 0,004 | *SPON1* — Spondin 1a |

</details>

<details><summary><b>B_F_I_SvsR</b> — 20 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil899 | 22,52 | 9,9e-18 | sin anotación |
| Gchi\|Gchil10338 | 10,64 | 1,0e-07 | sin anotación |
| Gchi\|Gchil10336 | 9,74 | 5,1e-07 | sin anotación |
| Gchi\|Gchil10337 | 9,42 | 1,5e-06 | sin anotación |
| Gchi\|Gchil10766 | 8,84 | 1,8e-30 | *UPM1* — Tetrapyrrole (Corrin/Porphyrin) Methylases |
| Gchi\|Gchil10340 | 7,46 | 1,4e-04 | sin anotación |
| Gchi\|Gchil10177 | 6,63 | 0,002 | sin anotación |
| Gchi\|Gchil1065 | 6,13 | 0,001 | *USP42* — Belongs to the peptidase C19 family |
| Gchi\|Gchil2830 | 4,51 | 2,7e-10 | WD repeat-containing protein |
| Gchi\|Gchil10335 | 3,18 | 2,4e-06 | sin anotación |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil8801 | -5,84 | 0,009 | sin anotación |
| Gchi\|Gchil2401 | -3,97 | 0,003 | sin anotación |
| Gchi\|Gchil598 | -2,09 | 1,4e-04 | sin anotación |
| Gchi\|Gchil10461 | -1,19 | 0,006 | *Trx-2* — Belongs to the thioredoxin family |
| Gchi\|Gchil10148 | -0,66 | 0,010 | sin anotación |
| Gchi\|Gchil3580 | -0,25 | 0,038 | *DDRGK1* — DDRGK |

</details>

<details><summary><b>B_M_C_SvsR</b> — 633 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil6393 | 6,73 | 1,1e-06 | sin anotación |
| Gchi\|Gchil10766 | 6,52 | 3,9e-20 | *UPM1* — Tetrapyrrole (Corrin/Porphyrin) Methylases |
| Gchi\|Gchil529 | 6,52 | 1,4e-08 | sin anotación |
| Gchi\|Gchil4158 | 6,35 | 2,7e-09 | sin anotación |
| Gchi\|Gchil7241 | 6,06 | 1,0e-05 | CP12 |
| Gchi\|Gchil6699 | 6,01 | 1,2e-18 | sin anotación |
| Gchi\|Gchil4160 | 5,97 | 2,2e-11 | sin anotación |
| Gchi\|Gchil2669 | 5,92 | 7,7e-13 | sin anotación |
| Gchi\|Gchil2670 | 5,58 | 5,5e-21 | sin anotación |
| Gchi\|Gchil6489 | 5,53 | 7,5e-12 | *SHH* — Hint (Hedgehog/Intein) domain N-terminal region |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil7238 | -23,27 | 3,6e-08 | *FBA1* — fructose-bisphosphate aldolase activity |
| Gchi\|Gchil9060 | -20,25 | 4,4e-07 | protein ubiquitination |
| Gchi\|Gchil4022 | -19,71 | 2,7e-11 | *SUP35* — cytoplasmic translational termination |
| Gchi\|Gchil3712 | -8,85 | 2,8e-05 | *Trx-f* — cell redox homeostasis |
| Gchi\|Gchil1052 | -5,01 | 4,9e-08 | calcium ion binding |
| Gchi\|Gchil2094 | -4,17 | 1,9e-07 | sin anotación |
| Gchi\|Gchil1048 | -4,14 | 3,4e-05 | calcium ion binding |
| Gchi\|Gchil2903 | -3,75 | 1,7e-05 | sin anotación |
| Gchi\|Gchil3816 | -3,73 | 1,6e-08 | sin anotación |
| Gchi\|Gchil2081 | -3,71 | 0,001 | sin anotación |

</details>

<details><summary><b>B_M_I_SvsR</b> — 125 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil895 | 22,12 | 4,4e-16 | sin anotación |
| Gchi\|Gchil2830 | 9,40 | 1,2e-10 | WD repeat-containing protein |
| Gchi\|Gchil10766 | 9,07 | 5,6e-28 | *UPM1* — Tetrapyrrole (Corrin/Porphyrin) Methylases |
| Gchi\|Gchil7241 | 7,63 | 6,0e-06 | CP12 |
| Gchi\|Gchil10177 | 7,62 | 1,0e-04 | sin anotación |
| Gchi\|Gchil4300 | 6,93 | 0,003 | sin anotación |
| Gchi\|Gchil529 | 5,55 | 6,0e-06 | sin anotación |
| Gchi\|Gchil2669 | 4,44 | 1,6e-08 | sin anotación |
| Gchi\|Gchil6358 | 4,00 | 1,3e-09 | sin anotación |
| Gchi\|Gchil2670 | 3,59 | 1,4e-11 | sin anotación |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil7238 | -20,21 | 4,0e-08 | *FBA1* — fructose-bisphosphate aldolase activity |
| Gchi\|Gchil3712 | -10,05 | 2,8e-05 | *Trx-f* — cell redox homeostasis |
| Gchi\|Gchil2401 | -8,25 | 1,0e-11 | sin anotación |
| Gchi\|Gchil8801 | -5,97 | 0,003 | sin anotación |
| Gchi\|Gchil3320 | -4,07 | 0,011 | *RPL31* — ribosomal protein |
| Gchi\|Gchil10756 | -2,72 | 0,015 | sin anotación |
| Gchi\|Gchil3930 | -2,27 | 3,9e-04 | sin anotación |
| Gchi\|Gchil10990 | -2,04 | 0,003 | sin anotación |
| Gchi\|Gchil8949 | -1,82 | 2,0e-04 | sin anotación |
| Gchi\|Gchil6561 | -1,51 | 2,8e-05 | sin anotación |

</details>

<details><summary><b>B_T_C_SvsR</b> — 34 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil10766 | 11,52 | 4,5e-17 | *UPM1* — Tetrapyrrole (Corrin/Porphyrin) Methylases |
| Gchi\|Gchil2830 | 11,08 | 1,3e-14 | WD repeat-containing protein |
| Gchi\|Gchil7241 | 8,96 | 6,2e-08 | CP12 |
| Gchi\|Gchil8243 | 2,70 | 4,5e-11 | *AGO2* — Mortierella verticillata NRRL 6337 |
| Gchi\|Gchil9773 | 2,43 | 5,1e-04 | sin anotación |
| Gchi\|Gchil1938 | 2,39 | 0,004 | *EIF5* — translation initiation factor activity |
| Gchi\|Gchil8070 | 2,12 | 0,003 | sin anotación |
| Gchi\|Gchil6376 | 1,29 | 0,020 | sin anotación |
| Gchi\|Gchil446 | 1,22 | 0,014 | *TIAL1* — Occluded RNA-recognition motif |
| Gchi\|Gchil6826 | 1,14 | 0,008 | Drug Metabolite Transporter (DMT) Superfamily. Source PGD |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil2401 | -7,55 | 1,7e-08 | sin anotación |
| Gchi\|Gchil3320 | -4,23 | 0,008 | *RPL31* — ribosomal protein |
| Gchi\|Gchil2291 | -2,90 | 2,4e-04 | sin anotación |
| Gchi\|Gchil8801 | -2,15 | 0,021 | sin anotación |
| Gchi\|Gchil10990 | -2,10 | 0,004 | sin anotación |
| Gchi\|Gchil2290 | -2,01 | 0,008 | sin anotación |
| Gchi\|Gchil6561 | -1,48 | 1,1e-04 | sin anotación |
| Gchi\|Gchil8480 | -1,27 | 3,8e-06 | sin anotación |
| Gchi\|Gchil595 | -1,21 | 0,012 | UPF0126 domain |
| Gchi\|Gchil8559 | -1,20 | 7,0e-07 | *NOM1* — suppressor of glycerol defect protein |

</details>

<details><summary><b>B_T_I_SvsR</b> — 131 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil2830 | 8,89 | 3,9e-10 | WD repeat-containing protein |
| Gchi\|Gchil10766 | 8,45 | 6,0e-32 | *UPM1* — Tetrapyrrole (Corrin/Porphyrin) Methylases |
| Gchi\|Gchil8079 | 4,48 | 4,5e-08 | sin anotación |
| Gchi\|Gchil1938 | 4,16 | 6,5e-06 | *EIF5* — translation initiation factor activity |
| Gchi\|Gchil1735 | 2,53 | 3,0e-09 | sin anotación |
| Gchi\|Gchil8243 | 2,22 | 2,0e-07 | *AGO2* — Mortierella verticillata NRRL 6337 |
| Gchi\|Gchil3883 | 1,67 | 0,002 | sin anotación |
| Gchi\|Gchil4412 | 1,63 | 0,001 | sin anotación |
| Gchi\|Gchil9404 | 1,57 | 0,005 | *AMT3* — Ammonium transporter |
| Gchi\|Gchil6715 | 1,43 | 0,009 | sin anotación |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil2401 | -4,95 | 6,8e-05 | sin anotación |
| Gchi\|Gchil2291 | -3,67 | 3,1e-06 | sin anotación |
| Gchi\|Gchil2290 | -3,26 | 5,2e-04 | sin anotación |
| Gchi\|Gchil8801 | -2,67 | 0,009 | sin anotación |
| Gchi\|Gchil1377 | -2,12 | 3,1e-06 | sin anotación |
| Gchi\|Gchil7696 | -2,11 | 0,009 | sin anotación |
| Gchi\|Gchil4587 | -1,61 | 1,9e-05 | sin anotación |
| Gchi\|Gchil1059 | -1,50 | 3,5e-04 | sin anotación |
| Gchi\|Gchil8472 | -1,42 | 9,2e-04 | NADP biosynthetic process |
| Gchi\|Gchil7332 | -1,38 | 2,8e-05 | sin anotación |

</details>

<details><summary><b>C_F_interaction</b> — 1 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil899 | 21,41 | 3,7e-07 | sin anotación |

</details>

<details><summary><b>C_M_interaction</b> — 22 DEG</summary>


**Inducidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil895 | 23,95 | 3,9e-08 | sin anotación |
| Gchi\|Gchil4022 | 19,29 | 9,6e-06 | *SUP35* — cytoplasmic translational termination |
| Gchi\|Gchil9060 | 16,96 | 0,003 | protein ubiquitination |
| Gchi\|Gchil1052 | 3,77 | 0,003 | calcium ion binding |
| Gchi\|Gchil3304 | 2,69 | 0,001 | sin anotación |
| Gchi\|Gchil1876 | 1,89 | 0,007 | sin anotación |
| Gchi\|Gchil7578 | 1,81 | 0,020 | *RNF38* — Ring finger protein |
| Gchi\|Gchil6864 | 1,76 | 0,006 | Protein phosphatase inhibitor 2 (IPP-2) |
| Gchi\|Gchil3816 | 1,59 | 0,032 | sin anotación |
| Gchi\|Gchil1858 | 1,45 | 0,043 | sin anotación |

**Reprimidos**

| Gen | log2FC (ashr) | padj | Anotación |
|---|---|---|---|
| Gchi\|Gchil4373 | -1,79 | 0,006 | transferase activity, transferring glycosyl groups |
| Gchi\|Gchil6300 | -1,50 | 0,025 | sin anotación |
| Gchi\|Gchil7739 | -1,31 | 0,043 | sin anotación |
| Gchi\|Gchil4867 | -1,25 | 0,043 | sin anotación |
| Gchi\|Gchil7321 | -1,23 | 0,047 | *CENPE* — microtubule motor activity |
| Gchi\|Gchil6489 | -1,22 | 0,043 | *SHH* — Hint (Hedgehog/Intein) domain N-terminal region |
| Gchi\|Gchil7107 | -0,98 | 0,043 | *SMC2* — Structural maintenance of chromosomes protein |
| Gchi\|Gchil8471 | -0,98 | 0,006 | sin anotación |

</details>

### 2.2 PCA (vst, 1.000 genes más variables)

| Fase | Fen. | Trat. | PC1 medio | PC2 medio |
|---|---|---|---|---|
| F | R | C | 6,1 | -4,9 |
| F | R | I | -27,0 | -2,0 |
| F | S | C | 2,3 | 11,1 |
| F | S | I | -27,8 | 8,8 |
| M | R | C | 15,8 | -15,1 |
| M | R | I | 9,1 | -12,8 |
| M | S | C | 16,1 | 22,8 |
| M | S | I | 9,9 | 13,5 |
| T | R | C | 17,7 | -10,1 |
| T | R | I | -12,7 | -14,8 |
| T | S | C | 17,1 | 6,1 |
| T | S | I | -21,2 | 4,9 |

PC1 separa infectados de controles en F y T (los machos infectados quedan junto a los controles); PC2 separa S (positivo) de R (negativo) en todas las fases, eje que coincide con el origen geográfico de las cepas. Figura: `results/21_DE_host/pca_vst.pdf`.

## 3. Conjuntos de genes y rutas (fgsea)

### 3.1 Conjuntos curados ligados a las hipótesis (NES; Holm dentro de cada familia de contrastes)

`*` p_Holm < 0,05; `**` < 0,01; `***` < 0,001.

| Contraste | Halogenation (n=5) | Immune_recept (n=147) | Oxylipin_lipid (n=13) | Phenolic_biosyn (n=4) | ROS_production (n=8) | ROS_scavenging (n=61) | Stress_chaperones (n=19) |
|---|---|---|---|---|---|---|---|
| `A_F_R_IvsC` | 1,14 | -0,78 | -0,78 | 0,67 | 1,18 | -2,00*** | -0,72 |
| `A_F_S_IvsC` | 0,83 | -1,17 | 0,84 | -0,93 | 1,78 | -1,89** | 0,88 |
| `A_M_R_IvsC` | 0,90 | 1,07 | -1,13 | -1,63* | 1,19 | -1,71** | -1,32 |
| `A_M_S_IvsC` | 0,91 | 1,11 | -0,80 | -1,34 | -1,28 | -1,23 | -1,87** |
| `A_T_R_IvsC` | 0,58 | -1,11 | 1,64 | 1,26 | 1,04 | -1,66** | 1,96** |
| `A_T_S_IvsC` | 0,62 | -0,79 | 0,99 | 1,05 | 0,87 | -2,09*** | 1,03 |
| `B_F_C_SvsR` | 0,77 | 1,43* | -1,23 | 0,81 | 0,64 | -1,15 | -1,78* |
| `B_F_I_SvsR` | 0,80 | -1,09 | -1,35 | -1,08 | 1,15 | -0,77 | -1,87* |
| `B_M_C_SvsR` | 0,97 | 1,33 | -0,77 | -0,99 | 1,37 | -0,91 | 1,03 |
| `B_M_I_SvsR` | 0,97 | 1,10 | -0,59 | 1,06 | 1,29 | 1,01 | 0,55 |
| `B_T_C_SvsR` | -0,86 | -1,25 | -1,04 | -0,70 | 0,77 | 1,89*** | 1,81* |
| `B_T_I_SvsR` | -1,36 | 1,01 | -1,62 | 0,87 | -0,45 | -1,09 | -0,83 |
| `C_F_interaction` | -0,83 | -1,58** | -0,95 | -1,31 | 0,90 | 1,14 | 1,07 |
| `C_M_interaction` | -0,75 | -1,13 | 0,84 | 1,16 | -1,57 | 1,11 | -1,14 |
| `C_T_interaction` | -0,89 | 1,17 | -1,04 | -0,46 | 0,59 | -1,69** | -1,64* |

Composición de cada conjunto (dominios Pfam) en METHODS.md §2.6.6; genes miembros con su log2FC/padj en todos los contrastes en `results/tables/04_genesets_pathways/curated_sets_genes_by_contrast.tsv`.

### 3.2 Genes de eliminación de ROS con respuesta a la infección

Genes del conjunto `ROS_scavenging` con FDR < 0,05 en al menos un contraste I vs C (log2FC; `·` = no significativo).

| Gen | Anotación | F_R | F_S | M_R | M_S | T_R | T_S |
|---|---|---|---|---|---|---|---|
| Gchi\|Gchil8221 | *CCP1* — cytochrome-c peroxidase activity | -1,3 | -0,9 | -1,1 | · | -0,9 | -1,3 |
| Gchi\|Gchil1263 | cell redox homeostasis | 0,6 | 0,4 | · | · | 0,7 | 0,7 |
| Gchi\|Gchil1570 | *tigA* — cell redox homeostasis | -1,1 | -0,8 | -0,9 | · | · | -0,7 |
| Gchi\|Gchil1973 | *GPX8* — Belongs to the glutathione peroxidase family | -1,6 | -1,3 | · | · | -1,1 | -1,8 |
| Gchi\|Gchil2615 | cell redox homeostasis | -1,0 | -1,1 | · | · | -1,2 | -1,2 |
| Gchi\|Gchil2763 | *CAT1* — catalase activity | -1,2 | · | -2,5 | · | -2,3 | -2,0 |
| Gchi\|Gchil2982 | oxidoreductase activity, acting on superoxide radicals as acceptor | -2,2 | -1,7 | · | · | -1,5 | -2,7 |
| Gchi\|Gchil3017 | chloride channel activity | -1,4 | -0,9 | -1,3 | · | -0,9 | · |
| Gchi\|Gchil3221 | cell redox homeostasis | -1,4 | -1,9 | · | · | -1,6 | -1,5 |
| Gchi\|Gchil6528 | *TMX2* — Thioredoxin | -1,3 | -1,2 | · | · | -1,5 | -1,8 |
| Gchi\|Gchil9566 | Glutaredoxin 2, C terminal domain | -1,7 | -1,5 | · | · | -1,4 | -1,7 |
| Gchi\|Gchil1529 | *DHAR1* — glutathione S-transferase | · | 1,7 | · | · | 1,6 | 1,1 |
| Gchi\|Gchil1708 | Glutathione S-transferase, N-terminal domain | · | -1,3 | · | · | -1,8 | -1,6 |
| Gchi\|Gchil1900 | *PRDX6* — activity. It is involved in the biological process described with oxid… | -0,8 | -1,4 | -1,0 | · | · | · |
| Gchi\|Gchil1902 | *DOT5* — Disrupter of telomere silencing protein | -1,3 | -1,4 | · | · | · | -1,4 |
| Gchi\|Gchil2796 | cytochrome-c peroxidase activity | -2,1 | -1,6 | · | · | · | -1,9 |
| Gchi\|Gchil3168 | sin anotación | -2,1 | · | · | · | -1,1 | -1,5 |
| Gchi\|Gchil4746 | Thioredoxin-like protein HCF164, chloroplastic | -0,8 | -1,2 | · | · | · | -1,5 |
| Gchi\|Gchil9385 | *ST13* — FAM10 family protein At4g22670-like | -1,5 | · | -2,2 | -2,0 | · | · |
| Gchi\|Gchil10478 | peroxiredoxin activity | -1,2 | -1,3 | · | · | · | · |
| Gchi\|Gchil5910 | peroxiredoxin activity | · | -1,1 | · | · | · | -1,1 |
| Gchi\|Gchil7196 | cytochrome-c peroxidase activity | -1,6 | · | · | · | · | -1,2 |
| Gchi\|Gchil7737 | Thylakoid lumenal 29 kDa protein, chloroplastic | -1,4 | -1,7 | · | · | · | · |
| Gchi\|Gchil7778 | sin anotación | · | 1,7 | · | · | -1,4 | · |
| Gchi\|Gchil9036 | *APR1* — protein disulfide oxidoreductase activity | · | -1,1 | · | · | · | -1,1 |
| Gchi\|Gchil1305 | sin anotación | · | · | · | · | 1,4 | · |
| Gchi\|Gchil1991 | *PDIA3* — Thioredoxin-like domain | · | · | · | · | 1,4 | · |
| Gchi\|Gchil3218 | Thioredoxin | · | · | · | · | -1,4 | · |
| Gchi\|Gchil3431 | glycerol ether metabolic process | -1,1 | · | · | · | · | · |
| Gchi\|Gchil3663 | sin anotación | · | · | · | · | · | 0,9 |
| Gchi\|Gchil3712 | *Trx-f* — cell redox homeostasis | 11,0 | · | · | · | · | · |
| Gchi\|Gchil3859 | *CXIP2* — Glutaredoxin | · | · | · | · | · | -0,9 |
| Gchi\|Gchil4785 | glutathione transferase activity | -1,6 | · | · | · | · | · |
| Gchi\|Gchil5536 | *PTGES2* — prostaglandin-E synthase activity | -1,1 | · | · | · | · | · |
| Gchi\|Gchil5768 | *GPX8* — Glutathione peroxidase | -1,3 | · | · | · | · | · |
| Gchi\|Gchil5953 | sin anotación | · | · | -2,1 | · | · | · |
| Gchi\|Gchil6396 | *CCP2* — Belongs to the peroxidase family | · | · | -2,4 | · | · | · |
| Gchi\|Gchil6632 | glutathione transferase activity | · | · | · | · | · | -1,2 |
| Gchi\|Gchil9188 | sin anotación | · | · | · | · | · | -1,5 |

### 3.3 KEGG: términos principales por contraste (FDR < 0,05)

Hasta 8 términos por contraste ordenados por padj. Tabla completa: `fgsea_KEGG_all_contrasts.tsv`.

<details><summary><b>A_F_R_IvsC</b> — 37 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map01110 | Biosynthesis of secondary metabolites | -2,24 | 5,7e-19 | 417 |
| map03010 | Ribosome | -2,70 | 2,3e-17 | 122 |
| map01130 | – | -2,29 | 1,0e-15 | 294 |
| map01120 | Microbial metabolism in diverse environments | -2,25 | 6,8e-12 | 223 |
| map01230 | Biosynthesis of amino acids | -2,37 | 6,8e-11 | 139 |
| map01200 | Carbon metabolism | -2,33 | 1,9e-10 | 138 |
| map00710 | Carbon fixation by Calvin cycle | -2,49 | 8,2e-08 | 45 |
| map03050 | Proteasome | -2,42 | 5,2e-07 | 45 |

</details>

<details><summary><b>A_F_S_IvsC</b> — 39 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map01110 | Biosynthesis of secondary metabolites | -2,10 | 3,9e-15 | 417 |
| map01120 | Microbial metabolism in diverse environments | -2,21 | 2,4e-11 | 223 |
| map01130 | – | -2,07 | 2,6e-11 | 294 |
| map03010 | Ribosome | -2,31 | 9,6e-10 | 122 |
| map01230 | Biosynthesis of amino acids | -2,25 | 4,6e-09 | 139 |
| map01200 | Carbon metabolism | -2,17 | 8,8e-08 | 138 |
| map03050 | Proteasome | -2,39 | 1,7e-07 | 45 |
| map00710 | Carbon fixation by Calvin cycle | -2,19 | 3,3e-05 | 45 |

</details>

<details><summary><b>A_M_R_IvsC</b> — 9 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map03010 | Ribosome | -2,85 | 9,2e-21 | 122 |
| map03008 | Ribosome biogenesis in eukaryotes | -1,99 | 6,5e-04 | 93 |
| map03013 | Nucleocytoplasmic transport | -1,87 | 8,2e-04 | 136 |
| map01130 | – | -1,64 | 0,003 | 294 |
| map01230 | Biosynthesis of amino acids | -1,76 | 0,003 | 139 |
| map01110 | Biosynthesis of secondary metabolites | -1,52 | 0,003 | 417 |
| map03050 | Proteasome | -1,87 | 0,014 | 45 |
| map00196 | Photosynthesis - antenna proteins | 2,03 | 0,024 | 9 |

</details>

<details><summary><b>A_M_S_IvsC</b> — 7 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map03010 | Ribosome | -2,58 | 3,9e-12 | 122 |
| map04111 | Cell cycle - yeast | -2,03 | 7,0e-04 | 91 |
| map04110 | Cell cycle | -2,00 | 9,6e-04 | 92 |
| map03013 | Nucleocytoplasmic transport | -1,85 | 0,001 | 136 |
| map04113 | Meiosis - yeast | -1,88 | 0,018 | 71 |
| map04141 | Protein processing in endoplasmic reticulum | -1,69 | 0,022 | 132 |
| map00196 | Photosynthesis - antenna proteins | 1,93 | 0,033 | 9 |

</details>

<details><summary><b>A_T_R_IvsC</b> — 11 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map01110 | Biosynthesis of secondary metabolites | -1,80 | 4,8e-06 | 417 |
| map01130 | – | -1,86 | 1,7e-05 | 294 |
| map03010 | Ribosome | -2,08 | 3,8e-05 | 122 |
| map01200 | Carbon metabolism | -1,95 | 2,6e-04 | 138 |
| map04141 | Protein processing in endoplasmic reticulum | 1,88 | 6,6e-04 | 132 |
| map01120 | Microbial metabolism in diverse environments | -1,74 | 9,3e-04 | 223 |
| map01230 | Biosynthesis of amino acids | -1,78 | 0,004 | 139 |
| map00710 | Carbon fixation by Calvin cycle | -1,94 | 0,009 | 45 |

</details>

<details><summary><b>A_T_S_IvsC</b> — 17 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map01110 | Biosynthesis of secondary metabolites | -1,93 | 4,8e-09 | 417 |
| map03010 | Ribosome | -2,26 | 5,4e-08 | 122 |
| map01130 | – | -1,91 | 5,5e-07 | 294 |
| map01230 | Biosynthesis of amino acids | -2,04 | 5,3e-06 | 139 |
| map01120 | Microbial metabolism in diverse environments | -1,80 | 1,5e-04 | 223 |
| map01200 | Carbon metabolism | -1,88 | 1,9e-04 | 138 |
| map00010 | Glycolysis / Gluconeogenesis | -2,02 | 2,3e-04 | 65 |
| map00710 | Carbon fixation by Calvin cycle | -2,01 | 0,003 | 45 |

</details>

<details><summary><b>B_F_C_SvsR</b> — 7 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map03010 | Ribosome | -2,67 | 5,6e-13 | 122 |
| map03060 | Protein export | -1,99 | 0,043 | 26 |
| map04380 | Osteoclast differentiation | 1,95 | 0,043 | 30 |
| map00380 | Tryptophan metabolism | -1,99 | 0,043 | 19 |
| map03050 | Proteasome | -1,88 | 0,044 | 45 |
| map00500 | Starch and sucrose metabolism | 1,80 | 0,044 | 52 |
| map05140 | Leishmaniasis | 1,87 | 0,047 | 19 |

</details>

<details><summary><b>B_F_I_SvsR</b> — 19 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map03013 | Nucleocytoplasmic transport | -2,06 | 6,5e-05 | 136 |
| map04141 | Protein processing in endoplasmic reticulum | -1,96 | 3,7e-04 | 132 |
| map04310 | Wnt signaling pathway | -2,06 | 0,003 | 37 |
| map03030 | DNA replication | -2,02 | 0,004 | 44 |
| map05168 | Herpes simplex virus 1 infection | -1,98 | 0,005 | 53 |
| map03010 | Ribosome | -1,78 | 0,005 | 122 |
| map04111 | Cell cycle - yeast | -1,86 | 0,005 | 91 |
| map04144 | Endocytosis | -1,84 | 0,005 | 98 |

</details>

<details><summary><b>B_M_C_SvsR</b> — 6 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map04111 | Cell cycle - yeast | 2,20 | 5,7e-05 | 91 |
| map03030 | DNA replication | 2,04 | 0,011 | 44 |
| map04113 | Meiosis - yeast | 1,91 | 0,015 | 71 |
| map00240 | Pyrimidine metabolism | 1,82 | 0,015 | 90 |
| map04110 | Cell cycle | 1,81 | 0,015 | 92 |
| map05418 | Fluid shear stress and atherosclerosis | 1,84 | 0,034 | 65 |

</details>

<details><summary><b>B_M_I_SvsR</b> — 22 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map03010 | Ribosome | 2,22 | 2,5e-06 | 122 |
| map05205 | Proteoglycans in cancer | 2,11 | 2,7e-04 | 73 |
| map03030 | DNA replication | 2,14 | 0,001 | 44 |
| map04360 | Axon guidance | 2,13 | 0,002 | 41 |
| map04810 | Regulation of actin cytoskeleton | 2,08 | 0,002 | 48 |
| map00020 | Citrate cycle (TCA cycle) | 2,11 | 0,003 | 37 |
| map04110 | Cell cycle | 1,84 | 0,005 | 92 |
| map05130 | Pathogenic Escherichia coli infection | 2,04 | 0,008 | 18 |

</details>

<details><summary><b>B_T_C_SvsR</b> — 4 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map04918 | Thyroid hormone synthesis | 2,31 | 5,2e-04 | 16 |
| map01230 | Biosynthesis of amino acids | 1,71 | 0,040 | 139 |
| map04141 | Protein processing in endoplasmic reticulum | 1,74 | 0,040 | 132 |
| map01120 | Microbial metabolism in diverse environments | 1,53 | 0,041 | 223 |

</details>

<details><summary><b>B_T_I_SvsR</b> — 2 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map03050 | Proteasome | -2,39 | 1,1e-05 | 45 |
| map04141 | Protein processing in endoplasmic reticulum | -1,77 | 0,014 | 132 |

</details>

<details><summary><b>C_F_interaction</b> — 3 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map03010 | Ribosome | 2,12 | 2,7e-05 | 122 |
| map05168 | Herpes simplex virus 1 infection | -1,90 | 0,037 | 53 |
| map01130 | – | 1,52 | 0,039 | 294 |

</details>

<details><summary><b>C_M_interaction</b> — 1 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map03010 | Ribosome | 1,86 | 0,013 | 122 |

</details>

<details><summary><b>C_T_interaction</b> — 8 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| map04141 | Protein processing in endoplasmic reticulum | -2,24 | 1,3e-07 | 132 |
| map03050 | Proteasome | -2,36 | 1,4e-05 | 45 |
| map05010 | Alzheimer disease | -1,84 | 0,010 | 104 |
| map03060 | Protein export | -2,01 | 0,016 | 26 |
| map03010 | Ribosome | -1,68 | 0,022 | 122 |
| map00062 | Fatty acid elongation | -1,96 | 0,022 | 14 |
| map01110 | Biosynthesis of secondary metabolites | -1,43 | 0,031 | 417 |
| map00190 | Oxidative phosphorylation | -1,74 | 0,031 | 99 |

</details>

### 3.4 GO: términos principales por contraste (FDR < 0,05)

Hasta 8 términos por contraste ordenados por padj. Tabla completa: `fgsea_GO_all_contrasts.tsv`.

<details><summary><b>A_F_R_IvsC</b> — 607 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0044445 | – | -2,93 | 7,1e-28 | 165 |
| GO:0043604 | amide biosynthetic process | -2,63 | 1,8e-24 | 261 |
| GO:0043603 | amide metabolic process | -2,50 | 2,6e-23 | 318 |
| GO:0043043 | peptide biosynthetic process | -2,67 | 4,2e-23 | 218 |
| GO:0006412 | translation | -2,69 | 6,9e-23 | 212 |
| GO:0005840 | ribosome | -2,84 | 8,6e-23 | 146 |
| GO:0006518 | peptide metabolic process | -2,59 | 6,3e-22 | 247 |
| GO:0022626 | cytosolic ribosome | -2,88 | 7,5e-21 | 112 |

</details>

<details><summary><b>A_F_S_IvsC</b> — 714 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0009536 | plastid | -2,20 | 2,9e-19 | 458 |
| GO:0009507 | chloroplast | -2,22 | 3,1e-19 | 442 |
| GO:0044445 | – | -2,63 | 3,2e-19 | 165 |
| GO:0044434 | – | -2,40 | 1,7e-18 | 270 |
| GO:0044435 | – | -2,39 | 2,0e-18 | 273 |
| GO:0043604 | amide biosynthetic process | -2,41 | 2,1e-18 | 261 |
| GO:0043043 | peptide biosynthetic process | -2,45 | 6,9e-17 | 218 |
| GO:0043603 | amide metabolic process | -2,29 | 9,0e-17 | 318 |

</details>

<details><summary><b>A_M_R_IvsC</b> — 258 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0005840 | ribosome | -2,98 | 2,0e-26 | 146 |
| GO:0044391 | ribosomal subunit | -3,11 | 3,8e-26 | 102 |
| GO:0002181 | cytoplasmic translation | -3,04 | 3,9e-26 | 124 |
| GO:0006412 | translation | -2,76 | 6,9e-26 | 212 |
| GO:0003735 | structural constituent of ribosome | -3,08 | 1,8e-25 | 97 |
| GO:0043043 | peptide biosynthetic process | -2,75 | 1,8e-25 | 218 |
| GO:0022626 | cytosolic ribosome | -3,02 | 9,7e-25 | 112 |
| GO:0003723 | RNA binding | -2,36 | 4,1e-24 | 453 |

</details>

<details><summary><b>A_M_S_IvsC</b> — 517 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0005730 | nucleolus | -2,35 | 9,7e-19 | 447 |
| GO:0022613 | ribonucleoprotein complex biogenesis | -2,44 | 1,1e-18 | 366 |
| GO:0042254 | ribosome biogenesis | -2,59 | 1,5e-18 | 266 |
| GO:0044445 | – | -2,75 | 8,3e-18 | 165 |
| GO:0006518 | peptide metabolic process | -2,53 | 7,3e-17 | 247 |
| GO:0043604 | amide biosynthetic process | -2,53 | 9,0e-17 | 261 |
| GO:0005198 | structural molecule activity | -2,69 | 9,0e-17 | 166 |
| GO:0043043 | peptide biosynthetic process | -2,59 | 9,0e-17 | 218 |

</details>

<details><summary><b>A_T_R_IvsC</b> — 118 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0044434 | – | -2,22 | 1,9e-10 | 270 |
| GO:0044435 | – | -2,18 | 3,6e-10 | 273 |
| GO:0009507 | chloroplast | -1,98 | 6,5e-10 | 442 |
| GO:0009536 | plastid | -1,96 | 4,1e-09 | 458 |
| GO:0009570 | chloroplast stroma | -2,09 | 3,4e-06 | 168 |
| GO:0009532 | plastid stroma | -2,09 | 3,4e-06 | 169 |
| GO:0009941 | chloroplast envelope | -2,08 | 3,8e-05 | 142 |
| GO:0009526 | plastid envelope | -2,02 | 4,0e-05 | 151 |

</details>

<details><summary><b>A_T_S_IvsC</b> — 308 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0044434 | – | -2,23 | 6,6e-11 | 270 |
| GO:0044435 | – | -2,19 | 1,3e-10 | 273 |
| GO:0044445 | – | -2,34 | 6,0e-10 | 165 |
| GO:0005840 | ribosome | -2,36 | 6,0e-10 | 146 |
| GO:0009507 | chloroplast | -1,95 | 1,3e-09 | 442 |
| GO:0003735 | structural constituent of ribosome | -2,44 | 1,9e-09 | 97 |
| GO:0009536 | plastid | -1,93 | 7,0e-09 | 458 |
| GO:0043604 | amide biosynthetic process | -2,09 | 7,8e-09 | 261 |

</details>

<details><summary><b>B_F_C_SvsR</b> — 294 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0044445 | – | -2,77 | 1,3e-15 | 165 |
| GO:0005840 | ribosome | -2,61 | 1,1e-12 | 146 |
| GO:0002181 | cytoplasmic translation | -2,66 | 1,3e-12 | 124 |
| GO:0044391 | ribosomal subunit | -2,65 | 3,0e-11 | 102 |
| GO:0022626 | cytosolic ribosome | -2,59 | 4,6e-11 | 112 |
| GO:0006518 | peptide metabolic process | -2,27 | 8,9e-11 | 247 |
| GO:0003735 | structural constituent of ribosome | -2,65 | 1,2e-10 | 97 |
| GO:0006412 | translation | -2,30 | 1,3e-10 | 212 |

</details>

<details><summary><b>B_F_I_SvsR</b> — 918 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0098588 | bounding membrane of organelle | -2,14 | 6,9e-12 | 425 |
| GO:0045787 | positive regulation of cell cycle | -2,48 | 2,3e-11 | 161 |
| GO:0031410 | cytoplasmic vesicle | -2,12 | 6,8e-11 | 339 |
| GO:0097708 | intracellular vesicle | -2,12 | 6,8e-11 | 339 |
| GO:0090068 | positive regulation of cell cycle process | -2,47 | 6,8e-11 | 138 |
| GO:0046907 | intracellular transport | -2,01 | 6,8e-11 | 476 |
| GO:0045184 | establishment of protein localization | -2,06 | 6,8e-11 | 415 |
| GO:0031982 | vesicle | -2,09 | 1,7e-10 | 351 |

</details>

<details><summary><b>B_M_C_SvsR</b> — 801 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0007049 | cell cycle | 2,11 | 4,0e-11 | 440 |
| GO:0022402 | cell cycle process | 2,14 | 4,0e-11 | 414 |
| GO:0000278 | mitotic cell cycle | 2,25 | 4,3e-11 | 323 |
| GO:0000793 | condensed chromosome | 2,71 | 4,3e-11 | 80 |
| GO:0044454 | – | 2,35 | 5,2e-11 | 242 |
| GO:1903047 | mitotic cell cycle process | 2,24 | 5,2e-11 | 299 |
| GO:0000228 | nuclear chromosome | 2,29 | 7,9e-11 | 261 |
| GO:0044427 | – | 2,20 | 7,9e-11 | 336 |

</details>

<details><summary><b>B_M_I_SvsR</b> — 1231 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0044445 | – | 2,31 | 2,1e-08 | 165 |
| GO:0043604 | amide biosynthetic process | 2,10 | 4,0e-08 | 261 |
| GO:0043043 | peptide biosynthetic process | 2,14 | 8,9e-08 | 218 |
| GO:0003735 | structural constituent of ribosome | 2,38 | 1,3e-07 | 97 |
| GO:0006412 | translation | 2,14 | 2,0e-07 | 212 |
| GO:0043603 | amide metabolic process | 1,94 | 3,0e-07 | 318 |
| GO:0051781 | positive regulation of cell division | 2,44 | 3,0e-07 | 70 |
| GO:0005198 | structural molecule activity | 2,18 | 3,0e-07 | 166 |

</details>

<details><summary><b>B_T_C_SvsR</b> — 81 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0044432 | – | 1,89 | 6,4e-04 | 276 |
| GO:0005788 | endoplasmic reticulum lumen | 2,35 | 7,5e-04 | 40 |
| GO:0005694 | chromosome | -1,62 | 0,006 | 374 |
| GO:0031507 | heterochromatin formation | -2,25 | 0,006 | 17 |
| GO:0006457 | protein folding | 2,01 | 0,006 | 100 |
| GO:0043603 | amide metabolic process | 1,67 | 0,006 | 318 |
| GO:0005783 | endoplasmic reticulum | 1,63 | 0,006 | 409 |
| GO:0006518 | peptide metabolic process | 1,71 | 0,006 | 247 |

</details>

<details><summary><b>B_T_I_SvsR</b> — 114 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0034515 | proteasome storage granule | -2,52 | 5,0e-05 | 23 |
| GO:0051603 | proteolysis involved in protein catabolic process | -1,96 | 9,9e-05 | 214 |
| GO:0042175 | nuclear outer membrane-endoplasmic reticulum membrane network | -1,94 | 9,9e-05 | 250 |
| GO:0000502 | proteasome complex | -2,36 | 9,9e-05 | 48 |
| GO:0006508 | proteolysis | -1,78 | 9,9e-05 | 363 |
| GO:0045862 | positive regulation of proteolysis | -2,14 | 9,9e-05 | 101 |
| GO:0045732 | positive regulation of protein catabolic process | -2,18 | 9,9e-05 | 89 |
| GO:0043632 | modification-dependent macromolecule catabolic process | -1,90 | 1,0e-04 | 219 |

</details>

<details><summary><b>C_F_interaction</b> — 156 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0003735 | structural constituent of ribosome | 2,40 | 3,7e-06 | 97 |
| GO:0022626 | cytosolic ribosome | 2,33 | 3,7e-06 | 112 |
| GO:0005840 | ribosome | 2,18 | 6,5e-06 | 146 |
| GO:0044391 | ribosomal subunit | 2,35 | 7,3e-06 | 102 |
| GO:0002181 | cytoplasmic translation | 2,17 | 1,1e-04 | 124 |
| GO:0044445 | – | 2,03 | 1,9e-04 | 165 |
| GO:0003006 | developmental process involved in reproduction | -1,70 | 5,4e-04 | 431 |
| GO:0022627 | cytosolic small ribosomal subunit | 2,32 | 8,7e-04 | 30 |

</details>

<details><summary><b>C_M_interaction</b> — 155 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0000228 | nuclear chromosome | -2,07 | 6,9e-07 | 261 |
| GO:0044454 | – | -2,07 | 1,3e-06 | 242 |
| GO:0005694 | chromosome | -1,83 | 8,3e-06 | 374 |
| GO:0044427 | – | -1,87 | 8,8e-06 | 336 |
| GO:0000793 | condensed chromosome | -2,36 | 2,0e-05 | 80 |
| GO:0044391 | ribosomal subunit | 2,25 | 2,0e-05 | 102 |
| GO:0000775 | chromosome, centromeric region | -2,36 | 2,2e-05 | 77 |
| GO:0051276 | chromosome organization | -1,78 | 2,4e-05 | 431 |

</details>

<details><summary><b>C_T_interaction</b> — 296 términos</summary>

| ID | Término | NES | padj | n |
|---|---|---|---|---|
| GO:0042175 | nuclear outer membrane-endoplasmic reticulum membrane network | -2,32 | 1,4e-11 | 250 |
| GO:0005789 | endoplasmic reticulum membrane | -2,24 | 1,4e-09 | 237 |
| GO:0098827 | endoplasmic reticulum subcompartment | -2,23 | 1,4e-09 | 241 |
| GO:0044432 | – | -2,16 | 2,2e-09 | 276 |
| GO:0051603 | proteolysis involved in protein catabolic process | -2,21 | 1,1e-08 | 214 |
| GO:0005783 | endoplasmic reticulum | -1,96 | 2,9e-08 | 409 |
| GO:0006508 | proteolysis | -1,98 | 3,7e-08 | 363 |
| GO:0019941 | modification-dependent protein catabolic process | -2,17 | 5,0e-08 | 202 |

</details>

## 4. Epífito (*A. humile*)

### 4.1 Carga de infección (genes específicos del epífito)

| Fase | Fenotipo | n | Carga media (%) | Rango (%) |
|---|---|---|---|---|
| F | Resistant | 3 | 1,93 | 1,25–2,61 |
| F | Sensitive | 3 | 3,29 | 0,69–5,49 |
| M | Resistant | 3 | 0,43 | 0,32–0,49 |
| M | Sensitive | 3 | 1,34 | 1,12–1,68 |
| T | Resistant | 3 | 1,92 | 1,32–2,81 |
| T | Sensitive | 3 | 2,47 | 0,14–4,08 |

Controles: 16 de 17 con 0 lecturas de genes específicos (máx. 1).

**GLM cuasibinomial `carga ~ fase * fenotipo` (infectados, n = 18):** fase F = 3,17, p = 0,079; fenotipo F = 1,31, p = 0,27; fase × fenotipo F = 0,61, p = 0,56.

| Fase | Odds ratio S/R | IC 95 % | p | p Holm (3 fases) |
|---|---|---|---|---|
| F | 1,67 | 0,68–4,10 | 0,260 | 0,520 |
| M | 3,22 | 0,67–15,42 | 0,143 | 0,429 |
| T | 1,17 | 0,43–3,17 | 0,753 | 0,753 |

### 4.2 Expresión del epífito sobre hospederos S vs R

| Fase | Genes analizados | FDR < 0,05 | Genes |
|---|---|---|---|
| F | 1577 | 0 | – |
| M | 1577 | 2 | Ahum\|TRINITY_DN4737_c0_g1 (-4,1; regulation of tocopherol cyclase activity); Ahum\|TRINITY_DN1116_c0_g1 (-3,0; *FAN1* — VRR_NUC;3-dehydroquinate synthase (EC 4.6.1.3);DNA topoisomerase type …) |
| T | 1577 | 0 | – |

**CAZymes del epífito potencialmente activas sobre la pared/agar** (37 genes; dbCAN ≥ 2 herramientas o sulfatasas). CPM sobre lecturas de hospedero + epífito. «Específico» = sin señal en controles (usable como marcador del epífito); los no específicos pueden incluir mapeo cruzado con genes del hospedero. La anotación de un gen Trinity reúne la de todos sus ORFs, por eso puede mezclar descripciones. Las 20 más expresadas en infectados:

| Gen | CAZy (dbCAN) | CPM medio infectados | CPM máx. controles | Específico | Anotación |
|---|---|---|---|---|---|
| Ahum\|TRINITY_DN5135_c0_g1 | GH16_21 | 48,87 | 0,74 | no | glyceraldehyde-3-phosphate dehydrogenase (NAD(P)+) (phosphorylating) a… |
| Ahum\|TRINITY_DN1869_c0_g1 | GH16_e20 | 2,19 | 0,00 | sí | sin anotación |
| Ahum\|TRINITY_DN16_c1_g2 | GH16_21 | 2,17 | 0,00 | sí | *ABCD4* — ATPase activity, coupled to transmembrane movement of substances |
| Ahum\|TRINITY_DN304_c0_g1 | GH16_21 | 1,94 | 0,00 | sí | sin anotación |
| Ahum\|TRINITY_DN3808_c0_g1 | GH16_21 | 1,67 | 0,00 | sí | sin anotación |
| Ahum\|TRINITY_DN10076_c0_g1 | GH16_21 | 1,30 | 0,00 | sí | sin anotación |
| Ahum\|TRINITY_DN39128_c0_g1 | GH16_e463 | 0,97 | 0,00 | no | sin anotación |
| Ahum\|TRINITY_DN96722_c0_g1 | GH16_21 | 0,78 | 0,00 | no | sin anotación |
| Ahum\|TRINITY_DN1099_c0_g1 | GH30_12;GH16_21 | 0,77 | 0,00 | no | Xyloglucan endotransglucosylase hydrolase protein |
| Ahum\|TRINITY_DN92640_c0_g1 | GH16_21 | 0,76 | 0,00 | no | sin anotación |
| Ahum\|TRINITY_DN108723_c0_g1 | GH16_21 | 0,66 | 0,00 | no | sin anotación |
| Ahum\|TRINITY_DN10170_c0_g1 | CE4_e669 | 0,00 | 0,00 | no | chitin deacetylase |
| Ahum\|TRINITY_DN10541_c0_g1 | GH16_3 | 0,00 | 0,00 | no | Beta-glucan synthesis-associated protein (SKN1) |
| Ahum\|TRINITY_DN105839_c0_g1 | GH16_1 | 0,00 | 0,00 | no | Glycosyl hydrolases family 16 |
| Ahum\|TRINITY_DN110393_c0_g1 | NA | 0,00 | 0,00 | no | *sul-2* — steryl-sulfatase activity |
| Ahum\|TRINITY_DN111836_c0_g1 | NA | 0,00 | 0,00 | no | *SUMF1* — Sulfatase-modifying factor |
| Ahum\|TRINITY_DN11316_c0_g1 | CE13_e3 | 0,00 | 0,00 | no | pectin acetylesterase activity |
| Ahum\|TRINITY_DN11485_c0_g1 | GH16_3 | 0,00 | 0,00 | no | Glycosyl hydrolases family 16 |
| Ahum\|TRINITY_DN12549_c0_g1 | CE13_e1 | 0,00 | 0,00 | no | protein depalmitoleylation |
| Ahum\|TRINITY_DN13494_c0_g1 | CE4_e695 | 0,00 | 0,00 | no | *CDA2* — deacetylase |

## 5. Microbiota del holobionte (Kraken2/Bracken)

rRNA → SILVA 138.1; mRNA no asignado por Salmon → core_nt (NCBI). Solo géneros de Bacteria/Archaea, sin cloroplasto ni mitocondria, presentes en ≥ 3 muestras. **La fracción mRNA (bacterias activas) es la principal**: la de rRNA está dominada por *Klebsiella* y *Endomicrobium*, géneros implausibles en un alga marina y ausentes entre los activos (probable contaminación de reactivos o asignación errónea).

### 5.1 mRNA — bacterias activas (core_nt)

Lecturas clasificadas por Kraken2: 25,9–50,4 % (mediana 37,4 %).

| Género | % medio control | % medio infectado |
|---|---|---|
| *Cobetia* | 46,5 | 2,9 |
| *Alteromonas* | 18,4 | 11,4 |
| *Colwellia* | 3,2 | 20,4 |
| *Stenotrophomonas* | 3,4 | 10,2 |
| *Paraglaciecola* | 5,8 | 5,6 |
| *Kordia* | 0,3 | 4,8 |
| *Sulfitobacter* | 3,4 | 1,2 |
| *Croceibacter* | 1,0 | 3,2 |
| *Pseudoalteromonas* | 0,4 | 3,5 |
| *Halomonas* | 0,0 | 3,1 |
| *Stutzerimonas* | 0,6 | 1,9 |
| *Aquimarina* | 0,4 | 2,0 |
| *Flagellimonas* | 0,0 | 2,3 |
| *Bacillus* | 0,6 | 1,2 |
| *Escherichia* | 0,2 | 1,5 |

**Shannon:** control 1,85 (1,14–2,84); infectado 2,60 (1,55–3,24).

**PERMANOVA (distancia de Aitchison, términos secuenciales, 9.999 permutaciones)**

| Término | gl | R² | F | p |
|---|---|---|---|---|
| phase | 2 | 0,108 | 2,86 | 0,0002 |
| phenotype | 1 | 0,037 | 1,95 | 0,0215 |
| treatment | 1 | 0,203 | 10,76 | 0,0001 |
| phase:phenotype | 2 | 0,055 | 1,45 | 0,0543 |
| phase:treatment | 2 | 0,085 | 2,26 | 0,0009 |
| phenotype:treatment | 1 | 0,034 | 1,81 | 0,0307 |
| phase:phenotype:treatment | 2 | 0,044 | 1,16 | 0,2059 |
| Residual | 23 | 0,434 |  |  |

Homogeneidad de dispersión (betadisper): F = 1,18, p = 0,360.

**ANCOM-BC2, infectado vs control dentro de cada fenotipo (ajustado por fase).** Géneros con q < 0,05, robustos y que pasan la prueba de sensibilidad; log-FC natural.

| Fenotipo | n ↑ | Aumentan con la infección | n ↓ | Disminuyen con la infección |
|---|---|---|---|---|
| Resistant | 6 | *Flagellimonas* (3,0), *Rosistilla* (2,1), *Dokdonia* (1,8), *Tateyamaria* (1,5), *Pseudorhodobacter* (1,4), *Flavivirga* (1,1) | 41 | *Neptuniibacter* (-5,0), *Cobetia* (-4,4), *Antarctobacter* (-4,2), *Paraglaciecola* (-4,2), *Zhongshania* (-4,1), *Alcanivorax* (-4,1), *Enterobacter* (-3,5), *Celeribacter* (-3,4), *Spongiibacter* (-3,3), *Pseudosulfitobacter* (-3,2), *Lentilitoribacter* (-3,1), *Roseobacter* (-3,0), *Aureispira* (-2,9), *Phaeobacter* (-2,8), *Marinomonas* (-2,6), *Tritonibacter* (-2,5), *Sulfitobacter* (-2,4), *Cycloclasticus* (-2,4), *Leisingera* (-2,3), *Pseudomonas* (-2,3), *Thalassospira* (-2,1), *Actibacterium* (-2,0), *Salipiger* (-2,0), *Yoonia* (-1,9), *Methylophaga* (-1,9), *Paracoccus* (-1,9), *Salinicola* (-1,9), *Octadecabacter* (-1,8), *Amphritea* (-1,8), *Gymnodinialimonas* (-1,7), *Roseovarius* (-1,7), *Parasedimentitalea* (-1,7), *Ruegeria* (-1,6), *Sagittula* (-1,6), *Amylibacter* (-1,6), *Hydrogenophaga* (-1,5), *Vibrio* (-1,5), *Marinovum* (-1,3), *Neptunomonas* (-1,3), *Thalassovita* (-1,2), *Halioxenophilus* (-1,1) |
| Sensitive | 11 | *Kordia* (6,4), *Allomuricauda* (4,2), *Flagellimonas* (4,0), *Colwellia* (3,0), *Maribacter* (2,9), *Rhodopirellula* (2,8), *Algibacter* (2,7), *Winogradskyella* (2,4), *Arenibacter* (2,2), *Pseudoalteromonas* (2,2), *Aequorivita* (1,6) | 35 | *Aureispira* (-4,6), *Spongiibacter* (-4,4), *Cobetia* (-4,3), *Antarctobacter* (-4,2), *Lentilitoribacter* (-4,1), *Alcanivorax* (-3,8), *Phaeobacter* (-3,6), *Celeribacter* (-3,5), *Roseivivax* (-3,1), *Parasedimentitalea* (-2,9), *Amylibacter* (-2,9), *Pseudosulfitobacter* (-2,8), *Cognatishimia* (-2,8), *Zhongshania* (-2,8), *Gymnodinialimonas* (-2,7), *Hydrogenophaga* (-2,7), *Leisingera* (-2,5), *Yoonia* (-2,5), *Tritonibacter* (-2,5), *Sulfitobacter* (-2,4), *Oceanicola* (-2,3), *Enterobacter* (-2,2), *Roseobacter* (-2,2), *Methylophaga* (-2,2), *Ruegeria* (-2,1), *Paracoccus* (-2,1), *Salinimonas* (-2,0), *Roseovarius* (-2,0), *Salipiger* (-1,9), *Alloalcanivorax* (-1,9), *Octadecabacter* (-1,8), *Arcticibacterium* (-1,6), *Pseudomonas* (-1,6), *Sagittula* (-1,6), *Pseudooceanicola* (-1,0) |

### 5.2 rRNA — bacterias presentes (SILVA)

Lecturas clasificadas por Kraken2: 49,1–61,0 % (mediana 55,9 %).

| Género | % medio control | % medio infectado |
|---|---|---|
| *Klebsiella* | 35,4 | 30,0 |
| *Colwellia* | 7,7 | 17,8 |
| *Endomicrobium* | 7,5 | 9,2 |
| *Myroides* | 2,7 | 8,4 |
| *Kordia* | 1,1 | 6,4 |
| *Cobetia* | 7,0 | 0,3 |
| *Leptolyngbya VRUC 135* | 0,9 | 5,9 |
| *Streptococcus* | 1,5 | 3,9 |
| *Alteromonas* | 3,2 | 0,7 |
| *Aureispira* | 3,5 | 0,0 |
| *Glaciecola* | 1,3 | 1,7 |
| *Paraglaciecola* | 2,0 | 0,6 |
| *Saccharospirillum* | 2,6 | 0,0 |
| *Mycoplasma* | 0,7 | 1,8 |
| *Granulosicoccus* | 1,2 | 1,1 |

**Shannon:** control 2,41 (1,90–2,83); infectado 2,06 (1,65–2,69).

**PERMANOVA (distancia de Aitchison, términos secuenciales, 9.999 permutaciones)**

| Término | gl | R² | F | p |
|---|---|---|---|---|
| phase | 2 | 0,106 | 3,51 | 0,0001 |
| phenotype | 1 | 0,061 | 4,07 | 0,0002 |
| treatment | 1 | 0,215 | 14,29 | 0,0001 |
| phase:phenotype | 2 | 0,064 | 2,13 | 0,0026 |
| phase:treatment | 2 | 0,098 | 3,27 | 0,0001 |
| phenotype:treatment | 1 | 0,051 | 3,43 | 0,0006 |
| phase:phenotype:treatment | 2 | 0,059 | 1,98 | 0,0062 |
| Residual | 23 | 0,345 |  |  |

Homogeneidad de dispersión (betadisper): F = 2,07, p = 0,070.

**ANCOM-BC2, infectado vs control dentro de cada fenotipo (ajustado por fase).** Géneros con q < 0,05, robustos y que pasan la prueba de sensibilidad; log-FC natural.

| Fenotipo | n ↑ | Aumentan con la infección | n ↓ | Disminuyen con la infección |
|---|---|---|---|---|
| Resistant | 4 | *Pirellula* (3,5), *Pseudophaeobacter* (2,5), *Spongiibacter* (1,5), *Leptolyngbya VRUC 135* (1,4) | 2 | *Neptuniibacter* (-4,7), *Zhongshania* (-4,2) |
| Sensitive | 4 | *Kordia* (6,9), *Formosa* (2,1), *Leptolyngbya VRUC 135* (1,6), *Pseudoalteromonas* (1,4) | 7 | *Cobetia* (-4,3), *Lentilitoribacter* (-4,0), *Spongiibacter* (-3,8), *Alcanivorax* (-3,6), *Zhongshania* (-3,5), *Aureispira* (-3,1), *Francisella* (-3,0) |

## 6. Síntesis (preliminar)

1. La infección por *A. humile* provoca una respuesta transcripcional amplia del hospedero (45 % de los genes responden al tratamiento en el LRT), dominada por represión: ribosoma y traducción, cloroplasto/fotosíntesis, metabolismo del carbono y metabolitos secundarios.
2. La maquinaria de eliminación de ROS se reprime con la infección en 5 de 6 grupos fase × fenotipo; la producción de ROS (NADPH oxidasa), las oxilipinas y la halogenación no cambian.
3. Sensibles y resistentes responden casi igual a la infección (familia C: 0–22 genes; interacción triple: 4 genes). Las diferencias S/R son sobre todo constitutivas y están confundidas con el origen geográfico.
4. La carga del epífito tiende a ser mayor en S que en R en las tres fases, sin significación estadística.
5. La infección reorganiza la comunidad bacteriana activa: desplaza a *Cobetia* (dominante en controles) y favorece a Flavobacteriaceae y otros degradadores de polisacáridos; el tratamiento explica ~20 % de la variación de la comunidad.
6. Los gametofitos masculinos responden menos en todos los niveles y podrían constituir un lote técnico aparte (por confirmar).

Advertencias de diseño e interpretación: ver METHODS.md («Design limitations») y AUDITORIA.md §4.

