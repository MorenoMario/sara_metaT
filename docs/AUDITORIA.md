# Auditoría global del proyecto (2026-12-14)

**Alcance:** se revisaron los 31 scripts (`scripts/*.sh`, `scripts/R/*.R`, `scripts/checks/*`), `config/` y la documentación. También se contrastaron con los resultados en disco y con los logs de Slurm.

## 1. Veredicto general

- **No se encontraron errores que invaliden los resultados ya obtenidos.**
- **Hay 1 problema estadístico menor:** la corrección de Holm en la carga del epífito no se aplicaba entre fases. No cambia ninguna conclusión, porque todas las p son > 0,05 incluso sin corregir.
- **Hay varias inconsistencias de documentación y de reproducibilidad.** Ya están corregidas.
- **Quedan advertencias de diseño o interpretación** que deben declararse en el manuscrito (§4).

## 2. Revisión por paso

| Paso | Script | Qué se verificó | Resultado |
|---|---|---|---|
| 01 | `01_download_drive.sh`, `01b_download_fastq_zip.sh` | rclone + MD5 contra Drive | ✅ MD5 coincide |
| 02 | `02_unpack_screens.sh` | Extracción de BAM + CRC‑32 | ✅ |
| 03 | `03_get_reads.sh` | `collate` + `fastq -F 0x900` (solo primarias), nombres sin /1 /2 | ✅ |
| 03b–d | validación | Pruebas 1–8 | ✅ 35/35 idénticos a los originales; prueba 8: 33/35 (BAM del epífito del servicio mal emparejados en 87 y 103; no afecta nuestro análisis) |
| 04 | `04_qc_trim.sh` | fastp: adaptadores PE, poli‑G, `cut_right` Q20, largo ≥ 50 | ✅ Parámetros estándar |
| 05 | `05_rrna_split.sh` | RiboDetector `-l 150`, `-e rrna` | ✅ `-l` es el largo medio de lectura (tras el recorte es ~138); efecto despreciable |
| 06 | `06_salmon_index.sh` | Índice dual + señuelo, `tx2gene` (Gchi `.tN` → gen; Ahum `.pN` → gen Trinity) | ✅ Sin organelos (decisión documentada) |
| 07 | `07_salmon_quant.sh` | `-l A` (detectó ISR), `--seqBias --gcBias`, 30 muestras de Gibbs | ✅ Las muestras de Gibbs no se usan después (inocuo) |
| 08 | `08_rna_integrity_tin.sh` | TIN sobre los BAM del hospedero del servicio, BED12 de AGAT | ✅ |
| 09a | `09a_build_kraken_silva.sh` | Base SILVA | ✅ Es **138.1** (`data/SILVA_138.1_SSURef_NR99`); `config.sh` y PIPELINE.md decían 138.2 → corregido |
| 09 | `09_holobiont_taxonomy.sh` | rRNA → SILVA; mRNA no asignado ('u' de Salmon) → core_nt; Bracken `-r 150 -l G -t 10` | ✅ |
| 11 | `11_annotate_hosts.sh` | eggNOG (Eukaryota, más sensible), Pfam, dbCAN | ✅ |
| R20 | `20_import_counts.R` | tximport, separación por organismo, CPM del epífito con denominador hospedero + epífito, genes específicos (CPM máx en control < 0,5 y media en infectadas ≥ 1) | ✅ |
| R21 | `21_DE_host.R` | Modelo de medias por celda, vectores de contraste (orden = `resultsNames`), ashr, LRT, TIN | ✅ Contrastes y LRT verificados. Vector TIN: posición correcta (`TIN_z` al final) |
| R22 | `22_epiphyte.R` | GLM cuasibinomial, emmeans | ⚠️ `adjust = "holm"` con `by = phase` corrige dentro de cada fase, donde hay 1 sola prueba, así que no corregía nada → se agregó `p.value_holm_across_phases` (también en el export) |
| R23 | `23_genesets.R` | Pfam → conjuntos, GO/KEGG de eggNOG, fgsea con el estadístico de Wald, Holm por familia × conjunto | ✅ El encabezado mencionaba `Cell_wall_CAZy`, que no está implementado → corregido |
| R24 | `24_integrate_chemistry.R` | — | ⏸ No ejecutado (falta `data/chemistry.csv`) |
| R25 | `25_microbiome.R` | Filtro por linaje (Bacteria/Archaea sin organelos), suma por taxid, Shannon, Aitchison, PERMANOVA, betadisper, ANCOM‑BC2 | ✅ |
| — | `run_stage2.sh` | Cadena reproducible | ⚠️ R25 usaba el entorno sin `microbiome`; R22 y R23 esperaban pasos innecesarios → corregido, y se añadió R30 |

## 3. Correcciones aplicadas en esta auditoría (no cambian resultados)

1. **`config/config.sh`:** `SILVA_SSU`, `KRAKEN_DB` y `ORGANELLES` quedaron marcados como **NO USADOS**, con la razón.
2. **`scripts/run_stage2.sh`:** R25 y R30 corren con `metaT_micro`. R22 ahora depende de R20 y R23 de R21 + anotación.
3. **`scripts/R/22_epiphyte.R`:** Holm entre las 3 fases.
4. **`scripts/R/23_genesets.R`:** comentario corregido.
5. **`PIPELINE.md`:** nota inicial con las 5 diferencias entre el diseño y lo ejecutado.

## 4. Advertencias para el manuscrito

1. **Fenotipo confundido con el origen geográfico.** R = Caleta Lenga; S = Niebla/Corral. El PC2 del PCA separa S de R en todas las fases.
2. **RQN vs TIN.** El RQN es bajo en las infectadas, pero su TIN no lo es. Aun así, F‑R y M‑R pierden muchos DEGs al ajustar por TIN.
3. **Los machos (103–108) son atípicos.** Tienen RQN alto, insertos más cortos, poca respuesta y la carga más baja en M‑R. Hay que confirmar con el equipo si fueron un lote distinto.
4. **Fracción rRNA dominada por *Klebsiella*/*Endomicrobium*.** Son géneros implausibles y no aparecen entre los activos. Por eso el perfil de mRNA es el principal.
5. **Conjunto "Halogenation" = PAP2 (PF01569).** Incluye fosfatasas que no son vHPO. Hay que revisar los miembros a mano antes de interpretarlo.
6. **Diseño PERMANOVA.** Usa términos secuenciales en un diseño desbalanceado (M‑S control con n = 2), así que el orden de los términos importa algo.
7. **Shannon.** Se calculó sobre conteos sin rarefacción. Las profundidades son comparables, pero conviene declararlo.

## 5. Exportación de tablas (`scripts/R/30_export_tables.R`) — ✅ ejecutada (job 46795)

Genera `results/tables/` con un `INDEX.tsv`.

| Carpeta | Contenido |
|---|---|
| `00_annotation/` | Anotación funcional por gen (eggNOG, Pfam, dbCAN) de Gchi y Ahum |
| `01_QC/` | Tabla por muestra: fastp, % rRNA, Salmon, TIN, RQN, carga del epífito |
| `02_DESeq2_host/` | Conteos crudos, normalizados, vst y factores de normalización. Resultados DESeq2 de los 15 contrastes y 2 LRT en formato `results()` + `log2FoldChange_ashr` + anotación. Listas de DEGs, matriz ancha gen × contraste, PCA. `TIN_sensitivity/` con los resultados completos ajustados por TIN. `LEEME_hojas_y_muestras.txt`: guía de cada hoja del Excel con las muestras de cada contraste |
| `06_tablas_legibles/` | Versión legible para trabajar: `DESeq2_hospedero_LEGIBLE.xlsx` (17 comparaciones en español, todas las muestras y genes), `Del_Salmon_a_DESeq2.xlsx` (salida cruda de Salmon y recorrido de un gen), `Esquema_comparaciones.svg` |
| `03_epiphyte/` | Carga por muestra, emmeans con Holm entre fases, especificidad de genes Ahum, DESeq2 del epífito, CAZymes agarolíticas y de pared con su expresión |
| `04_genesets_pathways/` | fgsea curado/GO/KEGG con nombres de términos (GO.db, KEGG REST). Genes de cada conjunto curado con log2FC y padj en los 15 contrastes y leading edge. Genes de rutas clave (ribosoma, carbono, metabolitos secundarios, RE, proteasoma, fotosíntesis, cloroplasto) |
| `05_kraken_bracken/{rrna,mrna}/` | Resumen de clasificación Kraken2. Lecturas por clado en dominio, filo, clase, orden, familia y género con linaje. Bracken combinado (formato `combine_bracken_outputs.py`). Microbiota filtrada en conteos y %. Dominios. Shannon por muestra. PERMANOVA y betadisper. ANCOM‑BC2 completo y significativo |
| `*.xlsx` | Un libro por bloque con las hojas clave, si `openxlsx` está instalado |
