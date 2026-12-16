# Metatranscriptómica de *Gracilaria chilensis* × *Acrochaetium humile*

Respuesta transcripcional del alga roja *Gracilaria chilensis* (hospedero, **Gchi**) al epífito *Acrochaetium humile* (**Ahum**) en cepas sensibles y resistentes de tres fases del ciclo de vida, y caracterización del holobionte asociado.

> Repositorio de código y registro de análisis. Los datos crudos (FASTQ, BAM) y los resultados pesados **no** están en el repositorio (ver `.gitignore` y [Disponibilidad de datos](#disponibilidad-de-datos)).

| Documento | Contenido |
|---|---|
| [`docs/METHODS.md`](docs/METHODS.md) | Texto de Métodos para el manuscrito (inglés), con versiones y parámetros reales |
| [`docs/RESULTS.md`](docs/RESULTS.md) | **Resultados detallados**: QC por muestra, DEGs, rutas, epífito, microbiota (tablas) |
| [`docs/AUDITORIA.md`](docs/AUDITORIA.md) | Auditoría global de scripts y resultados; índice de tablas exportadas |
| [`docs/AUDITORIA_PROFUNDA.md`](docs/AUDITORIA_PROFUNDA.md) | **Auditoría profunda (15-12-2026): errores, verificaciones y comparación con el estándar del área** |
| [`docs/TUTORIAL_DESeq2.md`](docs/TUTORIAL_DESeq2.md) | Tutorial: cómo se corrió DESeq2 paso a paso (tximport, diseño, contrastes A/B/C, LRT1/LRT2, ashr, TIN) |
| [`docs/RESUMEN_AVANCES.md`](docs/RESUMEN_AVANCES.md) | Resumen de resultados y estado del proyecto (para el equipo) |
| [`docs/ANALYSIS_LOG.md`](docs/ANALYSIS_LOG.md) | Registro fechado: qué se corrió, resultados de control de calidad, problemas y decisiones |
| [`PIPELINE.md`](PIPELINE.md) | Diseño del análisis: glosario, preguntas del MS → análisis, comparaciones, advertencias de diseño |

---

## Diseño experimental

35 muestras = fase (gametofito femenino **F**, gametofito masculino **M**, tetrasporofito **T**) × fenotipo (**S**ensible / **R**esistente) × tratamiento (**C**ontrol / **I**noculado), 3 réplicas biológicas (2 en M‑S‑C). Metadatos en [`config/samples.tsv`](config/samples.tsv).

**Comparaciones** (familias con corrección de Holm, igual que los indicadores oxidativos del MS):

| Familia | Pregunta | Contrastes |
|---|---|---|
| A | ¿Qué cambia con la infección? | I vs C dentro de cada fase × fenotipo (6) |
| B | ¿En qué difieren S y R? | S vs R dentro de cada fase × tratamiento (6) |
| C | ¿Responden distinto S y R a la infección? | (I−C)S − (I−C)R por fase (3) |
| LRT | Pruebas globales | Cualquier efecto del tratamiento; interacción triple |

---

## Pipeline

Todo se ejecuta en Slurm (`sbatch`), un nodo por lote. Rutas y referencias en [`config/config.sh`](config/config.sh).

```
FASTQ crudos (IMR, NextSeq 2000, 2×151)
  └─ 04 fastp (adaptadores, polyG, calidad) ─ FastQC/MultiQC
       └─ 05 RiboDetector ──┬─ rRNA ──────────── 09 Kraken2/Bracken (SILVA) ─ R25 microbiota
                            └─ mRNA ─ 07 Salmon (Gchi + Ahum, genoma Gchi como señuelo)
                                        ├─ R20 tximport → conteos por organismo
                                        │    ├─ R21 DESeq2 hospedero (familias A/B/C, LRT, TIN)
                                        │    ├─ R22 carga y genes del epífito
                                        │    └─ R23 fgsea (sets curados + GO/KEGG)  ← 11 anotación
                                        └─ no asignadas ─ 09 Kraken2 (mRNA no-hospedero)
BAM hospedero ─ 08 TIN (RSeQC) → covariable de integridad del ARN
```

| Paso | Script | Qué hace | Estado |
|---|---|---|---|
| 00 | [`00_setup_envs.sh`](scripts/00_setup_envs.sh) | Entornos conda `metaT_tools` y `metaT_R` | ✅ |
| 01 | [`01_download_drive.sh`](scripts/01_download_drive.sh), [`01b_download_fastq_zip.sh`](scripts/01b_download_fastq_zip.sh) | Descarga desde Drive (rclone) + verificación MD5 | ✅ |
| 02 | [`02_unpack_screens.sh`](scripts/02_unpack_screens.sh) | Extrae BAM del mapeo del servicio y verifica CRC‑32 | ✅ |
| 03 | [`03_get_reads.sh`](scripts/03_get_reads.sh) | Regenera FASTQ desde el BAM del hospedero | ✅ |
| 03b | [`03b_validate_fastq.sh`](scripts/03b_validate_fastq.sh) | Pruebas 1–6 de integridad de los FASTQ regenerados | ✅ 35/35 |
| 03c | [`03c_crosscheck_unconc.sh`](scripts/03c_crosscheck_unconc.sh) | Prueba 8: cruce con el mapeo del servicio al epífito | ⚠️ 33/35 (ver registro) |
| 03d | [`03d_compare_original_fastq.sh`](scripts/03d_compare_original_fastq.sh) + [`fq_fingerprint.py`](scripts/checks/fq_fingerprint.py) | Prueba 7: originales vs regenerados, lectura por lectura | ✅ 35/35 idénticos |
| 04 | [`04_qc_trim.sh`](scripts/04_qc_trim.sh) | fastp + FastQC, MultiQC | ✅ |
| 05 | [`05_rrna_split.sh`](scripts/05_rrna_split.sh) | RiboDetector: separa rRNA / mRNA | ✅ |
| 06 | [`06_salmon_index.sh`](scripts/06_salmon_index.sh) | Índice Salmon dual con señuelo | ✅ |
| 07 | [`07_salmon_quant.sh`](scripts/07_salmon_quant.sh) | Cuantificación | ✅ |
| 08 | [`08_rna_integrity_tin.sh`](scripts/08_rna_integrity_tin.sh) | TIN (integridad del ARN) | ✅ |
| 09a | [`09a_build_kraken_silva.sh`](scripts/09a_build_kraken_silva.sh) | Base Kraken2 SILVA SSU | ✅ |
| 09 | [`09_holobiont_taxonomy.sh`](scripts/09_holobiont_taxonomy.sh) | Kraken2/Bracken: rRNA vs SILVA, mRNA no asignado vs core_nt | ✅ |
| 10 | [`10_microbial_coassembly.sh`](scripts/10_microbial_coassembly.sh) | Co-ensamblaje microbiano (opcional) | ⏸ |
| 11 | [`11_annotate_hosts.sh`](scripts/11_annotate_hosts.sh) | eggNOG, Pfam, dbCAN para Gchi y Ahum | ✅ |
| R20 | [`20_import_counts.R`](scripts/R/20_import_counts.R) | tximport, separación por organismo, fondo del epífito | ✅ |
| R21 | [`21_DE_host.R`](scripts/R/21_DE_host.R) | DESeq2 hospedero | ✅ |
| R22 | [`22_epiphyte.R`](scripts/R/22_epiphyte.R) | Carga del epífito (GLM cuasibinomial) y DE del epífito | ✅ |
| R23 | [`23_genesets.R`](scripts/R/23_genesets.R) | fgsea | ✅ |
| R24 | [`24_integrate_chemistry.R`](scripts/R/24_integrate_chemistry.R) | Integración con H₂O₂ / fenólicos | ⏸ falta `data/chemistry.csv` |
| R25 | [`25_microbiome.R`](scripts/R/25_microbiome.R) | Diversidad, PERMANOVA, ANCOM‑BC2 (entorno temporal `metaT_micro`) | ✅ |
| R30 | [`30_export_tables.R`](scripts/R/30_export_tables.R) | Exporta todas las tablas (DESeq2, Kraken/Bracken, genes/rutas) a `results/tables/` + libros Excel | ✅ |
| R31 | [`31_friendly_tables.R`](scripts/R/31_friendly_tables.R) + [`make_comparisons_schema.py`](scripts/make_comparisons_schema.py) | Tablas legibles en español, de Salmon a DESeq2 paso a paso y esquema de comparaciones (`results/tables/06_tablas_legibles/`) | ✅ |
| R32 | [`32_friendly_tables_epiphyte.R`](scripts/R/32_friendly_tables_epiphyte.R) | Tabla legible del epífito, mismo formato que la del hospedero (`DESeq2_epifito_LEGIBLE.xlsx`) | ✅ |
| R33 | [`33_cruces.R`](scripts/R/33_cruces.R) | Cruces de los 6 contrastes de infección: patrones por fase y fenotipo, UpSet y mapa de calor (`results/tables/07_cruces/`) | ✅ |
| R34 | [`34_nucleo_anotacion.R`](scripts/R/34_nucleo_anotacion.R) | Anotación funcional y sobre-representación del núcleo de 189 genes (`results/tables/08_nucleo/`) | ✅ |

Diagnósticos puntuales en [`scripts/checks/`](scripts/checks/).

### Cómo correr

```bash
# Etapa 1 (descarga, FASTQ, validación, fastp)
bash scripts/run_pipeline.sh
# Etapa 2 (rRNA, Salmon, TIN, Kraken, anotación, R) en un solo nodo
bash scripts/run_stage2.sh
```

Antes de enviar, revisar capacidad (`sinfo`, `squeue`) y ajustar `--nodelist` y el paralelismo del array (`%N`).

---

## Software

| Herramienta | Versión | Uso |
|---|---|---|
| fastp | 1.3.3 | Recorte |
| FastQC / MultiQC | 0.12.1 / 1.33 | Control de calidad |
| samtools | 1.20 (módulo) / 1.21 (conda) | BAM → FASTQ, validación |
| seqkit | 2.14.0 | Utilidades FASTA/FASTQ |
| RiboDetector | 0.3.1 | Separación rRNA |
| Salmon | 1.10.3 | Cuantificación |
| RSeQC | 5.0.4 | TIN |
| Kraken2 / Bracken | 2.1.3 / 2.9 | Taxonomía |
| eggNOG-mapper | 2.1.15 (eggNOG 5.0.2) | Anotación funcional |
| InterProScan | 5.78-109.0 | Pfam |
| dbCAN (run_dbcan) | 5.2.9 | CAZymes |
| R | 4.5.3 | Estadística |
| tximport / DESeq2 / ashr | 1.38.2 / 1.50.2 / 2.2-63 | Expresión diferencial |
| fgsea | 1.36.2 | Conjuntos de genes |
| emmeans / vegan / ANCOMBC | 2.0.5 / 2.7-5 / 2.14.0 | Modelos, PERMANOVA, abundancia diferencial |

---

## Estructura del repositorio

```
config/        samples.tsv, config.sh, imr_read_counts.tsv
scripts/       pasos 00–12 (Slurm), R/ (análisis estadístico), checks/ (diagnósticos)
docs/          METHODS.md, ANALYSIS_LOG.md
metadata/      manifiesto, tablas del servicio de secuenciación e informe de calidad
               del ARN (SSUNAB_informe_calidad_ARN_36muestras_Ago2026.pdf)
tools/bin/     utilidades auxiliares (p. ej. reemplazo de wget)
results/       solo tablas pequeñas se versionan (ver .gitignore)
```

## Disponibilidad de datos

Lecturas crudas: [depositar en SRA/ENA — BioProject PRJNA_______]. Genoma de *G. chilensis* M9 y transcriptoma de *A. humile*: [referencias / accesiones].
