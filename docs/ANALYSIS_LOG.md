# Registro de análisis

Registro fechado de lo que se corrió, sus resultados y las decisiones tomadas. Las entradas más recientes van al final. Los IDs de trabajos Slurm están en `logs/stage1_jobids.txt` y `logs/stage2_jobids.txt`.

---

## 2026-12-11 — Datos de partida

- **Descarga** de la carpeta del proyecto en Google Drive con rclone (`01_download_drive.sh`). `rclone check`: 0 diferencias en 7 archivos.
- **Contenido entregado por el servicio (IMR):**
  - BAM del mapeo al hospedero.
  - BAM del mapeo al epífito.
  - Referencias:
    - Genoma *G. chilensis* M9, enmascarado y descontaminado, con su GTF de AUGUSTUS.
    - Transcriptoma de *A. humile*.
  - Tablas de mapeo.
  - Documento del pipeline original.
- **Pipeline original del servicio:**
  - bowtie2 2.2.3 en modo end‑to‑end contra el genoma de *G. chilensis*, sobre lecturas sin recortar.
  - Los pares no concordantes (`--un-conc`) se mapearon luego contra *A. humile*.
  - El BAM del hospedero conserva todas las lecturas, porque no se usó `--no-unal`.
- **Adaptadores** (`scripts/checks/check_adapters.sh`): todas las lecturas miden 151 pb y el adaptador es TruSeq.

  | Muestra | Con adaptador, mapeadas al hospedero | Con adaptador, no mapeadas | polyG en no mapeadas |
  |---|---|---|---|
  | Usand57 | 10,5 % | 44,7 % | ~12 % |
  | Usand77 | 5,0 % | 27,8 % | ~12 % |

  **Decisión:** recortar antes de cuantificar.

## 2026-12-11 — Regeneración y validación de los FASTQ (ruta B)

En ese momento no teníamos los FASTQ originales, así que se regeneraron desde el BAM del hospedero:

```
samtools collate | samtools fastq -F 0x900
```

`03_get_reads.sh` regeneró los 35 pares.

**Validación (`03b_validate_fastq.sh`), pruebas 1–6: 35/35 PASS.**
- El BAM no tiene alineamientos secundarios, suplementarios ni con hard‑clipping.
- El total de lecturas del BAM coincide con la tabla del servicio.
- Número de pares: R1 = R2 = mitad del total del BAM.
- Secuencia y calidad tienen el mismo largo.
- R1 y R2 están en el mismo orden y sin nombres duplicados.
- Orientación: en 2000/2000 lecturas mapeadas en la hebra reversa, el FASTQ restituye el complemento reverso correcto.

## 2026-12-11/12 — Caída del clúster

- Los 4 nodos de cómputo cayeron entre ~23:15 y la mañana siguiente.
- Las tareas interrumpidas quedaron en cola y se reanudaron solas, sin pérdida de datos.

## 2026-12-12 — Prueba 8: cruce con el mapeo del servicio al epífito

`03c_crosscheck_unconc.sh` comprueba que las lecturas del BAM del hospedero que no forman par concordante sean exactamente las que entraron al BAM del epífito.

- **33/35 PASS**, con diferencia de 0 lecturas.
- **Usand87 y Usand103: FAIL.** El diagnóstico (`scripts/checks/diag_epi_origin.sh`) muestra que sus BAM del epífito mezclan los R1 y R2 de dos muestras distintas:
  - Cada nombre de lectura aparece una sola vez.
  - No hay pares concordantes.
  - Entraron todas las lecturas, no solo las de `--un-conc`.

  | BAM del epífito | Total | Origen de las lecturas |
  |---|---|---|
  | Usand87 | 31,67 M | 15,83 M de Usand87 + 15,83 M de otra muestra (probablemente Usand86) |
  | Usand103 | 31,67 M | 15,83 M de Usand87 + 15,83 M de Usand103 |

- **Consecuencia:** los conteos del epífito que entregó el servicio para 87 y 103 no son válidos. El análisis propio no usa esos BAM, así que no se ve afectado.

## 2026-12-12 — fastp

`04_qc_trim.sh`: `--detect_adapter_for_pe --trim_poly_g --cut_right --cut_right_mean_quality 20 --length_required 50`.

| Métrica (35 muestras) | Rango | Mediana |
|---|---|---|
| Q30 antes → después | 79,8–92,7 % → 96,8–97,2 % | 90,4 → 97,1 % |
| Lecturas con adaptador recortado | 15,5–58,9 % | 31,5 % |
| Largo medio de R1 después del recorte | 122–145 pb | 138 pb |
| Descartadas por cortas (< 50 pb) | 6,8–27,7 % | 10,9 % |
| Descartadas por baja calidad o exceso de N | 0 % | 0 % |
| Lecturas conservadas | 63,7–92,8 % | 88,0 % |

- Las muestras con más adaptador fueron Usand106 (58,9 %) y Usand72 (55,6 %), ambas machos.
- Lo más probable es que se deba a fragmentos cortos en la librería y no a degradación, porque el RQN de 106 es 7,2.
- Esto refuerza la sospecha de que los machos sean un lote aparte.

## 2026-12-12 — Prueba 7: FASTQ originales vs regenerados

- El servicio entregó los FASTQ originales (`UsandizagaMTS.zip`, 100,1 GB). El MD5 local coincide con el de Drive.
- El zip trae R1 y R2 de las 35 muestras.
- `03d_compare_original_fastq.sh` calcula, por cada lectura, un hash BLAKE2b de nombre + secuencia + calidad, y compara el conjunto completo con una huella independiente del orden.
- **Resultado: 70/70 PASS.** Los FASTQ regenerados son idénticos a los originales, con 660.330.220 pares en total. Conteos en `config/imr_read_counts.tsv`.
- **Decisión:** no rehacer nada. fastp y los pasos siguientes son válidos.

## 2026-12-12 — Decisiones de la etapa 2

- **Un solo nodo por lote** (`--nodelist`), con un máximo de ~32 de 40 CPUs, para dejar margen a otros usuarios.
- **Sin genomas de organelos** en el índice de Salmon (decisión del usuario). Se revisa después del diagnóstico de lecturas no asignadas (ver abajo).

## 2026-12-13 — Resultados de la etapa 2

- **RiboDetector:** el rRNA va de 9,8 a 55,4 % de los pares recortados (mediana 18,8 %).
- **Índice de Salmon:**
  - 52.665 secuencias objetivo: 8.042 CDS de *G. chilensis* + 44.623 ORF de *A. humile*.
  - 138 contigs del genoma como señuelo.
- **Salmon quant:**
  - Librería específica de hebra, tipo ISR.
  - Asignación a genes: 5,9–22,4 % de los pares de mRNA.
  - Ejemplo, Usand69: 22 % a genes, 13 % al señuelo (genoma fuera de CDS) y **62 % sin asignar a nada**.
  - Esto concuerda con bowtie2 del servicio (~50 % no mapea al hospedero).
- **Anotación (11):** eggNOG, Pfam y dbCAN terminados para ambas especies, en ~1 h.
- **TIN:** 31/35 OK, mediana de 82 a 92.
- **Fallas y correcciones:**

  | Falla | Causa | Corrección |
  |---|---|---|
  | TIN de Usand57–60 | Esas tareas construyeron el BED; el módulo `Agat` sacó `tin.py` del PATH | Relanzadas solo esas 4 tareas |
  | Base Kraken SILVA | n001 no tiene `wget` | Reemplazo basado en `curl` (`tools/bin/wget`) y nueva construcción, con SILVA 138.1 (versión del instalador de Kraken2) |
  | Cadena R20–R25 y Kraken holobionte | Quedaron bloqueadas por esas dos fallas | Cancelada y reencadenada |

- **Diagnóstico en curso** (`scripts/checks/diag_unmapped_corent.sh`):
  - Muestra 200 mil pares sin asignar de cada una de Usand68, Usand70 y Usand69 (tasas de 5,9 %, 12,6 % y 22,4 %).
  - Los clasifica con Kraken2 contra core_nt.
  - Hipótesis: son transcritos de plastidio o mitocondria. Si fuera así, se clasificarían como cianobacterias en el análisis del holobionte, así que Kraken holobionte (09) y R25 quedan en espera del resultado.

## 2026-12-13 — Diagnóstico de las lecturas sin asignar (Kraken2 core_nt)

Muestra de 200 mil pares que Salmon no asignó a nada:

| Clasificación | Usand68 (5,9 %) | Usand70 (12,6 %) | Usand69 (22,4 %) |
|---|---|---|---|
| Sin clasificar | 53,1 % | 50,0 % | 53,4 % |
| Bacteria | 38,5 % | 31,0 % | 14,7 % |
| — *Cobetia* (Gammaproteobacteria) | 27,5 % | 24,3 % | 10,2 % |
| — otras (*Alteromonas*, *Marinomonas*, *Paraglaciecola*, Roseobacteraceae…) | ~11 % | ~7 % | ~4 % |
| Rhodophyta (*Agarophyton* = *G. chilensis*) | 7,5 % | 17,0 % | 30,3 % |
| Cyanobacteria | 0 % | 0 % | 0 % |
| *Homo* (contaminación) | <0,1 % | 0,5 % | <0,1 % |

Interpretación:

- **La fracción sin asignar es una mezcla.** Combina transcritos bacterianos, dominados por *Cobetia*, con lecturas del propio hospedero que no están en la referencia: plastidio, mitocondria o regiones fuera del ensamblaje. Los registros de core_nt usan el nombre actual *Agarophyton chilense*.
- **No hay riesgo de falsas cianobacterias con core_nt:** las lecturas de plastidio se asignan al alga.
- **R25 filtraba mal al hospedero.** Su filtro no incluía "Agarophyton", así que se agregó.
- **El trabajo terminó con código 13 (SIGPIPE en `sort | head`)** después de clasificar las 3 muestras; los reportes están completos.

## 2026-12-13 — R20: importación de conteos

- **Primer intento (46723) fallido:** `fread` detectó `|` como separador de `tx2gene.tsv`. Se corrigió con `sep = "\t"` en todas las lecturas de tablas con IDs `Gchi|…`/`Ahum|…`.
- **Reintento (46733): OK.**
- **Lecturas de mRNA asignadas:**

  | Organismo | Rango | Unidad |
  |---|---|---|
  | Hospedero | 5,6–21,3 % | 0,68–2,65 M pares por muestra |
  | Epífito | 0,33–1,63 % | — |
  | Sin asignar | 64–90 % | — |

- **Señal de *A. humile* en los controles:** los controles tienen 0,33–1,15 % de lecturas de *A. humile*, un nivel similar al de los inoculados (0,68–1,63 %). La carga del epífito debe estimarse solo con los genes específicos del epífito: 4.469 de 38.278 genes de *A. humile*, con CPM máximo en controles < 0,5 y media en inoculados ≥ 1.

## 2026-12-13 — R21–R23: expresión diferencial del hospedero, carga del epífito, conjuntos de genes

- **R21, primer intento (46734) fallido:** `plotPCA(returnData = TRUE)` de DESeq2 1.50 devuelve columnas de `intgroup` duplicadas y ggplot2 aborta. Se eliminaron los duplicados antes del `cbind`. Reintento: R21 46744, R22 46745, R23 46746, todos OK.
- **Genes del hospedero analizados:** 7.567 de 8.042 (≥ 10 lecturas en ≥ 3 muestras).

### R21 · DESeq2 (FDR < 0,05; "arriba"/"abajo" = además |log2FC contraído (ashr)| > 1)

| Contraste | FDR < 0,05 | Arriba | Abajo | Con TIN como covariable | Correlación log2FC |
|---|---|---|---|---|---|
| A · F‑R, I vs C | 1.777 | 127 | 466 | 749 | 0,59 |
| A · F‑S, I vs C | 1.254 | 45 | 310 | 964 | 0,93 |
| A · M‑R, I vs C | 567 | 25 | 96 | 39 | 0,73 |
| A · M‑S, I vs C | 243 | 27 | 42 | 139 | 0,93 |
| A · T‑R, I vs C | 830 | 62 | 200 | 847 | 0,96 |
| A · T‑S, I vs C | 1.653 | 111 | 387 | 1.636 | 0,97 |
| B · F control, S vs R | 337 | 35 | 14 | | |
| B · F infectado, S vs R | 20 | 12 | 4 | | |
| B · M control, S vs R | 633 | 210 | 121 | | |
| B · M infectado, S vs R | 125 | 44 | 16 | | |
| B · T control, S vs R | 34 | 14 | 11 | | |
| B · T infectado, S vs R | 131 | 14 | 15 | | |
| C · F interacción | 1 | 1 | 0 | | |
| C · M interacción | 22 | 14 | 6 | | |
| C · T interacción | 0 | 0 | 0 | | |

- **LRT de cualquier efecto del tratamiento:** 3.424 de 7.567 genes (45 %).
- **LRT de la interacción triple fase × fenotipo × tratamiento:** 4 genes.
- **La infección reprime más genes de los que induce** en los seis grupos (abajo > arriba, 1,5–3,7 veces).
- **Sensibilidad a la integridad del ARN:** los contrastes de tetrasporofitos y de los S son robustos al TIN (r = 0,93–0,97). F‑R y M‑R pierden muchos DEGs al ajustar por TIN (r = 0,59 y 0,73), así que sus listas deben interpretarse con cautela.
- **TIN no refleja el RQN:** las infectadas tienen RQN bajo (3–4 en F y T) pero TIN igual o mayor que los controles (85–95 vs 82–93). El RQN bajo probablemente refleja la mezcla de ARN ribosomal del epífito y bacterias en el perfil del FragmentAnalyzer más que degradación del mRNA del hospedero. Esto es una hipótesis, no está comprobada.
- **PCA (vst, 1.000 genes más variables):** el PC1 separa a las infectadas de F y T (valores negativos) de los controles. Los machos infectados (103–108) se agrupan con los controles. El PC2 separa S (positivo) de R (negativo) en todas las fases, lo que también corresponde al origen geográfico (Niebla/Corral vs Caleta Lenga).

### R22 · Carga del epífito (genes específicos de *A. humile*)

- **Los genes específicos funcionan como marcador:** los 17 controles tienen 0 lecturas, salvo 1 lectura en Usand69.
- **Carga en inoculados:** 0,14–5,5 % de las lecturas del hospedero + epífito.
  - F‑S: 0,7–5,5 %. F‑R: 1,2–2,6 %.
  - T‑S: 0,14–4,1 %. T‑R: 1,3–2,8 %.
  - M‑S: 1,1–1,7 %. M‑R: 0,32–0,49 %.
- **GLM cuasibinomial:** fase F = 3,17, p = 0,079; fenotipo p = 0,27; fase × fenotipo p = 0,56.
- **Razón de odds S/R por fase (emmeans):** la tendencia va siempre en la dirección S > R, pero no es significativa.

  | Fase | Odds ratio S/R | IC 95 % | p |
  |---|---|---|---|
  | F | 1,67 | 0,68–4,10 | 0,26 |
  | M | 3,22 | 0,67–15,4 | 0,14 |
  | T | 1,17 | 0,43–3,17 | 0,75 |

- **DE del epífito sobre S vs R:** se analizaron 1.577 genes. Hubo 0 DEGs en F y T, y 2 en M.

### R23 · fgsea

**Conjuntos curados (Holm dentro de la familia; 16 resultados con p_Holm < 0,05):**

- **Eliminación de ROS** (SOD, catalasa, peroxidasas, peroxirredoxinas, tiorredoxinas, glutarredoxinas, GST; 61 genes):
  - Reprimida por la infección en 5 de los 6 grupos: F‑R, F‑S, M‑R, T‑R y T‑S (NES −1,7 a −2,1).
  - Más alta en S que en R en los tetrasporofitos control (NES +1,9).
  - Interacción en T: la represión es más fuerte en S que en R (NES −1,7).
- **Chaperonas de estrés (HSP; 19 genes):**
  - Inducidas por la infección en T‑R (NES +2,0) y reprimidas en M‑S (−1,9).
  - Interacción en T (−1,6).
  - S < R en F (en control y en infectado).
- **Receptores inmunes (NB‑ARC/LRR/quinasas; 147 genes):** S > R en F control (+1,4) e interacción en F (−1,6).
- **Biosíntesis de fenólicos (4 genes):** reprimida en M‑R.
- **Producción de ROS (NADPH oxidasa), oxilipinas y halogenación (vHPO):** sin cambios significativos.

**GO/KEGG (BH < 0,05):**

- **Infección (familia A):** reprime de forma consistente el ribosoma (map03010), el cloroplasto (GO:0009507/0009536), la biosíntesis de metabolitos secundarios (map01110) y el metabolismo del carbono (map01200). Es una firma general de reducción del crecimiento y la fotosíntesis.
- **Interacción en T (familia C):** procesamiento de proteínas en el retículo endoplásmico (map04141) y proteasoma (map03050) en la dirección S < R.

## 2026-12-14 — Paso 09: Kraken2/Bracken del holobionte (job 46747)

- **Ejecución:** 35/35 tareas OK en n001, de a 2, con 16 CPUs y 500 GB cada una; ~4–5 min por muestra.
- **Bases usadas:** el rRNA se clasificó contra SILVA 138.1 y el mRNA no asignado contra core_nt.
- **mRNA no asignado (core_nt):**
  - Clasificado: 26–50 % (mediana 37 %).
  - Composición global de lo clasificado a nivel de género:

    | Género | % |
    |---|---|
    | *Agarophyton* (hospedero) | 57 % |
    | ***Cobetia*** | 14 % |
    | *Alteromonas* | 5,6 % |
    | *Paraglaciecola* | 2,5 % |
    | *Colwellia* | 2,4 % |
    | *Homo* (contaminación humana) | 2,1 % |
    | *Stenotrophomonas* | 1,5 % |
    | *Gracilaria* | 0,8 % |

  - Hay también asignaciones espurias a plantas terrestres (*Arachis*, *Triticum*), probablemente genes eucariontes conservados.
- **rRNA (SILVA):**
  - Mucha señal de organelos: cloroplasto (orden "Chloroplast" bajo Cyanobacteria) y mitocondria (familia "Mitochondria").
  - Asignaciones eucariontes espurias: *Arachis*, *Capsicum*, *Ammopiptanthus*.
  - *Klebsiella* aparece con abundancia alta (~9,7 M lecturas en total). Es un posible contaminante de reactivos o un artefacto; queda por revisar antes de interpretarlo.
- **Decisión para R25:** conservar solo géneros de Bacteria/Archaea, excluyendo cloroplasto y mitocondria según el linaje del k2report. Los conteos por dominio y organelo se guardan aparte (`<frac>_domain_reads.tsv`). Así no hace falta mantener una lista de nombres de hospedero, epífito o humano.

## 2026-12-14 — R25, primer intento (46748) fallido

- **Causa 1:** ANCOM-BC2 requiere el paquete `microbiome`, que no está instalado en `metaT_R`.
- **Causa 2:** nombres de género repetidos con distinto taxid ("uncultured" en SILVA). `dcast` los contaba como 1.
- **Corrección:** se agregó por taxid con `fun.aggregate = sum` y se añadió el filtro de linaje. Falta instalar `microbiome` y relanzar.

## 2026-12-14 — Entorno temporal `metaT_micro` para R25

- **Decisión del usuario:** no modificar `metaT_R`. En su lugar se crea un entorno aparte, `metaT_micro`, clonado de `metaT_R` y con `bioconductor-microbiome` añadido (`--freeze-installed`).
- **Scripts y trabajos:**
  - El clon y la instalación los hace `scripts/00b_install_microbiome.sh` (job 46789).
  - R25 corre con ese entorno (job 46790): `config/config.sh` ahora acepta `RSCRIPT` desde el entorno.
- **Eliminar al terminar el análisis:** `conda env remove -p ~/.conda/envs/metaT_micro`.

## 2026-12-14 — R25: microbiota del holobionte (job 46790, entorno `metaT_micro`)

- **Ejecución:** entorno creado en 43 min (job 46789). Los avisos de "lockfile" de libmamba vienen del caché compartido y son inocuos. R25 OK en 9 min.
- **Géneros analizados** (Bacteria/Archaea, sin organelos, presentes en ≥ 3 muestras): rRNA 165, mRNA 509. Las lecturas de cloroplasto y mitocondria en SILVA llegan solo a orden o familia, así que no entran a la tabla de géneros.

### Composición (abundancia relativa media dentro de Bacteria/Archaea)

| Fracción | Control | Infectado |
|---|---|---|
| mRNA (activos) | *Cobetia* 46,5 %, *Alteromonas* 18,4 %, *Paraglaciecola* 5,8 %, *Sulfitobacter* 3,4 % | *Colwellia* 20,4 %, *Alteromonas* 11,4 %, *Stenotrophomonas* 10,2 %, *Paraglaciecola* 5,6 %, *Kordia* 4,8 % |
| rRNA (presentes) | *Klebsiella* 35 %, *Colwellia* 7,7 %, *Endomicrobium* 7,5 %, *Cobetia* 7,0 % | *Klebsiella* 30 %, *Colwellia* 17,8 %, *Endomicrobium* 9,2 %, *Myroides* 8,4 %, *Kordia* 6,4 % |

⚠️ **La fracción rRNA está dominada por *Klebsiella* y *Endomicrobium*.**
- Son géneros poco plausibles en un alga marina: *Endomicrobium* es un simbionte de termitas.
- No aparecen entre los activos en mRNA.
- Es probable que sean contaminación de reactivos o asignaciones erróneas de fragmentos de rRNA contra SILVA SSU.
- Por eso se toma **la fracción mRNA (core_nt) como la principal** para interpretar.

### Diversidad alfa (Shannon), ANOVA de 3 vías

- **mRNA:** tratamiento F = 20,6, p = 0,0001. La diversidad **sube** con la infección (media 1,85 → 2,60), porque se pierde la dominancia de *Cobetia*. Fase × fenotipo × tratamiento p = 0,039.
- **rRNA:** tratamiento F = 21,6, p = 0,0001. La diversidad baja (2,41 → 2,06). Está afectada por el artefacto de *Klebsiella*.

### Beta (Aitchison), PERMANOVA por términos, 9.999 permutaciones

| Término | mRNA R² (p) | rRNA R² (p) |
|---|---|---|
| Fase | 0,108 (0,0002) | 0,106 (0,0001) |
| Fenotipo | 0,037 (0,02) | 0,061 (0,0002) |
| **Tratamiento** | **0,203 (0,0001)** | **0,215 (0,0001)** |
| Fase × fenotipo | 0,055 (0,054) | 0,064 (0,003) |
| Fase × tratamiento | 0,085 (0,0009) | 0,098 (0,0001) |
| Fenotipo × tratamiento | 0,034 (0,03) | 0,051 (0,0006) |
| Fase × fenotipo × tratamiento | 0,044 (0,21) | 0,059 (0,006) |

- **Dispersión (betadisper):** no difiere entre grupos (mRNA p = 0,36; rRNA p = 0,07). El efecto de PERMANOVA refleja composición y no dispersión.

### ANCOM-BC2, I vs C dentro de fenotipo, ajustado por fase

Se cuentan los géneros con q < 0,05 que además son robustos y pasan la prueba de sensibilidad.

| | mRNA R | mRNA S | rRNA R | rRNA S |
|---|---|---|---|---|
| Suben con la infección | 6 | 11 | 4 | 4 |
| Bajan con la infección | 41 | 35 | 2 | 7 |

- **Bajan en ambos fenotipos (mRNA):** ***Cobetia*** (log-FC ≈ −4,4), *Spongiibacter*, *Alcanivorax*, *Antarctobacter*, *Celeribacter*, *Zhongshania*, *Neptuniibacter* (R) y *Aureispira* (S).
- **Suben:** sobre todo **Flavobacteriaceae** (*Kordia* +6,4 en S, *Allomuricauda*, *Flagellimonas*, *Maribacter*, *Algibacter*, *Winogradskyella*, *Arenibacter*, *Dokdonia*), además de Planctomycetes (*Rhodopirellula*, *Rosistilla*), *Colwellia* y *Pseudoalteromonas*.
- **Diferencia entre fenotipos:** en S suben más géneros, 11 frente a 6 en R. En S, *Kordia* (+6,4, también +6,9 en rRNA) es la señal más fuerte.

## 2026-12-14 — Auditoría global

- **Resultados:** se revisaron todos los scripts; los resultados ya obtenidos siguen siendo válidos. El detalle está en `docs/AUDITORIA.md`.
- **Corrección estadística:** en R22, la corrección de Holm se aplicaba dentro de cada fase, donde hay una sola prueba, así que no corregía nada. Ahora se aplica entre las 3 fases. No cambia ninguna conclusión.
- **Correcciones de documentación y reproducibilidad (no cambian resultados):**
  - `config.sh`: variables no usadas marcadas como tales.
  - `run_stage2.sh`: R25 y R30 corren en `metaT_micro` y se ajustaron las dependencias.
  - SILVA corregida a 138.1 en la documentación.
  - Nota de diferencias diseño vs ejecución en PIPELINE.md.
- **Exportación:** se escribió `scripts/R/30_export_tables.R` para exportar todas las tablas. Pendiente de aprobación para ejecutar.

## 2026-12-14 — R30: exportación de tablas (jobs 46792–46795)

- **Instalación:** `openxlsx` 4.2.9 en el entorno temporal `metaT_micro` (job 46792).
- **Corridas de R30:**
  - Primera (46793): OK, pero `fwrite` ponía comillas en los textos.
  - 46794: se quitaron las comillas.
  - 46795: las columnas originales de DESeq2 quedan primero y la anotación al final.
- **Salida:** `results/tables/` (139 MB, 102 archivos más `INDEX.tsv`) y 6 libros Excel (QC, DESeq2_host, Epiphyte, Genesets, Kraken_rrna, Kraken_mrna).
- **Verificación:** los DEGs con TIN como covariable reproducen exactamente el resumen de R21 (F‑R 749, M‑R 39, T‑S 1.636).
- **Nombres de términos:** se obtuvieron para 4.935 de 4.965 filas KEGG y para 59.970 de 66.345 filas GO. Las que faltan son términos obsoletos en GO.db.

## 2026-12-14 — Paquete para GitHub

- **`docs/RESULTS.md`:** resultados detallados en tablas Markdown. Lo genera `scripts/make_results_md.py` a partir de `results/tables/`.
- **Paquete del repositorio:** `results/Usandizaga_metaT_github.zip` (45 MB comprimido, 139 MB descomprimido, 153 archivos). Incluye:
  - documentación (.md);
  - scripts;
  - configuración;
  - manifiesto y estadísticas de mapeo;
  - todas las tablas de `results/tables/` y las figuras en PDF.
- **Excluido:** datos crudos, referencias, BAM/FASTQ, logs, la presentación .pptx y la planilla .xlsx del servicio. Se verificó que no hay credenciales ni correos.
