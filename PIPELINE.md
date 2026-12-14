# Pipeline metatranscriptómico — *G. chilensis* × *A. humile* (Usandizaga)

> **Nota (auditoría 2026-12-14):** este es el documento de *diseño* original. Lo que realmente se ejecutó está en
> README.md, docs/METHODS.md y docs/ANALYSIS_LOG.md. Diferencias con este diseño: (1) el índice de Salmon **no**
> incluye organelos (decisión del 2026-12-12); (2) la base SILVA es la **138.1** (`kraken2-build --special silva`), no
> la 138.2; (3) el mRNA no asignado se clasifica con **core_nt**, no con la base estándar; (4) el co-ensamblaje
> (paso 10) no se ejecutó; (5) R25 corre en el entorno temporal `metaT_micro`.

Borrador 2026-12-11. Todo corre en Slurm (ver `/home/mmoreno/CLAUDE.md`). Scripts en `scripts/`, configuración en `config/`.

## 0. Glosario

### Códigos de las muestras

| Código | Significa |
|---|---|
| **F** | Gametofito femenino (haploide) |
| **M** | Gametofito masculino (haploide) |
| **T** | Tetrasporofito (diploide) |
| **R** | Cepa resistente al epífito |
| **S** | Cepa sensible al epífito |
| **C** | Control (sin *Acrochaetium*) |
| **I** | Infectado (inoculado con *Acrochaetium*) |
| **Grupo** | Combinación fase_fenotipo_tratamiento. Ej.: **F_S_I** = hembras sensibles infectadas. Hay 12 grupos. |

### Cómo leer las comparaciones

| Notación | En palabras | Ejemplo |
|---|---|---|
| **I vs C** | ¿Qué genes cambian cuando la cepa se infecta? | *T_S: I vs C* = tetrasporofitos sensibles infectados comparados con tetrasporofitos sensibles control |
| **S vs R** | ¿En qué se diferencian una cepa sensible y una resistente de la misma fase, con el mismo tratamiento? | *M_C: S vs R* = machos sensibles control comparados con machos resistentes control |
| **(I−C)<sub>S</sub> − (I−C)<sub>R</sub>** (interacción) | ¿La sensible **responde distinto** a la infección que la resistente? Se calcula el cambio por infección en S, el cambio por infección en R, y se restan. Si da 0, ambas responden igual. | En machos, los fenoles suben con la infección en R (×1,47) y no cambian en S (×0,88): eso es una interacción |
| **Familia A / B / C** | Conjunto de comparaciones del mismo tipo (A = todas las I vs C; B = todas las S vs R; C = todas las interacciones). La corrección por pruebas múltiples se hace dentro de cada familia, como en la química. | — |
| **Interacción de 3 vías** | ¿El efecto de la infección depende *a la vez* de la fase y del fenotipo? Es la misma pregunta que el F₂,₃₄ = 9,0 del H₂O₂ en el MS. | — |

### Términos estadísticos

| Término | Qué es |
|---|---|
| **DEG** | Gen diferencialmente expresado: gen cuyo nivel cambia significativamente entre los dos grupos comparados. |
| **log2FC** | Cuánto cambia un gen, en escala log2. +1 = el doble; −1 = la mitad; 0 = sin cambio. Es el equivalente de la "razón de medias geométricas" del MS. |
| **log2FC encogido (shrunk)** | log2FC corregido para que los genes con pocas lecturas no muestren cambios exagerados. |
| **p-valor / padj (FDR)** | padj es el p-valor corregido por haber probado ~8.000 genes a la vez (Benjamini–Hochberg). Se considera significativo si padj < 0,05. |
| **Holm** | La misma corrección que usa el MS para la química; aquí se aplica a los conjuntos de genes (pocas pruebas). |
| **LRT** | Prueba de razón de verosimilitud: compara un modelo con y sin un factor para preguntar si ese factor importa en general, sin elegir un grupo concreto. |
| **Conjunto de genes** | Grupo de genes con la misma función. Ej.: "antioxidantes" = SOD + catalasa + peroxidasas + glutatión-S-transferasas… |
| **fgsea / NES** | Prueba si un conjunto de genes, *en bloque*, sube o baja. NES > 0 = el conjunto sube en el primer grupo de la comparación; NES < 0 = baja. |
| **PCA** | Gráfico que resume las 35 muestras en 2 ejes; muestras parecidas quedan juntas. Sirve para detectar muestras atípicas. |

### Términos de procesamiento

| Término | Qué es |
|---|---|
| **rRNA / mRNA** | rRNA = ARN ribosomal (no informa de expresión génica, pero sí de qué organismos hay). mRNA = ARN mensajero (expresión de genes). |
| **Mapeo secuencial vs competitivo** | Secuencial: primero se busca cada lectura en el hospedero y lo que sobra se busca en el epífito. Competitivo: cada lectura se compara con ambos a la vez y se asigna al que más se parece. El competitivo evita que lecturas del hospedero se cuenten como epífito. |
| **Mapeo cruzado** | Lecturas de un organismo que se asignan por error al otro porque sus genes se parecen (ambos son algas rojas). |
| **Señuelo (decoy)** | El genoma completo del hospedero se agrega como "trampa", para que las lecturas de zonas no génicas no se asignen a genes equivocados. |
| **Organelos** | Plastidio y mitocondria, con genoma propio. Hay que incluirlos para que sus lecturas no se confundan con bacterias. |
| **RQN / TIN** | Medidas de integridad del ARN (1–10 o 0–100). RQN se mide en el laboratorio; TIN se calcula desde las lecturas. ARN degradado puede crear falsas diferencias. |
| **Carga del epífito** | % del mRNA de una muestra que pertenece a *A. humile*. Mide cuánto epífito activo hay. |
| **Holobionte** | Alga + todos los organismos asociados (bacterias, hongos, diatomeas). |
| **Poli-A vs depleción de rRNA** | Dos formas de preparar la librería. Poli-A captura casi solo mRNA de eucariontes (pierde el de bacterias). Depleción de rRNA conserva el mRNA bacteriano. |
| **PERMANOVA** | Prueba si la composición de la comunidad microbiana difiere entre grupos (análogo al ANOVA, pero para comunidades). |
| **ANCOM-BC2** | Prueba qué géneros bacterianos cambian de abundancia entre grupos. |

## 0.1 Datos disponibles (revisado 2026-12-11)

| Archivo | Contenido | Uso en el pipeline |
|---|---|---|
| `bowtie2_Gchi_host_screen.zip` (62,7 GiB) | 35 BAM ordenados + índice, mapeo contra el genoma de Gchi | **Contiene la librería completa**: bowtie2 corrió sin `--no-unal`, así que el BAM guarda las lecturas mapeadas *y* las no mapeadas, con su calidad original y sin recortar. De aquí se regeneran los FASTQ (paso 03) y se calcula el TIN (paso 08). |
| `bowtie2_Ahum_epi_screen.zip` (45,2 GiB) | 35 BAM ordenados + índice, mapeo de las lecturas no-hospedero contra *A. humile* | Subconjunto del anterior; no hace falta para la ruta B. Sirve para comparar con el mapeo original y para revisar Usand87. |
| Genoma, GTF y proteínas de Gchi; ORFs de Ahum | Referencias | Pasos 06, 08 y 11 |

No vienen los FASTQ crudos ni los FASTQ de lecturas no mapeadas (`un-conc`).

**Verificado 2026-12-11** (`scripts/checks/check_adapters.sh`, en Slurm; 200 mil lecturas por fracción, Usand57 = control y Usand77 = infectada):

| Muestra | Fracción | Largo | Con adaptador TruSeq | Con cola poli-G |
|---|---|---|---|---|
| Usand57 | mapeadas | 151 pb (100 %) | 10,5 % | 0,02 % |
| Usand57 | no mapeadas | 151 pb (100 %) | **44,7 %** | **12,6 %** |
| Usand77 | mapeadas | 151 pb (100 %) | 5,0 % | 0,03 % |
| Usand77 | no mapeadas | 151 pb (100 %) | **27,8 %** | **12,0 %** |

Todas las lecturas miden 151 pb, así que **no hubo recorte previo**, ni en BCL Convert ni después. El adaptador TruSeq aparece en buena parte de las lecturas no mapeadas, y la cola poli-G (lectura sin señal en la química de 2 colores del NextSeq) en ~12 %. No se detectó adaptador Nextera.

Consecuencias:
- El recorte de adaptadores y poli-G (paso 04, fastp) es **necesario**, y probablemente subirá el % de mapeo al hospedero.
- Tanto adaptador indica insertos cortos (< 151 pb), lo que es coherente con ARN fragmentado. Hay que revisar, tras el paso 04, si el largo de inserto se asocia al RQN o al tratamiento.
- Los Illumina FASTQ traen solo lecturas *passing filter*. "Sin recorte" significa sin recorte de adaptadores ni de calidad adicional.

**Ruta A (rápida, preliminar):** contar directo sobre los BAM existentes. `featureCounts` con el GTF para Gchi y `samtools idxstats` para Ahum, y luego R 21–23. Arrastra los problemas del mapeo original (cruce entre las dos algas, lecturas empalmadas perdidas, rRNA y adaptadores sin quitar).
**Ruta B (recomendada):** regenerar los FASTQ desde el BAM del hospedero (`samtools collate | samtools fastq`) y correr el pipeline completo (04→07…). La ruta A puede usarse como comparación de robustez.

## 1. De las preguntas del MS a los análisis

El MS plantea que la inoculación cambia los indicadores oxidativos y la expresión génica, y que la respuesta difiere entre cepas resistentes (R) y sensibles (S) y entre fases. La química ya está analizada con un modelo de 12 grupos y dos familias de 6 contrastes planificados (Holm). El transcriptoma replica **ese mismo esqueleto** para que ambos niveles se lean juntos.

| Pregunta (MS) | Análisis | Script |
|---|---|---|
| ¿La infección cambia la expresión del hospedero, y según fase/fenotipo? | DESeq2 `~0+group`; familia A: I vs C dentro de fase × fenotipo (6) | `R/21` |
| ¿Difieren R y S, en control y en infectado? | Familia B: S vs R dentro de fase × tratamiento (6) | `R/21` |
| ¿La respuesta a la infección difiere entre R y S? | Familia C: interacción (I−C)<sub>S</sub> − (I−C)<sub>R</sub> por fase (3); LRT de 3 vías (análogo al F₂,₃₃ del MS) | `R/21` |
| ¿Se activan las rutas que explican el H₂O₂ y los fenoles? | fgsea con conjuntos curados (NADPH oxidasa, antioxidantes, LOX/fosfolipasas/oxilipinas, shikimato/PAL/PKS III, haloperoxidasas) + GO/KEGG | `R/23` |
| ¿Concuerda la expresión con la química? | Razones I/C de química vs NES por grupo; correlación por muestra si los tubos coinciden | `R/24` |
| ¿Las cepas "resistentes" llevan menos epífito? | Carga de *A. humile* (mRNA específico) ~ fase × fenotipo, solo infectadas | `R/22` |
| ¿Qué hace el epífito sobre hospederos R vs S? | DESeq2 del epífito, S vs R por fase; CAZymes de degradación de agar | `R/22` |
| ¿Responde el holobionte (bacterias) o solo el alga? | rRNA SSU (quién está) + mRNA no asignado (quién está activo): PERMANOVA, ANCOM-BC2 | `09`, `10`, `R/25` |

Expectativas concretas desde los resultados químicos, útiles como hipótesis para el transcriptoma:
- **Tetrasporofitos:** el H₂O₂ sube en R (×1,36) y en S (×1,73). Se espera inducción de NADPH oxidasa / haloperoxidasas, o represión de antioxidantes, más marcada en S.
- **Gametofitos femeninos:** los fenoles caen al 35–52 %. Se esperan cambios en la ruta shikimato/fenilpropanoide, o señales de consumo de antioxidantes.
- **Gametofitos masculinos R:** los fenoles suben (×1,47), lo opuesto a S. Es el candidato más claro a una interacción R × S.
- **Control de machos S:** tiene H₂O₂ ~3× mayor que los demás controles. Hay que revisar si es también atípico en el PCA del transcriptoma, y además tiene n = 2.

## 2. Flujo

```
FASTQ (IMR o regenerados del BAM hospedero) ─03─▶ fastp/FastQC/MultiQC ─04─▶ RiboDetector ─05─┬─ rRNA ──▶ Kraken2-SILVA ─09a/09─▶ composición
                                                                                           └─ mRNA ─▶ Salmon dual competitivo ─06/07─┐
  Gchi CDS + Ahum ORFs + organelos, genoma Gchi como señuelo                                                                       │
        ├─ Gchi ─▶ DESeq2 (familias A/B/C, LRT, sensibilidad TIN) ─R21─▶ fgsea conjuntos curados/GO/KEGG ─R23─▶ integración química ─R24
        ├─ Ahum ─▶ filtro de fondo (controles) ─R20─▶ carga + DE epífito ─R22
        └─ no asignado ─▶ Kraken2 ─09─▶ [co-ensamblaje MEGAHIT + eggNOG/dbCAN ─10─] ─▶ R25
  BAM hospedero existente ─08─▶ RSeQC TIN (integridad del ARN)          Anotación Gchi/Ahum: eggNOG, Pfam, dbCAN ─11─
```

Para lanzar todo: `bash scripts/run_pipeline.sh` (solo hace `sbatch` con dependencias). Los arrays usan `%3–%4` tareas simultáneas para dejar capacidad a otros usuarios.

## 3. Decisiones que cambian respecto del pipeline original (docx)

1. **Mapeo competitivo en vez de secuencial.** Hospedero y epífito son ambos Rhodophyta. Con bowtie2 secuencial, las lecturas de genes conservados del hospedero que no mapean a Gchi caen en Ahum. La prueba está en los datos: **los 17 controles, sin epífito, tienen 34–132 mil lecturas "Ahum"** (0,12–0,6 % del total; infectadas 0,26–3,1 %). Con Salmon y un índice conjunto, más el genoma como señuelo, cada lectura va al mejor organismo. Además, los genes Ahum que aparecen en controles se marcan como fondo y se excluyen de la carga y de la DE del epífito (`R/20`).
2. **Quitar el rRNA antes de cuantificar.** Entre el 7 % y el 60 % de las lecturas no-hospedero eran rRNA (columna de tu xlsx), porque el genoma está enmascarado y no tiene rDNA. Esto infla y vuelve variables los denominadores. El rRNA no se descarta: es el mejor dato de composición del holobionte.
3. **Incluir los organelos.** El 26–77 % de las lecturas no mapeaba al genoma de Gchi. Parte es rRNA y parte, probablemente, transcritos de plastidio y mitocondria, ausentes del genoma "masked.deconta". Sin ellos, Kraken2 asignaría lecturas plastidiales a cianobacterias. **Pendiente:** bajar los genomas de organelos de *G. chilensis* (o el pariente más cercano en NCBI) a `references/organelles/organelles.fa`.
4. **Empalme.** El 24 % de los genes de Gchi (1.963 de 8.042) tiene intrones, y bowtie2 end-to-end no alinea lecturas empalmadas. Salmon contra los CDS lo resuelve. Si se quieren BAM genómicos para visualizar, usar HISAT2 (disponible).
5. **Integridad del ARN como covariable de sensibilidad (TIN).** Ver la advertencia 2.

## 4. Advertencias de diseño (discutir antes de interpretar)

1. **Fenotipo confundido con origen.** Todas las cepas R vienen de Caleta Lenga; las S, de Niebla y Corral. Un efecto "R vs S" puede ser un efecto de población. No se puede separar con este diseño. Dentro de S se puede comparar Niebla vs Corral como control parcial (F_S y T_S tienen ambos orígenes). Conviene declararlo en el MS.
2. **RQN confundido con tratamiento en F y T.** Las infectadas F/T tienen RQN de 3,0–4,3 y sus controles, de 4,7–7,4. En cambio, los machos infectados (103–108) tienen RQN de 4,1–9,5, y su numeración sugiere otro lote. La degradación produce DEGs falsos, sobre todo en genes largos y en el sesgo 3′. Por eso se hace el análisis de sensibilidad con TIN (`08`, `R/21`). Si los machos se procesaron en otro lote, el contraste I vs C en machos incluye también ese lote.
3. **Tamaño de muestra.** n = 3 por grupo (2 en M_S_C), frente a n = 5 de la química en infectadas. La potencia por contraste es baja: hay que priorizar conjuntos de genes y tamaños de efecto, no solo el recuento de DEGs.
4. **Tipo de librería.** IMR recibió ARN total. Si la librería fue de **selección poli-A**, el mRNA bacteriano está casi ausente y la parte "holobionte funcional" (paso 10) no se sostiene; quedaría solo la composición por rRNA. Si fue con **depleción de rRNA** (Ribo-Zero), sí se puede analizar. Hay que confirmarlo con IMR. La proporción alta de rRNA que se observa sugiere poli-A con mala eficiencia, o depleción incompleta.
5. **Usand87.** Entraron al mapeo del epífito 31,67 M de lecturas, casi igual al total de la biblioteca (31,67 M), aunque 14,8 M habían mapeado al hospedero. La razón entrada/no mapeadas es 1,88, frente a 1,05–1,43 en las demás muestras. Además tiene la menor concentración (3,6 ng/µl) y un RQN de 10,0. Revisar si los archivos *un-conc* de esa muestra son correctos. El paso 03 lo verifica al regenerar las lecturas.
6. **Referencia de sexo.** La anotación proviene de un proyecto de cromosomas sexuales ("M9"). Si M9 es un macho, los genes del cromosoma U (femenino) no están en la referencia, y eso sesga las comparaciones entre fases. Confirmar el sexo de M9.
7. **Transcriptoma de *A. humile*.** Proviene de ORFs TransDecoder de un ensamblaje Trinity (44.623 ORFs), posiblemente de cultivo no axénico. Conviene clasificar los contigs con Tiara/Kraken2 y retirar los bacterianos antes de interpretar.

## 5. Pasos y recursos

| Paso | Script | Recursos por tarea | Depende de |
|---|---|---|---|
| 00 entornos (`metaT_tools`, `metaT_R`) | `00_setup_envs.sh` | 4 CPU, 16 GB | – |
| 02 descomprimir pantallas bowtie2 | `02_unpack_screens.sh` | 2 CPU | descarga |
| 03 FASTQ (IMR o desde BAM) | `03_get_reads.sh` (array 35 %4) | 8 CPU, 16 GB | 02 |
| 04 fastp + FastQC + MultiQC | `04_qc_trim.sh` | 8 CPU, 16 GB | 03 |
| 05 RiboDetector | `05_rrna_split.sh` | 8 CPU, 24 GB | 04 |
| 06 índice Salmon dual | `06_salmon_index.sh` | 16 CPU, 32 GB | organelos |
| 07 Salmon quant | `07_salmon_quant.sh` | 8 CPU, 16 GB | 05, 06 |
| 08 TIN (RSeQC) | `08_rna_integrity_tin.sh` (%6) | 2 CPU, 8 GB | 02 |
| 09a/09 Kraken2 SILVA + estándar | `09a_*`, `09_*` (%3) | 8 CPU, 80 GB* | 07 |
| 10 co-ensamblaje microbiano | `10_microbial_coassembly.sh` | n001, 32 CPU, 300 GB | 09 + librería ≠ poli-A |
| 11 anotación Gchi/Ahum | `11_annotate_hosts.sh` | 24 CPU, 64 GB | 00 |
| 20–25 R | `12_run_R.sh scripts/R/NN_*.R` | 4 CPU, 32 GB | ver `run_pipeline.sh` |

\*Ajustar al tamaño de `hash.k2d` de la base estándar.

Software reutilizado del clúster: Salmon 1.10.3 (entorno `funannotate`), Fastp, FastQC, MultiQC 1.33, Kraken2/Bracken, MEGAHIT 1.2.9, Prodigal 2.6.3, Tiara, eggNOG-mapper 2.1.15 (eggNOG 5.0.2), InterProScan 5.78, dbCAN 5.2.9, SAMtools 1.20 y SILVA 138.2. Se instala solo lo que falta (RiboDetector, RSeQC y paquetes de R) en entornos propios.

## 6. Pendientes / preguntas

- [ ] Tipo de librería de IMR (poli-A vs depleción de rRNA) y kit. ¿Hay FASTQ crudos de IMR? Si no, se regeneran desde el BAM.
- [ ] ¿Los talos de ARN son los mismos tubos que los de la química? (decide el nivel de integración en `R/24`). Necesito la tabla de química por tubo (`data/chemistry.csv`).
- [ ] Tiempo de incubación (también falta en el MS §2.1) y fecha/lote de extracción de los machos 103–108.
- [ ] Genomas de organelos de *G. chilensis* / *A. humile* (o parientes).
- [ ] Sexo de la referencia M9.

## 7. Borrador §2.6 (inglés, completar con valores reales)

> **2.6 Metatranscriptome sequencing and analysis.** Total RNA was extracted with TRIzol from [n = 35] thalli (three per phase × phenotype × treatment group; two for sensitive male controls), quality-checked on a Fragment Analyzer (RQN) and sequenced at the Integrated Microbiome Resource (Dalhousie University) on an Illumina NextSeq 2000 (2 × 150 bp) after [poly(A) selection / rRNA depletion with …]. Reads were trimmed with fastp [v] and ribosomal reads were separated with RiboDetector [v]. Non-ribosomal reads were quantified with Salmon 1.10.3 against a combined index of the *G. chilensis* gene models [ref], the *A. humile* transcriptome [ref] and [organellar genomes], using the *G. chilensis* genome as decoy, so that each read was assigned competitively to host or epiphyte. *A. humile* genes detected in uninoculated controls were treated as cross-mapping background and excluded from epiphyte analyses. Host gene counts were analysed with DESeq2 [v] in R 4.5.3 using a cell-means model with the 12 phase × phenotype × treatment groups and the same two families of six planned contrasts used for the oxidative indicators (inoculated vs control within each phase × phenotype combination, and sensitive vs resistant within each phase × treatment combination), plus the phenotype × treatment interaction within each phase. Genes with FDR < 0.05 (Benjamini–Hochberg) were considered differentially expressed, and fold changes were shrunk with ashr. Because RNA integrity differed between inoculated and control samples, results were re-estimated with the median transcript integrity number (TIN, RSeQC) as a covariate. Genes were annotated with eggNOG-mapper 2.1.15, InterProScan (Pfam) and dbCAN, and gene sets for ROS production, ROS scavenging, oxylipin/lipid metabolism and phenolic biosynthesis were tested with fgsea, Holm-adjusting within each contrast family. Epiphyte load was the proportion of mRNA reads assigned to epiphyte-specific genes, modelled with a quasi-binomial GLM (phase × phenotype). The associated microbiota was profiled from ribosomal reads with Kraken2/Bracken against SILVA 138.2 [and, from non-host mRNA, by co-assembly with MEGAHIT and annotation with eggNOG-mapper]; community differences were tested with PERMANOVA on Aitchison distances (vegan) and differential abundance with ANCOM-BC2.
