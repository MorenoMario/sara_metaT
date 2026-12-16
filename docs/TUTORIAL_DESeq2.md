# Tutorial: cómo correr DESeq2 (y cómo se hizo en este proyecto)

Este tutorial explica, paso a paso, el análisis de expresión diferencial del **hospedero**
(*G. chilensis*) tal como está implementado en:

| Paso | Script | Qué hace |
|---|---|---|
| 1 | `scripts/R/20_import_counts.R` | Lee los `quant.sf` de Salmon con **tximport** y separa hospedero / epífito |
| 2 | `scripts/R/21_DE_host.R` | Ajusta **DESeq2**, calcula los 15 contrastes (A, B, C), los 2 LRT y la sensibilidad a TIN |
| — | `scripts/12_run_R.sh` | Envoltorio Slurm para correr cualquier script R |
| 3 | `scripts/R/30_export_tables.R`, `31_friendly_tables.R` | Exporta a Excel (tablas técnicas y legibles) |

Cada bloque de código de abajo es el código real del proyecto (a veces simplificado), con la explicación al lado.

---

## 0. Lo mínimo que hay que entender

DESeq2 trabaja con **conteos crudos** (número de lecturas por gen y muestra), nunca con TPM ni con
conteos ya normalizados. Para cada gen ajusta un modelo binomial negativo:

```
conteo(gen, muestra) ~ NB( media = s_muestra × q(gen, grupo),  dispersión = α_gen )
```

- `s_muestra` = **size factor**: corrige por profundidad de secuenciación (cuántas lecturas tuvo cada muestra).
- `q(gen, grupo)` = expresión "real" del gen en ese grupo; en escala log2 es lo que se compara.
- `α_gen` = **dispersión**: variabilidad biológica entre réplicas de ese gen. Se estima *usando las 35
  muestras*, y se "encoge" hacia una tendencia común (muy importante con n = 3).

Un **contraste** es una pregunta sobre las medias de los grupos (p. ej. Infectado − Control). DESeq2
entrega para cada gen: log2 fold change, error estándar, estadístico de Wald, p-valor y p ajustado (FDR, BH).

---

## 1. Entorno y ejecución

Todo se corre en Slurm (nunca en `maccartney-front`):

```bash
# R 4.5 + Bioconductor (DESeq2 1.50.2, tximport 1.38.2, ashr 2.2-63)
sbatch -J R20 scripts/12_run_R.sh scripts/R/20_import_counts.R
sbatch -J R21 --dependency=afterok:<jobid_R20> scripts/12_run_R.sh scripts/R/21_DE_host.R
```

`12_run_R.sh` pide 4 CPU / 32 GB en `n001`, ejecuta `Rscript --vanilla <script>` y guarda
`logs/sessionInfo_<script>.txt` con las versiones exactas de los paquetes.

Para explorar de forma **interactiva** (pruebas cortas):

```bash
srun -p basic -w n001 -c 2 --mem=16G --pty ~/.conda/envs/metaT_R/bin/R
```

---

## 2. Entradas

**a) Tabla de muestras** — `config/samples.tsv` (35 filas):

```
sample   sample_id life_stage          phase ploidy  phenotype treatment strain_origin bio_replicate group RQN ...
Usand57  57        Female_gametophyte  F     haploid Sensitive Control   Niebla        1             F_S_C 5.7
```

**b) Cuantificación de Salmon** — `results/07_salmon/<muestra>/quant.sf` (una por muestra):

```
Name                Length  EffectiveLength  TPM        NumReads
Gchi|Gchil7425.t1   303     118.000          46.170375  11.000
```

`NumReads` son conteos *estimados* (pueden tener decimales porque Salmon reparte lecturas ambiguas).

**c) Tabla transcrito → gen** — `references/salmon_dual/tx2gene.tsv` (sin cabecera, separada por TAB):

```
Gchi|Gchil7425.t1   Gchi|Gchil7425   Gchi
```

> ⚠️ Los IDs contienen `|`. Al leer con `fread` hay que forzar `sep = "\t"`; si no, `fread` puede
> tomar `|` como separador (este error ocurrió y se corrigió en el script 31).

---

## 3. Paso 1 — tximport (`20_import_counts.R`)

```r
library(tximport); library(data.table)
meta <- fread("config/samples.tsv")
meta[, `:=`(phase     = factor(phase, c("F","M","T")),
            phenotype = factor(phenotype, c("Resistant","Sensitive")),
            treatment = factor(treatment, c("Control","Infected")))]
meta[, group := factor(paste(phase, substr(phenotype,1,1), substr(treatment,1,1), sep = "_"))]
# -> 12 grupos: F_R_C, F_R_I, F_S_C, ..., T_S_I

files <- file.path("results/07_salmon", meta$sample, "quant.sf"); names(files) <- meta$sample
t2g   <- fread("references/salmon_dual/tx2gene.tsv", header = FALSE, sep = "\t",
               col.names = c("tx","gene","organism"))
txi   <- tximport(files, type = "salmon", tx2gene = t2g[, .(tx, gene)], countsFromAbundance = "no")
```

Qué hace `tximport`:

- Suma los `NumReads` de los transcritos de un mismo gen → `txi$counts` (gen × muestra).
- Guarda también `txi$length`: la longitud efectiva media del gen en *cada muestra*. DESeq2 la usa como
  **offset** para corregir sesgos de longitud/GC por muestra (por eso se usa `countsFromAbundance = "no"`
  junto con `DESeqDataSetFromTximport`, que es la forma recomendada por los autores).

Luego se separa por organismo según el prefijo del ID:

```r
org <- sub("\\|.*", "", rownames(txi$counts))   # "Gchi", "Ahum" u "Org"
txi_host <- lapply(txi[c("abundance","counts","length")], function(m) m[org == "Gchi", ])
txi_host$countsFromAbundance <- "no"
saveRDS(list(meta = meta, txi_host = txi_host, txi_epi = txi_epi), "results/20_counts/txi_dual.rds")
```

¿Por qué separar? El índice de Salmon fue **competitivo** (hospedero + epífito juntos) para que cada
lectura vaya al organismo correcto, pero la DE del hospedero se hace solo con genes `Gchi` (7.901 genes),
así los size factors no dependen de cuánto epífito hay en la muestra.

---

## 4. Paso 2 — crear el objeto DESeq2 y filtrar (`21_DE_host.R`)

```r
library(DESeq2)
d    <- readRDS("results/20_counts/txi_dual.rds")
meta <- as.data.frame(d$meta); rownames(meta) <- meta$sample

dds  <- DESeqDataSetFromTximport(d$txi_host, colData = meta, design = ~ 0 + group)
keep <- rowSums(counts(dds) >= 10) >= 3        # ≥10 lecturas en ≥3 muestras
dds  <- DESeq(dds[keep, ])                     # 7.901 -> 7.567 genes
saveRDS(dds, "results/21_DE_host/dds_group.rds")
```

### El diseño `~ 0 + group`

Es un modelo de **medias por celda**: un coeficiente por cada uno de los 12 grupos
(`groupF_R_C`, `groupF_R_I`, …, `groupT_S_I`), sin intercepto. Ventaja: cualquier pregunta se escribe como
una combinación de esas 12 medias (ver §5), y es el mismo esquema usado para la química (H₂O₂, fenoles).

Ver los coeficientes:

```r
resultsNames(dds)
#  [1] "groupF_R_C" "groupF_R_I" "groupF_S_C" "groupF_S_I" "groupM_R_C" "groupM_R_I"
#  [7] "groupM_S_C" "groupM_S_I" "groupT_R_C" "groupT_R_I" "groupT_S_C" "groupT_S_I"
```

### El filtro previo

`≥10 lecturas en ≥3 muestras` (3 = n mínimo por grupo) quita genes casi sin lecturas, que no aportan
poder y solo agregan tests. Es independiente del diseño (no mira a qué grupo pertenece cada muestra).

### Qué hace `DESeq()` por dentro (en orden)

| Paso interno | Función | Resultado en este proyecto |
|---|---|---|
| Size factors (con offset de longitud de tximport) | `estimateSizeFactors` | factores 0,45–1,67 |
| Dispersión gen a gen → tendencia → encogimiento | `estimateDispersions` | mediana 0,062; ajuste paramétrico |
| Ajuste GLM y test de Wald | `nbinomWaldTest` | 0 genes sin converger |
| Outliers (distancia de Cook) | automático | 6 genes con p = NA |

---

## 5. Paso 3 — contrastes (vectores de pesos)

Con `~ 0 + group`, un contraste es un **vector de 12 números**, uno por grupo. El script los arma con:

```r
g   <- levels(dds$group)
vec <- function(plus, minus) {
  v <- setNames(numeric(length(g)), paste0("group", g))
  v[paste0("group", plus)]  <-  1 / length(plus)
  v[paste0("group", minus)] <- v[paste0("group", minus)] - 1 / length(minus)
  v
}
```

### Las tres familias

| Familia | Pregunta | Ejemplo (machos) | Vector |
|---|---|---|---|
| **A** (6) | Infectado vs Control, dentro de fase × fenotipo | `A_M_S_IvsC` | M_S_I = +1, M_S_C = −1 |
| **B** (6) | Sensible vs Resistente, dentro de fase × tratamiento | `B_M_C_SvsR` | M_S_C = +1, M_R_C = −1 |
| **C** (3) | Interacción: (I−C)ₛ − (I−C)ᵣ dentro de fase | `C_M_interaction` | M_S_I = +1, M_S_C = −1, M_R_I = −1, M_R_C = +1 |

```r
C <- list()
for (ph in c("F","M","T")) for (pt in c("R","S"))
  C[[sprintf("A_%s_%s_IvsC", ph, pt)]] <- vec(sprintf("%s_%s_I", ph, pt), sprintf("%s_%s_C", ph, pt))
for (ph in c("F","M","T")) for (tr in c("C","I"))
  C[[sprintf("B_%s_%s_SvsR", ph, tr)]] <- vec(sprintf("%s_S_%s", ph, tr), sprintf("%s_R_%s", ph, tr))
for (ph in c("F","M","T"))
  C[[sprintf("C_%s_interaction", ph)]] <-
    vec(sprintf("%s_S_I", ph), sprintf("%s_S_C", ph)) - vec(sprintf("%s_R_I", ph), sprintf("%s_R_C", ph))

C[["C_M_interaction"]]
# groupF_R_C groupF_R_I ... groupM_R_C groupM_R_I groupM_S_C groupM_S_I ... groupT_S_I
#          0          0 ...          1         -1         -1          1 ...          0
```

Nota: los grupos con peso 0 no entran en la media del contraste, pero **sí** aportan a los size
factors y a la dispersión (el modelo se ajusta una sola vez con las 35 muestras).

### Obtener resultados

```r
r  <- results(dds, contrast = C[["A_M_S_IvsC"]], alpha = 0.05)
rs <- lfcShrink(dds, contrast = C[["A_M_S_IvsC"]], res = r, type = "ashr")
summary(r)
```

- `results()` → `log2FoldChange` (MLE, sin encoger), `lfcSE`, `stat` (Wald = log2FC / lfcSE), `pvalue`, `padj` (BH).
  `alpha = 0.05` ajusta el **filtrado independiente** (genes con baseMean muy bajo quedan con `padj = NA`;
  umbral observado baseMean ≈ 5,8).
- `lfcShrink(type = "ashr")` → log2FC **encogido**: reduce los fold changes ruidosos (genes con pocas
  lecturas o mucha dispersión) hacia 0. **No cambia p ni padj**; se usa para ordenar/graficar y para el
  umbral |log2FC| > 1. Para contrastes por vector, `apeglm` no sirve (solo acepta `coef`), por eso `ashr`.

### Qué se guarda por contraste — `results/21_DE_host/<contraste>.tsv`

| Columna | Significado |
|---|---|
| `baseMean` | media de conteos normalizados en las **35** muestras |
| `log2FC` | log2 fold change sin encoger (MLE) |
| `log2FC_shrunk` | log2 fold change encogido (ashr) |
| `lfcSE`, `stat` | error estándar y estadístico de Wald |
| `pvalue`, `padj` | p crudo y FDR (BH) por contraste |

`DEG_summary.tsv` resume: `any_fdr05` = genes con padj < 0,05; `up`/`down` = además |log2FC_shrunk| > 1.

---

## 6. Paso 4 — tests de razón de verosimilitud (LRT1 y LRT2)

### La idea en una frase

Un contraste de Wald (A, B, C) pregunta **"¿esta diferencia concreta es distinta de 0?"**.
Un LRT pregunta **"¿el modelo empeora si le quito estos términos?"**. Si quitar los términos hace que el
modelo ajuste mucho peor a los conteos de ese gen, esos términos eran necesarios → el gen es significativo.

### Cómo se hace

1. Se ajusta un **modelo completo** (con todo).
2. Se ajusta un **modelo reducido** (igual, pero sin los términos que se quieren probar).
3. Se compara qué tan bien explica cada uno los conteos (log-verosimilitud):
   `estadístico = 2 × (logLik_completo − logLik_reducido)`.
4. Ese estadístico se compara con una χ² cuyos grados de libertad (df) = nº de parámetros quitados.
5. Se corrige por FDR (BH) entre genes, igual que en los contrastes.

Es el análogo, para conteos, de la prueba F de un ANOVA (como las de la química).

### Modelo completo (común a ambos)

`~ phase * phenotype * treatment` = 12 parámetros, uno por cada combinación fase × fenotipo × tratamiento.
Ajusta exactamente igual que `~ 0 + group` (las mismas 12 medias), solo que escrito como efectos principales
e interacciones.

### LRT1 — "¿el tratamiento afecta a este gen en algún grupo?"

| | Fórmula | Parámetros |
|---|---|---|
| Completo | `~ phase * phenotype * treatment` | 12 (una media por cada uno de los 12 grupos) |
| Reducido | `~ phase * phenotype` | 6 (una media por fase × fenotipo; Control = Infectado) |
| Diferencia | todo lo que contiene `treatment` | **df = 6** |

El modelo reducido obliga a que, dentro de cada fase × fenotipo, control e infectado tengan **la misma**
media. Si eso empeora mucho el ajuste, el gen cambia con la infección en **al menos uno** de los 6 grupos.

Equivale a probar a la vez los 6 contrastes A: H₀: A_F_R = A_F_S = A_M_R = A_M_S = A_T_R = A_T_S = 0.
No dice **en cuál** ni en qué dirección: para eso se miran los 6 log2FC de la familia A.

### LRT2 — "¿la diferencia de respuesta S vs R cambia entre fases?" (interacción triple)

| | Fórmula | Parámetros |
|---|---|---|
| Completo | `~ phase * phenotype * treatment` | 12 |
| Reducido | `~ (phase + phenotype + treatment)^2` = efectos principales + todas las interacciones dobles | 10 |
| Diferencia | `phase:phenotype:treatment` | **df = 2** |

El modelo reducido permite que haya interacción fenotipo × tratamiento (contraste C), pero la obliga a
ser **igual en las tres fases**. Si eso empeora el ajuste, la interacción C es distinta entre fases.

Equivale a H₀: C_F = C_M = C_T (son 3 valores → 2 diferencias independientes → df = 2).

### Ejemplo numérico (inventado) para un gen

| | F | M | T |
|---|---|---|---|
| A en Resistente (log2FC I vs C) | −2 | −2 | −2 |
| A en Sensible | −2 | 0 | −2 |
| C = A_S − A_R | 0 | +2 | 0 |

- **LRT1** sería significativo: hay efecto de tratamiento (varios A ≠ 0).
- **LRT2** también: C vale 0 en F y T, pero +2 en M (C no es igual en las tres fases).
- Si en las tres fases C fuera +2, el LRT2 **no** sería significativo (la interacción existe, pero es igual en todas).

### Código

```r
dds_lrt <- DESeqDataSetFromTximport(d$txi_host, colData = meta,
                                    design = ~ phase * phenotype * treatment)
dds_lrt <- dds_lrt[rownames(dds), ]          # mismos 7.567 genes

# LRT1: completo vs sin tratamiento
lrt1 <- results(DESeq(dds_lrt, test = "LRT", reduced = ~ phase * phenotype))

# LRT2: completo vs sin interacción triple
lrt2 <- results(DESeq(dds_lrt, test = "LRT", reduced = ~ (phase + phenotype + treatment)^2))
```

Salidas: `results/21_DE_host/LRT_any_treatment_effect.tsv` (LRT1) y `LRT_3way_interaction.tsv` (LRT2).

> ⚠️ En la salida de un LRT, `stat` es el estadístico χ² y `pvalue`/`padj` son los del test. La columna
> `log2FoldChange` corresponde a **un solo coeficiente** del modelo completo (el último) y **no** representa
> el test; por eso las hojas LRT de las tablas legibles la quitan y muestran en su lugar los 6 log2FC de la
> familia A.

---

## 7. Paso 5 — QC y sensibilidad

**PCA** (sobre 1.000 genes más variables, transformación VST):

```r
vsd <- vst(dds, blind = TRUE)
plotPCA(vsd, intgroup = c("phase","phenotype","treatment"), ntop = 1000)
```

**Sensibilidad a integridad del ARN (TIN):** se reajusta con la covariable TIN estandarizada y se
comparan los DEGs de la familia A con y sin ella:

```r
meta$TIN_z <- as.numeric(scale(meta$TIN))
dds_t <- DESeq(DESeqDataSetFromTximport(d$txi_host, meta, ~ 0 + group + TIN_z)[keep, ])
r_t   <- results(dds_t, contrast = c(C[["A_F_R_IvsC"]], TIN_z = 0), alpha = 0.05)
```

Salida: `sensitivity_TIN.tsv` (DEGs base, DEGs con TIN, solapamiento, correlación de log2FC).

---

## 8. Hacer tus propias preguntas con el objeto ya ajustado

No hace falta volver a correr todo: `dds_group.rds` tiene el modelo completo.

```r
library(DESeq2)
dds <- readRDS("results/21_DE_host/dds_group.rds")
g   <- levels(dds$group)
v   <- setNames(numeric(12), paste0("group", g))

# Ejemplo 1: Infectado vs Control en Resistentes, promediando las 3 fases
v[c("groupF_R_I","groupM_R_I","groupT_R_I")] <-  1/3
v[c("groupF_R_C","groupM_R_C","groupT_R_C")] <- -1/3
r <- results(dds, contrast = v, alpha = 0.05)
summary(r)

# Ejemplo 2: un gen concreto
r["Gchi|Gchil1542", ]
plotCounts(dds, gene = "Gchi|Gchil1542", intgroup = "group")

# Conteos normalizados (los que aparecen en las tablas legibles)
nc <- counts(dds, normalized = TRUE)
```

Reglas para armar un vector:
- Los pesos positivos suman +1 y los negativos −1 (para comparar promedios).
- En una interacción (diferencia de diferencias) la suma total es 0 y cada lado suma ±1.
- Si el contraste no es una de las 15 preguntas pre-especificadas, decláralo como exploratorio:
  el FDR se controla dentro de cada contraste, no entre todos los que pruebes.

---

## 9. Verificar que reproduce lo publicado en las tablas

```r
dds <- readRDS("results/21_DE_host/dds_group.rds")
r   <- results(dds, contrast = vec("F_R_I", "F_R_C"), alpha = 0.05)   # usa la función vec() de §5
old <- data.table::fread("results/21_DE_host/A_F_R_IvsC.tsv", sep = "\t")
max(abs(r[old$gene, "log2FoldChange"] - old$log2FC), na.rm = TRUE)   # ~4e-14
sum(r$padj < 0.05, na.rm = TRUE)                                      # 1777
```

(Esta verificación se hizo en la auditoría: `scripts/checks/audit_deseq2.R`.)

---

## 10. Errores frecuentes

| Problema | Causa | Solución |
|---|---|---|
| `padj = NA` en muchos genes | filtrado independiente (baseMean bajo) o outlier por Cook | es esperado; revisar `baseMean` y `pvalue` |
| log2FC enormes en genes con pocas lecturas | MLE inestable | mirar `log2FC_shrunk` (ashr) |
| Contraste "no encuentra" el grupo | nombre mal escrito en el vector | comparar con `resultsNames(dds)` |
| IDs cortados en `Gchi` | `fread` usó `|` como separador | `fread(..., sep = "\t")` |
| Usar TPM o conteos normalizados en `DESeqDataSet…` | DESeq2 necesita conteos crudos | usar `DESeqDataSetFromTximport` |
| Diferente número de genes entre análisis | no se aplicó el mismo filtro | subsetear con `rownames(dds)` |

## Referencias de los métodos

- Love MI, Huber W, Anders S (2014) DESeq2. *Genome Biology* 15:550.
- Soneson C, Love MI, Robinson MD (2015) tximport. *F1000Research* 4:1521.
- Stephens M (2017) ashr. *Biostatistics* 18:275–294.
- Vignette oficial: `vignette("DESeq2")` en R, o
  <https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html>
