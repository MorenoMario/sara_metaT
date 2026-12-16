# 32 · Tabla LEGIBLE del epífito (A. humile), mismo orden y formato que 31_friendly_tables.R (hospedero).
# Salida en results/tables/06_tablas_legibles/:
#   DESeq2_epifito_LEGIBLE.xlsx : LEEME, Muestras, Resumen, Carga del epífito y una hoja por comparación
#                                 (E1-E3: epífito sobre hospedero Sensible vs Resistente, por fase).
# Uso (Slurm): sbatch -J R32 --export=ALL,RSCRIPT=$HOME/.conda/envs/metaT_micro/bin/Rscript scripts/12_run_R.sh scripts/R/32_friendly_tables_epiphyte.R
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(openxlsx) })
proj <- "/home/mmoreno/Usandizaga_metaT"; R <- file.path(proj, "results")
out  <- file.path(R, "tables/06_tablas_legibles"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

dds  <- readRDS(file.path(R, "22_epiphyte/dds_epiphyte.rds"))
meta <- as.data.table(as.data.frame(colData(dds)))
meta[, cell := as.character(cell)]
nc   <- counts(dds, normalized = TRUE)
ann  <- fread(file.path(R, "tables/00_annotation/Ahum_functional_annotation.tsv"), sep = "\t", quote = "")
ann[, GOs := NULL]
load_all <- fread(file.path(R, "22_epiphyte/epiphyte_load.tsv"), sep = "\t")
em       <- fread(file.path(R, "22_epiphyte/load_S_vs_R_by_phase.tsv"), sep = "\t")
bg       <- fread(file.path(R, "20_counts/Ahum_gene_background.tsv"), sep = "\t")
mapinfo  <- fread(file.path(R, "20_counts/organism_assignment_summary.tsv"), sep = "\t")
tin <- as.data.table(as.data.frame(colData(readRDS(file.path(R, "21_DE_host/dds_group.rds"))))[, c("sample","TIN")])

PH  <- c(F = "Hembra", M = "Macho", T = "Tetrasporofito")
PHs <- c(F = "Hembra", M = "Macho", T = "Tetra")
PT  <- c(R = "Resistente", S = "Sensible")
clab <- function(x) { p <- strsplit(x, "_")[[1]]; sprintf("Epífito sobre %s %s", tolower(PH[p[1]]), tolower(PT[p[2]])) }
smp  <- function(x) meta[cell == x, sample]
ids  <- function(x) paste(sub("Usand", "", smp(x)), collapse = ", ")
r3   <- function(x, d = 2) round(x, d)

# ------------------------------------------------------------------ comparaciones (una por fase)
cmp <- list(); k <- 0
for (ph in c("F","M","T")) { k <- k + 1
  cmp[[length(cmp)+1]] <- list(id = sprintf("Ahum_%s_onS_vs_onR", ph), ph = ph,
    hoja = sprintf("E%d %s - Sen vs Res", k, PHs[ph]),
    pregunta = sprintf("En %s, ¿el epífito expresa distinto sus genes según sea hospedero Sensible o Resistente?", tolower(PH[ph])),
    g1 = sprintf("%s_S", ph), g2 = sprintf("%s_R", ph),
    l1 = "Sobre hospedero Sensible", l2 = "Sobre hospedero Resistente",
    up = "MÁS ALTO sobre hospedero Sensible", dn = "MÁS ALTO sobre hospedero Resistente") }

# resultados: se recalculan desde el dds (MLE) y se contrae con ashr, igual que en el hospedero
res <- lapply(setNames(cmp, sapply(cmp, `[[`, "id")), function(c) {
  ct <- list(paste0("cell", c$g1), paste0("cell", c$g2))
  m  <- as.data.frame(results(dds, contrast = ct, alpha = 0.05))
  s  <- as.data.frame(lfcShrink(dds, contrast = ct, type = "ashr", quiet = TRUE))
  data.table(gene = rownames(m), baseMean = m$baseMean, log2FC = m$log2FoldChange, lfcSE = m$lfcSE,
             stat = m$stat, pvalue = m$pvalue, padj = m$padj, log2FC_shrunk = s$log2FoldChange)
})
# control: los MLE y los padj deben coincidir con los TSV publicados por 22_epiphyte.R
for (c in cmp) {
  o <- fread(file.path(R, "22_epiphyte", paste0(c$id, ".tsv")), sep = "\t")
  n <- res[[c$id]][match(o$gene, gene)]
  cat(sprintf("%s: dif. máx. log2FC(MLE) %.2e ; padj %.2e ; genes %d\n", c$id,
      max(abs(n$log2FC - o$log2FoldChange)), max(abs(n$padj - o$padj), na.rm = TRUE), nrow(o)))
}

# ------------------------------------------------------------------ estilos (idénticos al libro del hospedero)
st_title <- createStyle(fontSize = 14, textDecoration = "bold")
st_note  <- createStyle(fontSize = 10, fontColour = "#404040", wrapText = FALSE)
st_h <- function(col) createStyle(fgFill = col, textDecoration = "bold", wrapText = TRUE, valign = "top",
                                  border = "Bottom", halign = "center")
H_MAIN <- st_h("#BDD7EE"); H_MEAN <- st_h("#FFE699"); H_SMP <- st_h("#E7E6E6")
H_ANN  <- st_h("#C6E0B4"); H_TEC  <- st_h("#F2F2F2")
st_up <- createStyle(fontColour = "#9C0006", bgFill = "#FFC7CE")
st_dn <- createStyle(fontColour = "#1F4E79", bgFill = "#DDEBF7")
st_si <- createStyle(textDecoration = "bold")

annot_cols <- function(g) { a <- ann[match(g, gene)]
  data.table(`Ortólogo KEGG (KO)` = a$KEGG_ko, `Rutas KEGG` = a$KEGG_Pathway, `Dominios Pfam` = a$PFAMs,
             `Descripción Pfam` = a$Pfam_desc, `CAZy (eggNOG)` = a$CAZy, `CAZyme (dbCAN)` = a$CAZyme_dbCAN,
             `Enzima (EC)` = a$EC, `Categoría COG` = a$COG_category) }
first_cols <- function(g) { a <- ann[match(g, gene)]
  data.table(`Gen (ID)` = g, `Nombre del gen` = a$Preferred_name, `Función (descripción eggNOG)` = a$Description) }
smp_cols <- function(g, cells) { s <- unlist(lapply(cells, smp))
  m <- r3(nc[g, s, drop = FALSE], 1)
  colnames(m) <- paste0(s, "\n", sapply(meta[match(s, sample), cell], clab)); as.data.table(m) }

write_sheet <- function(wb, name, title, notes, dt, blocks, dir_col = NULL, sig_col = NULL, w1 = 28) {
  addWorksheet(wb, name)
  writeData(wb, name, title, startRow = 1); addStyle(wb, name, st_title, rows = 1, cols = 1)
  for (i in seq_along(notes)) { writeData(wb, name, notes[i], startRow = 1 + i); addStyle(wb, name, st_note, rows = 1 + i, cols = 1) }
  hr <- length(notes) + 3
  writeData(wb, name, dt, startRow = hr, withFilter = TRUE, keepNA = FALSE)
  col0 <- 1
  for (b in blocks) { cols <- col0:(col0 + b$n - 1)
    addStyle(wb, name, b$style, rows = hr, cols = cols, gridExpand = TRUE); col0 <- col0 + b$n }
  setRowHeights(wb, name, rows = hr, heights = 48)
  freezePane(wb, name, firstActiveRow = hr + 1, firstActiveCol = 3)
  setColWidths(wb, name, cols = 1:ncol(dt), widths = c(w1, 12, 40, rep(13, ncol(dt) - 3)))
  rr <- (hr + 1):(hr + nrow(dt))
  if (!is.null(dir_col)) { j <- match(dir_col, names(dt))
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "Sensible", style = st_up)
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "Resistente", style = st_dn) }
  if (!is.null(sig_col)) { j <- match(sig_col, names(dt))
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "SÍ", style = st_si) }
}

wb <- createWorkbook()
for (s in c("LEEME", "Muestras", "Resumen", "Carga del epifito")) addWorksheet(wb, s)
resumen <- list()

# ------------------------------------------------------------------ hojas E1-E3
for (c in cmp) {
  r <- res[[c$id]][order(is.na(padj), padj, pvalue)]
  sig <- !is.na(r$padj) & r$padj < 0.05
  s1 <- smp(c$g1); s2 <- smp(c$g2)
  main <- data.table(
    `¿Significativo? (FDR < 0,05)` = ifelse(sig, "SÍ", "no"),
    `Resultado` = ifelse(!sig, "sin cambio significativo", ifelse(r$log2FC_shrunk > 0, c$up, c$dn)),
    `Veces de cambio` = r3(2^abs(r$log2FC_shrunk)),
    `x` = r3(r$log2FC_shrunk, 3),
    `FDR (p ajustado)` = signif(r$padj, 3))
  setnames(main, "x", sprintf("log2 del cambio\n(+ = más sobre hospedero %s)", "Sensible"))
  means <- data.table(rowMeans(nc[r$gene, s1, drop = FALSE]), rowMeans(nc[r$gene, s2, drop = FALSE]))[, lapply(.SD, r3, 1)]
  setnames(means, c(sprintf("Media normalizada\n%s (n=%d)", c$l1, length(s1)),
                    sprintf("Media normalizada\n%s (n=%d)", c$l2, length(s2))))
  tec <- data.table(`TÉCNICO: media de las 18 infectadas (baseMean)` = r3(r$baseMean, 1),
                    `TÉCNICO: log2 sin contraer (MLE)` = r3(r$log2FC, 3), `TÉCNICO: error estándar del log2` = r3(r$lfcSE, 3),
                    `TÉCNICO: estadístico de Wald` = r3(r$stat, 2), `TÉCNICO: p sin corregir` = signif(r$pvalue, 3))
  dt <- cbind(first_cols(r$gene), main, means, smp_cols(r$gene, c(c$g1, c$g2)), annot_cols(r$gene), tec)
  nup <- sum(sig & r$log2FC_shrunk > 0); ndn <- sum(sig & r$log2FC_shrunk < 0)
  write_sheet(wb, c$hoja, sprintf("%s   [código original: %s]", c$pregunta, c$id),
    c(sprintf("Compara: %s (muestras %s)   vs   %s (muestras %s). Solo muestras INFECTADAS: el epífito no existe en los controles.",
              c$l1, ids(c$g1), c$l2, ids(c$g2)),
      sprintf("Resultado: %d de %d genes del epífito cambian significativamente: %d %s y %d %s.",
              sum(sig), nrow(r), nup, tolower(c$up), ndn, tolower(c$dn)),
      "Están TODOS los genes probados; primero los significativos (ordenados por FDR). Use las flechas de filtro de la fila de títulos.",
      "Veces de cambio = cuántas veces más alto sobre un hospedero que sobre el otro. Conteos de muestras: normalizados por DESeq2."),
    dt, list(list(n = 3, style = H_MAIN), list(n = 5, style = H_MAIN), list(n = 2, style = H_MEAN),
             list(n = length(s1) + length(s2), style = H_SMP), list(n = 8, style = H_ANN), list(n = 5, style = H_TEC)),
    dir_col = "Resultado", sig_col = "¿Significativo? (FDR < 0,05)")
  resumen[[c$id]] <- data.table(`Hoja` = c$hoja, `Código original` = c$id, `Pregunta` = c$pregunta,
    `Grupo 1 (+)` = clab(c$g1), `Muestras grupo 1` = ids(c$g1), `Grupo 2 (−)` = clab(c$g2), `Muestras grupo 2` = ids(c$g2),
    `N muestras usadas` = length(s1) + length(s2), `Genes probados` = nrow(r), `Genes significativos` = sum(sig),
    `Más altos en grupo 1` = nup, `Más altos en grupo 2` = ndn,
    `de ellos con cambio > 2 veces (grupo 1 / grupo 2)` = sprintf("%d / %d", sum(sig & r$log2FC_shrunk > 1), sum(sig & r$log2FC_shrunk < -1)))
}

# ------------------------------------------------------------------ Resumen
rs <- rbindlist(resumen)
writeData(wb, "Resumen", "Resumen de las comparaciones del epífito (una fila por hoja)", startRow = 1)
addStyle(wb, "Resumen", st_title, rows = 1, cols = 1)
writeData(wb, "Resumen", rs, startRow = 3, withFilter = TRUE, keepNA = FALSE)
addStyle(wb, "Resumen", H_MAIN, rows = 3, cols = 1:ncol(rs), gridExpand = TRUE)
setColWidths(wb, "Resumen", 1:ncol(rs), c(26, 22, 70, 32, 16, 32, 16, rep(12, 6)))
setRowHeights(wb, "Resumen", 3, 36); freezePane(wb, "Resumen", firstActiveRow = 4, firstActiveCol = 2)

# ------------------------------------------------------------------ Muestras (las 18 infectadas)
ms <- merge(meta[, .(sample, sample_id, phase, phenotype, strain_origin, bio_replicate, cell, epi_reads, host_reads, load)],
            mapinfo[, .(sample, processed, pct_epi)], by = "sample")
ms <- merge(ms, tin, by = "sample", all.x = TRUE)
ms <- ms[order(cell, bio_replicate)]
mt <- ms[, .(`Muestra` = sample, `Nº` = sample_id, `Fase` = PH[as.character(phase)],
  `Fenotipo del hospedero` = ifelse(phenotype == "Sensitive", "Sensible", "Resistente"),
  `Celda (código)` = cell, `Grupo` = sapply(cell, clab), `Cepa (origen)` = strain_origin, `Réplica` = bio_replicate,
  `TIN (integridad de los transcritos)` = r3(TIN, 1),
  `Pares de lecturas no-rRNA (entrada a Salmon)` = processed,
  `Lecturas en genes específicos de A. humile` = round(epi_reads),
  `Lecturas en G. chilensis` = round(host_reads),
  `Carga del epífito (% del mRNA de las dos algas)` = r3(100 * load, 2),
  `Hoja donde se usa` = sapply(cell, function(x) cmp[[match(substr(x, 1, 1), c("F","M","T"))]]$hoja))]
writeData(wb, "Muestras", "Las 18 muestras infectadas y en qué comparación entra cada una", startRow = 1)
addStyle(wb, "Muestras", st_title, rows = 1, cols = 1)
writeData(wb, "Muestras", "Los 17 controles no aparecen: no tienen epífito, así que no entran en ninguna comparación de este libro (sí en la hoja 'Carga del epifito').", startRow = 2)
writeData(wb, "Muestras", mt, startRow = 4, withFilter = TRUE, keepNA = FALSE)
addStyle(wb, "Muestras", H_MAIN, rows = 4, cols = 1:ncol(mt), gridExpand = TRUE)
setColWidths(wb, "Muestras", 1:ncol(mt), c(10, 5, 14, 13, 9, 30, 13, 7, 10, 14, 14, 14, 14, 26))
setRowHeights(wb, "Muestras", 4, 36); freezePane(wb, "Muestras", firstActiveRow = 5, firstActiveCol = 2)

# ------------------------------------------------------------------ Carga del epífito (las 35 muestras)
la <- merge(load_all[, .(sample, sample_id, phase, phenotype, treatment, group, strain_origin, bio_replicate, epi_reads, host_reads, load)],
            tin, by = "sample", all.x = TRUE)[order(group, bio_replicate)]
lt <- la[, .(`Muestra` = sample, `Nº` = sample_id, `Fase` = PH[as.character(phase)],
  `Fenotipo` = ifelse(phenotype == "Sensitive", "Sensible", "Resistente"),
  `Tratamiento` = ifelse(treatment == "Infected", "Infectado", "Control"), `Grupo (código)` = group,
  `Cepa (origen)` = strain_origin, `Réplica` = bio_replicate,
  `Lecturas en genes específicos de A. humile` = round(epi_reads), `Lecturas en G. chilensis` = round(host_reads),
  `Carga del epífito (%)` = r3(100 * load, 3))]
emt <- em[, .(`Fase` = PH[as.character(phase)], `Comparación` = contrast,
  `Razón de momios (S / R)` = r3(odds.ratio, 2), `IC 95% inferior` = r3(asymp.LCL, 2), `IC 95% superior` = r3(asymp.UCL, 2),
  `p (Holm, dentro del modelo)` = signif(p.value, 3))]
writeData(wb, "Carga del epifito", "Carga del epífito por muestra y comparación Sensible vs Resistente", startRow = 1)
addStyle(wb, "Carga del epifito", st_title, rows = 1, cols = 1)
nt <- c("Carga = lecturas de mRNA en genes específicos de A. humile / (esas + las de G. chilensis), en porcentaje.",
  sprintf("Genes específicos del epífito: %d de %d genes de A. humile (criterio: menos de 0,5 CPM en TODOS los controles).",
          sum(bg$epi_specific), nrow(bg)),
  "AVISO: por ese criterio la carga de los controles es casi 0 POR CONSTRUCCIÓN, no es un resultado. Sin filtrar, los controles tienen 45-143 mil lecturas de A. humile (0,33-1,15 %).",
  "Modelo: GLM cuasibinomial  carga ~ fase * fenotipo  sobre las 18 infectadas; contrastes S vs R por fase con emmeans (p de Holm).",
  "Razón de momios > 1 = más carga sobre hospedero Sensible. El intervalo de confianza que cruza el 1 indica diferencia no significativa.")
for (i in seq_along(nt)) { writeData(wb, "Carga del epifito", nt[i], startRow = 1 + i)
  addStyle(wb, "Carga del epifito", st_note, rows = 1 + i, cols = 1) }
writeData(wb, "Carga del epifito", emt, startRow = length(nt) + 3, withFilter = FALSE)
addStyle(wb, "Carga del epifito", H_MAIN, rows = length(nt) + 3, cols = 1:ncol(emt), gridExpand = TRUE)
r0 <- length(nt) + 3 + nrow(emt) + 2
writeData(wb, "Carga del epifito", "Carga por muestra (las 35)", startRow = r0 - 1)
addStyle(wb, "Carga del epifito", st_title, rows = r0 - 1, cols = 1)
writeData(wb, "Carga del epifito", lt, startRow = r0, withFilter = TRUE, keepNA = FALSE)
addStyle(wb, "Carga del epifito", H_MAIN, rows = r0, cols = 1:ncol(lt), gridExpand = TRUE)
setColWidths(wb, "Carga del epifito", 1:max(ncol(lt), ncol(emt)), c(16, 6, 16, 12, 12, 14, 14, 8, 16, 16, 16))
setRowHeights(wb, "Carga del epifito", r0, 36)

# ------------------------------------------------------------------ LEEME
leeme <- c(
"CÓMO USAR ESTE ARCHIVO",
"",
"Este libro es la versión LEGIBLE de los resultados de expresión diferencial del EPÍFITO (Acrochaetium humile).",
"Es el equivalente de DESeq2_hospedero_LEGIBLE.xlsx, con el mismo orden de hojas, los mismos colores y las mismas columnas.",
"",
"QUÉ CAMBIA RESPECTO DEL LIBRO DEL HOSPEDERO",
"  · Solo hay 3 comparaciones (E1-E3), no 15: el epífito solo existe en las muestras infectadas, así que no hay",
"    comparación Infectado vs Control ni interacción. La única pregunta posible es si el epífito se comporta distinto",
"    según el fenotipo del hospedero sobre el que crece.",
"  · Se usan 18 muestras (las infectadas), no 35, y 6 por hoja.",
"  · Se prueban 1.577 genes del epífito. Vienen de filtrar 38.278 genes de A. humile a 4.469 'específicos del epífito'",
"    (menos de 0,5 CPM en todos los controles) y de ahí a los que tienen al menos 10 lecturas en 3 o más muestras.",
"  · El libro original (Epiphyte.xlsx) trae el log2 SIN contraer. Aquí se añadió la contracción con ashr, igual que en",
"    el hospedero, para que 'Veces de cambio' no exagere en genes con pocas lecturas. El valor original está en",
"    'TÉCNICO: log2 sin contraer (MLE)'. El FDR y el resto de columnas son idénticos al original.",
"",
"HOJAS",
"  Muestras          : las 18 infectadas, sus datos y en qué hoja se usan.",
"  Resumen           : una fila por comparación, con las muestras y el número de genes que cambian.",
"  Carga del epifito : cuánto epífito hay en cada muestra y la comparación Sensible vs Resistente de la carga.",
"  E1-E3             : genes del epífito que difieren según el hospedero sea Sensible o Resistente, por fase.",
"",
"COLUMNAS (por color de encabezado)",
"  Azul     Gen (ID) · Nombre del gen · Función: identificador del gen en el transcriptoma de A. humile y su anotación (eggNOG-mapper).",
"           ¿Significativo?: SÍ si FDR < 0,05.",
"           Resultado: sobre qué hospedero está más alto el gen (solo si es significativo).",
"           Veces de cambio: 2^|log2|. 1 = igual; 2 = el doble sobre el hospedero indicado en Resultado.",
"           log2 del cambio: + = más alto sobre hospedero Sensible; − = más alto sobre hospedero Resistente (contraído con ashr).",
"           FDR: p ajustado por Benjamini-Hochberg dentro de la comparación. Vacío = gen no probado (baja expresión o muestra atípica).",
"  Amarillo Media normalizada de cada grupo comparado.",
"  Gris     Conteo normalizado de cada muestra.",
"  Verde    Anotación: KEGG, Pfam, CAZy/dbCAN, EC, COG. Las CAZymes (GH16, GH50, GH86, GH117, sulfatasas) son las de degradación de agar.",
"  Blanco   TÉCNICO: columnas originales de DESeq2.",
"",
"PRECAUCIONES",
"  · POCA POTENCIA: n = 3 por celda y 1.577 genes. Con FDR < 0,05 salen 0 genes en hembra, 2 en macho y 0 en tetrasporofito.",
"    Que no haya genes significativos NO significa que no haya diferencia: significa que este diseño no puede detectarla gen a gen.",
"  · El epífito se normaliza con sus propios factores (solo genes del epífito), no con los del hospedero.",
"  · Fenotipo y cepa del hospedero están confundidos: todas las Resistentes son de Caleta Lenga; las Sensibles de Niebla o Corral.",
"  · La carga del epífito en los controles es 0 por construcción (ver la nota de la hoja 'Carga del epifito').",
"",
"DE DÓNDE SALEN LOS NÚMEROS: scripts/R/22_epiphyte.R y scripts/R/32_friendly_tables_epiphyte.R; ver también docs/METHODS.md.")
writeData(wb, "LEEME", data.frame(x = leeme), colNames = FALSE)
addStyle(wb, "LEEME", st_title, cols = 1, gridExpand = TRUE,
         rows = which(leeme %in% c("CÓMO USAR ESTE ARCHIVO","QUÉ CAMBIA RESPECTO DEL LIBRO DEL HOSPEDERO","HOJAS","COLUMNAS (por color de encabezado)","PRECAUCIONES")))
setColWidths(wb, "LEEME", 1, 150)

saveWorkbook(wb, file.path(out, "DESeq2_epifito_LEGIBLE.xlsx"), overwrite = TRUE)
cat("OK DESeq2_epifito_LEGIBLE.xlsx\n")
