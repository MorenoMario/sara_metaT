# 31 · Tablas LEGIBLES para trabajar (no reemplazan a las de 30_export_tables.R, que conservan el formato original).
# Salidas en results/tables/06_tablas_legibles/:
#   DESeq2_hospedero_LEGIBLE.xlsx : una hoja por comparación con nombres y columnas en español, todos los genes
#                                   probados, dirección del cambio en palabras, veces de cambio, medias por grupo,
#                                   conteos normalizados de cada muestra incluida y anotación.
#   Del_Salmon_a_DESeq2.xlsx      : salida cruda de Salmon (quant.sf), conteos por gen (tximport), conteos
#                                   normalizados y el recorrido paso a paso de un gen de ejemplo.
# Uso (Slurm): sbatch -J R31 --export=ALL,RSCRIPT=$HOME/.conda/envs/metaT_micro/bin/Rscript scripts/12_run_R.sh scripts/R/31_friendly_tables.R
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(openxlsx) })
proj <- "/home/mmoreno/Usandizaga_metaT"; R <- file.path(proj, "results")
out  <- file.path(R, "tables/06_tablas_legibles"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

dds  <- readRDS(file.path(R, "21_DE_host/dds_group.rds"))
meta <- as.data.table(as.data.frame(colData(dds)))
meta[, group := as.character(group)]
nc   <- counts(dds, normalized = TRUE)          # conteos / factor de normalización (gen × muestra)
rc   <- counts(dds)                              # conteos de tximport redondeados (lo que recibe DESeq2)
nf   <- normalizationFactors(dds)
ann  <- fread(file.path(R, "tables/00_annotation/Gchi_functional_annotation.tsv"), sep = "\t", quote = "")
ann[, GOs := NULL]
mapinfo <- fread(file.path(R, "20_counts/organism_assignment_summary.tsv"))

PH <- c(F = "Hembra", M = "Macho", T = "Tetrasporofito")
PT <- c(R = "Resistente", S = "Sensible")
TR <- c(C = "Control", I = "Infectado")
PHs <- c(F = "Hembra", M = "Macho", T = "Tetra")   # nombres cortos para las hojas (Excel: máx. 31 caracteres)
glab <- function(g) { p <- strsplit(g, "_")[[1]]; paste(PH[p[1]], PT[p[2]], TR[p[3]]) }
smp  <- function(g) meta[group == g, sample]
ids  <- function(g) paste(sub("Usand", "", smp(g)), collapse = ", ")
r3   <- function(x, d = 2) round(x, d)

# ------------------------------------------------------------------ definición de comparaciones
cmp <- list(); k <- 0
for (ph in c("F","M","T")) for (pt in c("R","S")) { k <- k + 1
  cmp[[length(cmp)+1]] <- list(id = sprintf("A_%s_%s_IvsC", ph, pt), fam = "A",
    hoja = sprintf("A%d %s %s - Inf vs Ctrl", k, PHs[ph], substr(PT[pt], 1, 3)),
    pregunta = sprintf("¿Qué genes cambian con la infección en %s %s?", tolower(PH[ph]), tolower(PT[pt])),
    g1 = sprintf("%s_%s_I", ph, pt), g2 = sprintf("%s_%s_C", ph, pt), l1 = "Infectado", l2 = "Control",
    up = "SUBE con la infección", dn = "BAJA con la infección") }
k <- 0
for (ph in c("F","M","T")) for (tr in c("C","I")) { k <- k + 1
  cmp[[length(cmp)+1]] <- list(id = sprintf("B_%s_%s_SvsR", ph, tr), fam = "B",
    hoja = sprintf("B%d %s %s - Sen vs Res", k, PHs[ph], substr(TR[tr], 1, 4)),
    pregunta = sprintf("¿Qué genes difieren entre Sensible y Resistente en %s %s?", tolower(PH[ph]), tolower(TR[tr])),
    g1 = sprintf("%s_S_%s", ph, tr), g2 = sprintf("%s_R_%s", ph, tr), l1 = "Sensible", l2 = "Resistente",
    up = "MÁS ALTO en Sensible", dn = "MÁS ALTO en Resistente") }
k <- 0
for (ph in c("F","M","T")) { k <- k + 1
  cmp[[length(cmp)+1]] <- list(id = sprintf("C_%s_interaction", ph), fam = "C", ph = ph,
    hoja = sprintf("C%d %s - Respuesta S vs R", k, PHs[ph]),
    pregunta = sprintf("En %s, ¿la respuesta a la infección es distinta en Sensible que en Resistente?", tolower(PH[ph])),
    g1 = c(sprintf("%s_S_I", ph), sprintf("%s_S_C", ph)), g2 = c(sprintf("%s_R_I", ph), sprintf("%s_R_C", ph)),
    up = "Responde MÁS (o reprime menos) en Sensible", dn = "Responde MÁS (o reprime menos) en Resistente") }
res <- lapply(setNames(cmp, sapply(cmp, `[[`, "id")), function(c) fread(file.path(R, "21_DE_host", paste0(c$id, ".tsv")), sep = "\t"))

# ------------------------------------------------------------------ estilos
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
smp_cols <- function(g, groups) { s <- unlist(lapply(groups, smp))
  m <- r3(nc[g, s, drop = FALSE], 1)
  colnames(m) <- paste0(s, "\n", sapply(meta[match(s, sample), group], glab)); as.data.table(m) }

write_sheet <- function(wb, name, title, notes, dt, blocks, dir_col = NULL, sig_col = NULL) {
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
  setColWidths(wb, name, cols = 1:ncol(dt), widths = c(17, 12, 40, rep(13, ncol(dt) - 3)))
  rr <- (hr + 1):(hr + nrow(dt))
  if (!is.null(dir_col)) { j <- match(dir_col, names(dt))
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "SUBE", style = st_up)
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "ALTO en Sensible", style = st_up)
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "en Sensible", style = st_up)
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "BAJA", style = st_dn)
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "Resistente", style = st_dn) }
  if (!is.null(sig_col)) { j <- match(sig_col, names(dt))
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "SÍ", style = st_si) }
}

wb <- createWorkbook()
addWorksheet(wb, "LEEME"); addWorksheet(wb, "Muestras"); addWorksheet(wb, "Resumen")
resumen <- list()

# ------------------------------------------------------------------ hojas A y B
for (c in cmp[sapply(cmp, `[[`, "fam") %in% c("A","B")]) {
  r <- res[[c$id]]; r <- r[order(is.na(padj), padj, pvalue)]
  sig <- !is.na(r$padj) & r$padj < 0.05
  s1 <- smp(c$g1); s2 <- smp(c$g2)
  main <- data.table(
    `¿Significativo? (FDR < 0,05)` = ifelse(sig, "SÍ", "no"),
    `Resultado` = ifelse(!sig, "sin cambio significativo", ifelse(r$log2FC_shrunk > 0, c$up, c$dn)),
    `Veces de cambio` = r3(2^abs(r$log2FC_shrunk)),
    `log2 del cambio (+ = más en %s)` = r3(r$log2FC_shrunk, 3),
    `FDR (p ajustado)` = signif(r$padj, 3))
  setnames(main, 4, sprintf("log2 del cambio\n(+ = más en %s)", c$l1))
  means <- data.table(rowMeans(nc[r$gene, s1, drop = FALSE]), rowMeans(nc[r$gene, s2, drop = FALSE]))[, lapply(.SD, r3, 1)]
  setnames(means, c(sprintf("Media normalizada\n%s (n=%d)", c$l1, length(s1)), sprintf("Media normalizada\n%s (n=%d)", c$l2, length(s2))))
  tec <- data.table(`TÉCNICO: media de las 35 muestras (baseMean)` = r3(r$baseMean, 1),
                    `TÉCNICO: log2 sin contraer (MLE)` = r3(r$log2FC, 3), `TÉCNICO: error estándar del log2` = r3(r$lfcSE, 3),
                    `TÉCNICO: estadístico de Wald` = r3(r$stat, 2), `TÉCNICO: p sin corregir` = signif(r$pvalue, 3))
  dt <- cbind(first_cols(r$gene), main, means, smp_cols(r$gene, c(c$g1, c$g2)), annot_cols(r$gene), tec)
  nup <- sum(sig & r$log2FC_shrunk > 0); ndn <- sum(sig & r$log2FC_shrunk < 0)
  write_sheet(wb, c$hoja, sprintf("%s   [código original: %s]", c$pregunta, c$id),
    c(sprintf("Compara: %s = %s (muestras %s)   vs   %s = %s (muestras %s).", c$l1, glab(c$g1), ids(c$g1), c$l2, glab(c$g2), ids(c$g2)),
      sprintf("Resultado: %d de %d genes cambian significativamente: %d %s y %d %s.", sum(sig), nrow(r), nup, tolower(c$up), ndn, tolower(c$dn)),
      "Están TODOS los genes probados; primero los significativos (ordenados por FDR). Use las flechas de filtro de la fila de títulos.",
      "Veces de cambio = cuántas veces más alto en un grupo que en el otro (columna Resultado dice en cuál). Conteos de muestras: normalizados por DESeq2."),
    dt, list(list(n = 3, style = H_MAIN), list(n = 5, style = H_MAIN), list(n = 2, style = H_MEAN),
             list(n = length(s1) + length(s2), style = H_SMP), list(n = 8, style = H_ANN), list(n = 5, style = H_TEC)),
    dir_col = "Resultado", sig_col = "¿Significativo? (FDR < 0,05)")
  resumen[[c$id]] <- data.table(`Hoja` = c$hoja, `Código original` = c$id, `Pregunta` = c$pregunta,
    `Grupo 1 (+)` = glab(c$g1), `Muestras grupo 1` = ids(c$g1), `Grupo 2 (−)` = glab(c$g2), `Muestras grupo 2` = ids(c$g2),
    `N muestras usadas` = length(s1) + length(s2), `Genes probados` = nrow(r), `Genes significativos` = sum(sig),
    `Más altos en grupo 1` = nup, `Más altos en grupo 2` = ndn,
    `de ellos con cambio > 2 veces (grupo 1 / grupo 2)` = sprintf("%d / %d", sum(sig & r$log2FC_shrunk > 1), sum(sig & r$log2FC_shrunk < -1)))
}

# ------------------------------------------------------------------ hojas C (interacción)
for (c in cmp[sapply(cmp, `[[`, "fam") == "C"]) {
  r <- res[[c$id]]; r <- r[order(is.na(padj), padj, pvalue)]
  sig <- !is.na(r$padj) & r$padj < 0.05; ph <- c$ph
  aS <- res[[sprintf("A_%s_S_IvsC", ph)]]; aR <- res[[sprintf("A_%s_R_IvsC", ph)]]
  gg <- c(sprintf("%s_S_C", ph), sprintf("%s_S_I", ph), sprintf("%s_R_C", ph), sprintf("%s_R_I", ph))
  main <- data.table(`¿Significativo? (FDR < 0,05)` = ifelse(sig, "SÍ", "no"),
    `Resultado` = ifelse(!sig, "misma respuesta en S y R", ifelse(r$log2FC_shrunk > 0, c$up, c$dn)),
    `FDR (p ajustado)` = signif(r$padj, 3),
    `log2 respuesta a infección\nen SENSIBLE (Inf vs Ctrl)` = r3(aS$log2FC_shrunk[match(r$gene, aS$gene)], 3),
    `log2 respuesta a infección\nen RESISTENTE (Inf vs Ctrl)` = r3(aR$log2FC_shrunk[match(r$gene, aR$gene)], 3),
    `Diferencia de respuesta\nS − R (log2, contraído)` = r3(r$log2FC_shrunk, 3))
  means <- as.data.table(sapply(gg, function(g) r3(rowMeans(nc[r$gene, smp(g), drop = FALSE]), 1)))
  setnames(means, paste0("Media normalizada\n", sapply(gg, glab)))
  tec <- data.table(`TÉCNICO: media de las 35 muestras (baseMean)` = r3(r$baseMean, 1),
                    `TÉCNICO: diferencia sin contraer (MLE)` = r3(r$log2FC, 3), `TÉCNICO: error estándar` = r3(r$lfcSE, 3),
                    `TÉCNICO: estadístico de Wald` = r3(r$stat, 2), `TÉCNICO: p sin corregir` = signif(r$pvalue, 3))
  dt <- cbind(first_cols(r$gene), main, means, smp_cols(r$gene, gg), annot_cols(r$gene), tec)
  ns <- sum(sapply(gg, function(g) length(smp(g))))
  write_sheet(wb, c$hoja, sprintf("%s   [código original: %s]", c$pregunta, c$id),
    c(sprintf("Fórmula: (Infectado − Control en Sensible) − (Infectado − Control en Resistente). Usa los 4 grupos de %s: %d muestras.", tolower(PH[ph]), ns),
      sprintf("Resultado: %d de %d genes responden distinto entre S y R.", sum(sig), nrow(r)),
      "Ejemplo: si en Sensible el gen sube 4 veces (log2 = 2) y en Resistente no cambia (log2 = 0), la diferencia es +2.",
      "Columnas amarillas: media de cada grupo; grises: cada muestra (conteos normalizados por DESeq2)."),
    dt, list(list(n = 3, style = H_MAIN), list(n = 6, style = H_MAIN), list(n = 4, style = H_MEAN),
             list(n = ns, style = H_SMP), list(n = 8, style = H_ANN), list(n = 5, style = H_TEC)),
    dir_col = "Resultado", sig_col = "¿Significativo? (FDR < 0,05)")
  resumen[[c$id]] <- data.table(`Hoja` = c$hoja, `Código original` = c$id, `Pregunta` = c$pregunta,
    `Grupo 1 (+)` = "Respuesta a la infección en Sensible", `Muestras grupo 1` = paste(ids(gg[2]), "vs", ids(gg[1])),
    `Grupo 2 (−)` = "Respuesta a la infección en Resistente", `Muestras grupo 2` = paste(ids(gg[4]), "vs", ids(gg[3])),
    `N muestras usadas` = ns, `Genes probados` = nrow(r), `Genes significativos` = sum(sig),
    `Más altos en grupo 1` = sum(sig & r$log2FC_shrunk > 0), `Más altos en grupo 2` = sum(sig & r$log2FC_shrunk < 0),
    `de ellos con cambio > 2 veces (grupo 1 / grupo 2)` = sprintf("%d / %d", sum(sig & r$log2FC_shrunk > 1), sum(sig & r$log2FC_shrunk < -1)))
}

# ------------------------------------------------------------------ hojas LRT
allg <- as.vector(outer(outer(c("F","M","T"), c("R","S"), paste, sep = "_"), c("C","I"), paste, sep = "_"))
allg <- sort(allg)
Aids <- sprintf("A_%s_IvsC", c("F_R","F_S","M_R","M_S","T_R","T_S"))
lrts <- list(
  list(id = "LRT_any_treatment_effect", hoja = "LRT1 Responde a la infección",
       preg = "¿Qué genes responden a la infección en AL MENOS UNO de los 6 grupos fase × fenotipo?",
       mod = "Modelo completo ~ fase * fenotipo * tratamiento  vs  reducido ~ fase * fenotipo (quita el tratamiento y todas sus interacciones)."),
  list(id = "LRT_3way_interaction", hoja = "LRT2 Interacción triple",
       preg = "¿Qué genes tienen una respuesta a la infección que depende a la vez de la fase Y del fenotipo?",
       mod = "Modelo completo ~ fase * fenotipo * tratamiento  vs  reducido ~ (fase + fenotipo + tratamiento)^2 (quita solo la interacción triple)."))
for (L in lrts) {
  r <- fread(file.path(R, "21_DE_host", paste0(L$id, ".tsv")), sep = "\t")[order(is.na(padj), padj, pvalue)]
  sig <- !is.na(r$padj) & r$padj < 0.05
  A <- sapply(Aids, function(a) { x <- res[[a]]; r3(x$log2FC_shrunk[match(r$gene, x$gene)], 3) })
  Asig <- sapply(Aids, function(a) { x <- res[[a]]; p <- x$padj[match(r$gene, x$gene)]; !is.na(p) & p < 0.05 })
  colnames(A) <- sprintf("log2 Inf vs Ctrl\n%s %s", PH[substr(Aids, 3, 3)], PT[substr(Aids, 5, 5)])
  main <- data.table(`¿Significativo? (FDR < 0,05)` = ifelse(sig, "SÍ", "no"), `FDR (p ajustado)` = signif(r$padj, 3),
    `Nº de grupos (de 6) donde la infección\nlo cambia significativamente` = rowSums(Asig),
    `Grupos donde cambia` = apply(Asig, 1, function(v) paste(sub("^log2 Inf vs Ctrl\n", "", colnames(A))[v], collapse = "; ")))
  means <- as.data.table(sapply(allg, function(g) r3(rowMeans(nc[r$gene, smp(g), drop = FALSE]), 1)))
  setnames(means, paste0("Media normalizada\n", sapply(allg, glab)))
  tec <- data.table(`TÉCNICO: media de las 35 muestras (baseMean)` = r3(r$baseMean, 1),
                    `TÉCNICO: estadístico LRT (chi²)` = r3(r$stat, 2), `TÉCNICO: p sin corregir` = signif(r$pvalue, 3))
  dt <- cbind(first_cols(r$gene), main, as.data.table(A), means, annot_cols(r$gene), tec)
  write_sheet(wb, L$hoja, sprintf("%s   [código original: %s]", L$preg, L$id),
    c(L$mod, sprintf("Resultado: %d de %d genes significativos. Usa las 35 muestras.", sum(sig), nrow(r)),
      "Esta prueba dice SI hay efecto, no su tamaño ni dirección: para eso están las columnas 'log2 Inf vs Ctrl' (copiadas de las hojas A).",
      "Se omite la columna log2FoldChange de la tabla original porque en un LRT corresponde a un solo coeficiente del modelo y confunde."),
    dt, list(list(n = 3, style = H_MAIN), list(n = 4, style = H_MAIN), list(n = 6, style = H_MAIN), list(n = 12, style = H_MEAN),
             list(n = 8, style = H_ANN), list(n = 3, style = H_TEC)), sig_col = "¿Significativo? (FDR < 0,05)")
  resumen[[L$id]] <- data.table(`Hoja` = L$hoja, `Código original` = L$id, `Pregunta` = L$preg,
    `Grupo 1 (+)` = "(prueba global)", `Muestras grupo 1` = "todas", `Grupo 2 (−)` = "", `Muestras grupo 2` = "",
    `N muestras usadas` = nrow(meta), `Genes probados` = nrow(r), `Genes significativos` = sum(sig),
    `Más altos en grupo 1` = NA, `Más altos en grupo 2` = NA, `de ellos con cambio > 2 veces (grupo 1 / grupo 2)` = "")
}

# ------------------------------------------------------------------ Resumen, Muestras, LEEME
rs <- rbindlist(resumen)
writeData(wb, "Resumen", "Resumen de todas las comparaciones (una fila por hoja)", startRow = 1)
addStyle(wb, "Resumen", st_title, rows = 1, cols = 1)
writeData(wb, "Resumen", rs, startRow = 3, withFilter = TRUE, keepNA = FALSE)
addStyle(wb, "Resumen", H_MAIN, rows = 3, cols = 1:ncol(rs), gridExpand = TRUE)
setColWidths(wb, "Resumen", 1:ncol(rs), c(30, 22, 60, 30, 16, 30, 16, rep(12, 6)))
setRowHeights(wb, "Resumen", 3, 36); freezePane(wb, "Resumen", firstActiveRow = 4, firstActiveCol = 2)

uses <- sapply(meta$sample, function(s) paste(c(
  sapply(cmp, function(c) if (meta[sample == s, group] %in% c(c$g1, c$g2)) c$hoja else NA), "LRT1", "LRT2") |> na.omit(), collapse = "; "))
ms <- merge(meta[, .(sample, sample_id, phase, phenotype, treatment, group, strain_origin, bio_replicate, RQN, TIN)],
            mapinfo[, .(sample, processed, host_reads, pct_host, pct_epi)], by = "sample")
ms <- ms[order(group, bio_replicate)]
mt <- ms[, .(`Muestra` = sample, `Nº` = sample_id, `Fase` = PH[as.character(phase)],
  `Fenotipo` = ifelse(phenotype == "Sensitive", "Sensible", "Resistente"), `Tratamiento` = ifelse(treatment == "Infected", "Infectado", "Control"),
  `Grupo (código)` = group, `Grupo` = sapply(group, glab), `Cepa (origen)` = strain_origin, `Réplica` = bio_replicate,
  `RQN (integridad ARN total)` = RQN, `TIN (integridad de los transcritos)` = r3(TIN, 1),
  `Pares de lecturas no-rRNA (entrada a Salmon)` = processed, `Lecturas asignadas a G. chilensis` = round(host_reads),
  `% G. chilensis` = r3(pct_host, 1), `% A. humile` = r3(pct_epi, 2),
  `Hojas donde se usa` = uses[sample])]
writeData(wb, "Muestras", "Las 35 muestras y en qué comparaciones entra cada una", startRow = 1)
addStyle(wb, "Muestras", st_title, rows = 1, cols = 1)
writeData(wb, "Muestras", "Nota: el grupo Macho Sensible Control tiene solo 2 muestras (64, 65). Las muestras 72 y 73 no tienen RQN (falló el FragmentAnalyzer).", startRow = 2)
writeData(wb, "Muestras", mt, startRow = 4, withFilter = TRUE, keepNA = FALSE)
addStyle(wb, "Muestras", H_MAIN, rows = 4, cols = 1:ncol(mt), gridExpand = TRUE)
setColWidths(wb, "Muestras", 1:ncol(mt), c(10, 5, 14, 11, 11, 9, 30, 13, 7, 10, 10, 14, 14, 9, 9, 120))
setRowHeights(wb, "Muestras", 4, 36); freezePane(wb, "Muestras", firstActiveRow = 5, firstActiveCol = 2)

leeme <- c(
"CÓMO USAR ESTE ARCHIVO",
"",
"Este libro es una versión LEGIBLE de los resultados de expresión diferencial del hospedero (Gracilaria chilensis).",
"Los números son exactamente los mismos que en DESeq2_host.xlsx (formato original); aquí solo cambia la presentación:",
"  · hojas con nombres en palabras; cada hoja empieza con la pregunta, las muestras que compara y cuántos genes cambian;",
"  · TODOS los genes probados (7.567), no solo los significativos; los significativos aparecen primero;",
"  · columna 'Resultado' en palabras (rojo = sube / más alto en Sensible; azul = baja / más alto en Resistente);",
"  · 'Veces de cambio' en escala normal (2 = el doble) además del log2;",
"  · medias por grupo y el valor de CADA muestra usada, para ver de dónde sale el resultado;",
"  · anotación funcional y, al final, las columnas técnicas de DESeq2 (TÉCNICO: ...).",
"",
"HOJAS",
"  Muestras   : las 35 muestras, sus datos y en qué hojas se usan.",
"  Resumen    : una fila por comparación, con las muestras y el número de genes que cambian.",
"  A1–A6      : efecto de la INFECCIÓN (Infectado vs Control) dentro de cada fase y fenotipo.",
"  B1–B6      : diferencia SENSIBLE vs RESISTENTE dentro de cada fase y tratamiento (Ctrl = sin epífito; Infe = con epífito).",
"  C1–C3      : ¿la respuesta a la infección es DISTINTA entre Sensible y Resistente? (interacción, por fase).",
"  LRT1, LRT2 : pruebas globales con las 35 muestras (cualquier efecto de la infección; interacción triple).",
"",
"COLUMNAS (por color de encabezado)",
"  Azul     Gen (ID) · Nombre del gen · Función: identificador del gen en el genoma de G. chilensis y su anotación (eggNOG-mapper).",
"           ¿Significativo?: SÍ si FDR < 0,05 (menos de 5 % de falsos positivos esperados entre los genes marcados SÍ).",
"           Resultado: en qué grupo está más alto el gen (solo si es significativo).",
"           Veces de cambio: 2^|log2|. 1 = igual; 2 = el doble en el grupo indicado en Resultado; 4 = cuatro veces.",
"           log2 del cambio: + = más alto en el grupo 1 (primero en el nombre de la hoja); − = más alto en el grupo 2. Valor contraído con ashr",
"                            (corrige cambios exagerados en genes con pocas lecturas) = el que conviene reportar.",
"           FDR: p ajustado por Benjamini-Hochberg dentro de la comparación. Vacío = gen no probado en esa comparación",
"                (DESeq2 lo excluye por baja expresión —filtrado independiente— o por una muestra atípica —distancia de Cook—).",
"  Amarillo Media normalizada de cada grupo comparado.",
"  Gris     Conteo normalizado de cada muestra (lecturas del gen corregidas por profundidad de secuenciación y largo del transcrito).",
"  Verde    Anotación: KEGG, Pfam, CAZy/dbCAN, EC, COG.",
"  Blanco   TÉCNICO: columnas originales de DESeq2 (baseMean, log2 sin contraer, error estándar, estadístico de Wald, p sin corregir).",
"",
"PRECAUCIONES",
"  · El modelo se ajustó una vez con las 35 muestras: cada hoja compara solo los grupos indicados, pero la variabilidad",
"    de cada gen se estimó con todas. Por eso la significancia no depende solo de las 6 muestras que se muestran.",
"  · Fenotipo y cepa están confundidos: todas las Resistentes son de Caleta Lenga; las Sensibles de Niebla o Corral.",
"  · Macho Sensible Control tiene n = 2: las hojas A4, B3 y C2 tienen menos potencia.",
"  · Las infectadas tienen RQN bajo; ver la sensibilidad a TIN en 02_DESeq2_host/TIN_sensitivity/.",
"",
"DE DÓNDE SALEN LOS NÚMEROS: ver el libro Del_Salmon_a_DESeq2.xlsx (misma carpeta) y docs/METHODS.md.")
writeData(wb, "LEEME", data.frame(x = leeme), colNames = FALSE)
addStyle(wb, "LEEME", st_title, rows = which(leeme %in% c("CÓMO USAR ESTE ARCHIVO","HOJAS","COLUMNAS (por color de encabezado)","PRECAUCIONES")), cols = 1, gridExpand = TRUE)
setColWidths(wb, "LEEME", 1, 150)
saveWorkbook(wb, file.path(out, "DESeq2_hospedero_LEGIBLE.xlsx"), overwrite = TRUE)
cat("OK DESeq2_hospedero_LEGIBLE.xlsx\n")

# =================================================================== Libro 2: de Salmon a DESeq2
wb2 <- createWorkbook()
for (s in c("LEEME", "1 Salmon crudo Usand57", "2 Conteos por gen (tximport)", "3 Conteos normalizados", "4 Ejemplo un gen"))
  addWorksheet(wb2, s)
q57 <- fread(file.path(R, "07_salmon/Usand57/quant.sf"), sep = "\t")
writeData(wb2, 2, "Archivo quant.sf de Salmon para la muestra Usand57, SIN modificar (una fila por transcrito de referencia)", startRow = 1)
addStyle(wb2, 2, st_title, rows = 1, cols = 1)
notes57 <- c("Name: transcrito de referencia. Prefijo Gchi| = Gracilaria chilensis (hospedero); Ahum| = Acrochaetium humile (epífito). Ambos se cuantifican juntos (índice dual).",
  "Length: largo del transcrito (nt).  EffectiveLength: largo corregido por el tamaño de fragmento y sesgos de secuencia/GC (es el largo 'útil' para muestrear lecturas).",
  "TPM: transcritos por millón = NumReads / EffectiveLength, reescalado para que la suma de la muestra sea 1.000.000. Sirve para comparar genes dentro de una muestra.",
  "NumReads: número ESTIMADO de fragmentos (pares de lecturas) asignados al transcrito. Puede tener decimales: una lectura que calza en varios transcritos se reparte (algoritmo EM).",
  "Esta muestra: 14.833.752 pares no-rRNA entraron a Salmon; 2.165.539 (14,6 %) se asignaron a algún transcrito. El resto: genoma de G. chilensis fuera de genes (decoy), bacterias, ARN no codificante, etc.")
for (i in seq_along(notes57)) writeData(wb2, 2, notes57[i], startRow = 1 + i)
writeData(wb2, 2, q57, startRow = 8, withFilter = TRUE)
addStyle(wb2, 2, H_MAIN, rows = 8, cols = 1:5, gridExpand = TRUE); freezePane(wb2, 2, firstActiveRow = 9)
setColWidths(wb2, 2, 1:5, c(28, 10, 15, 12, 12))

keep <- rownames(dds)
txi <- readRDS(file.path(R, "20_counts/txi_dual.rds"))$txi_host
ct <- as.data.table(round(txi$counts, 2), keep.rownames = "Gen (ID)")
ct[, `Pasa filtro (≥10 lecturas en ≥3 muestras)` := ifelse(`Gen (ID)` %in% keep, "sí", "no")]
setcolorder(ct, c("Gen (ID)", "Pasa filtro (≥10 lecturas en ≥3 muestras)"))
setnames(ct, names(ct)[-(1:2)], paste0(names(ct)[-(1:2)], "\n", sapply(meta[match(names(ct)[-(1:2)], sample), group], glab)))
writeData(wb2, 3, "Lecturas por GEN y muestra: suma de NumReads de los transcritos de cada gen (tximport). Solo genes de G. chilensis.", startRow = 1)
addStyle(wb2, 3, st_title, rows = 1, cols = 1)
writeData(wb2, 3, sprintf("%d genes en total; %d pasan el filtro y entran a DESeq2. DESeq2 usa estos valores redondeados a enteros.", nrow(ct), length(keep)), startRow = 2)
writeData(wb2, 3, ct, startRow = 4, withFilter = TRUE)
addStyle(wb2, 3, H_SMP, rows = 4, cols = 1:ncol(ct), gridExpand = TRUE); setRowHeights(wb2, 3, 4, 48)
freezePane(wb2, 3, firstActiveRow = 5, firstActiveCol = 2); setColWidths(wb2, 3, 1:ncol(ct), c(17, 14, rep(12, ncol(ct) - 2)))

nct <- as.data.table(round(nc, 1), keep.rownames = "Gen (ID)")
setnames(nct, names(nct)[-1], paste0(names(nct)[-1], "\n", sapply(meta[match(names(nct)[-1], sample), group], glab)))
writeData(wb2, 4, "Conteos NORMALIZADOS por DESeq2 = conteo del gen / factor de normalización (gen × muestra). Son los valores de las columnas grises del libro LEGIBLE.", startRow = 1)
addStyle(wb2, 4, st_title, rows = 1, cols = 1)
writeData(wb2, 4, "El factor combina la profundidad de secuenciación de la muestra (cuántas lecturas tiene en total) y el largo efectivo del gen en esa muestra (tximport).", startRow = 2)
writeData(wb2, 4, nct, startRow = 4, withFilter = TRUE)
addStyle(wb2, 4, H_SMP, rows = 4, cols = 1:ncol(nct), gridExpand = TRUE); setRowHeights(wb2, 4, 4, 48)
freezePane(wb2, 4, firstActiveRow = 5, firstActiveCol = 2); setColWidths(wb2, 4, 1:ncol(nct), c(17, rep(12, ncol(nct) - 1)))

# --- ejemplo de un gen, paso a paso (gen más significativo de A1)
c1 <- cmp[[1]]; r1 <- res[[c1$id]][order(padj)]; g <- r1$gene[1]; s1 <- smp(c1$g1); s2 <- smp(c1$g2)
tx <- fread(file.path(proj, "references/salmon_dual/tx2gene.tsv"), header = FALSE, sep = "\t")[V2 == g, V1]
step <- rbindlist(lapply(c(s1, s2), function(s) { q <- fread(file.path(R, "07_salmon", s, "quant.sf"), sep = "\t")[Name %in% tx]
  data.table(Muestra = s, Grupo = glab(meta[sample == s, group]), `Transcritos (Salmon)` = paste(q$Name, collapse = "; "),
    `1. Salmon NumReads` = sum(q$NumReads), `1. Salmon TPM` = r3(sum(q$TPM), 2), `1. Salmon EffectiveLength` = r3(mean(q$EffectiveLength), 1),
    `2. tximport: conteo del gen (redondeado)` = rc[g, s], `3. Factor de normalización` = r3(nf[g, s], 3),
    `4. Conteo normalizado (= 2 / 3)` = r3(nc[g, s], 1)) }))
mI <- mean(nc[g, s1]); mC <- mean(nc[g, s2]); rr <- r1[1]
summ <- data.table(Paso = c("5. Media normalizada Infectado", "5. Media normalizada Control",
  "6. Cociente simple Infectado / Control", "6. log2 del cociente simple",
  "7. DESeq2 log2FoldChange (ajuste del modelo, MLE)", "7. Error estándar (lfcSE)", "8. Estadístico de Wald = log2FC / lfcSE",
  "9. p sin corregir", "10. FDR (Benjamini-Hochberg sobre 7.567 genes)", "11. log2 contraído (ashr)", "11. Veces de cambio = 2^|log2 contraído|"),
  Valor = c(r3(mI, 1), r3(mC, 1), r3(mI / mC, 3), r3(log2(mI / mC), 3), r3(rr$log2FC, 3), r3(rr$lfcSE, 3), r3(rr$stat, 2),
            signif(rr$pvalue, 3), signif(rr$padj, 3), r3(rr$log2FC_shrunk, 3), r3(2^abs(rr$log2FC_shrunk), 2)),
  `Qué significa` = c("Promedio de la columna 4 en las 3 infectadas", "Promedio de la columna 4 en los 3 controles",
    "Cuántas veces más (o menos) expresado en infectadas, a mano", "El mismo cambio en escala log2",
    "DESeq2 estima el cambio con un modelo binomial negativo; queda muy cerca del cálculo a mano",
    "Incertidumbre del log2FC (usa la dispersión del gen estimada con las 35 muestras)", "Cuántos errores estándar se aleja el cambio de cero",
    "Probabilidad de ver un cambio así si en realidad no hubiera diferencia",
    "p corregido por estar probando miles de genes a la vez: este valor es el que decide si es significativo (< 0,05)",
    "Cambio 'encogido' hacia 0 cuando es incierto; es el que se reporta", "Negativo => el gen está esas veces MÁS BAJO en infectadas"))
writeData(wb2, 5, sprintf("Recorrido de un gen: %s (%s) en la comparación A1 (Hembra Resistente, Infectado vs Control)", g,
                          ann[gene == g, Preferred_name] |> (\(x) if (length(x) && nzchar(x)) x else ann[gene == g, Description])()), startRow = 1)
addStyle(wb2, 5, st_title, rows = 1, cols = 1)
writeData(wb2, 5, "Pasos 1 a 4: una fila por muestra. Pasos 5 a 11: resultado de la comparación.", startRow = 2)
writeData(wb2, 5, step, startRow = 4); addStyle(wb2, 5, H_SMP, rows = 4, cols = 1:ncol(step), gridExpand = TRUE)
writeData(wb2, 5, summ, startRow = 6 + nrow(step)); addStyle(wb2, 5, H_MAIN, rows = 6 + nrow(step), cols = 1:3, gridExpand = TRUE)
setRowHeights(wb2, 5, 4, 36); setColWidths(wb2, 5, 1:ncol(step), c(42, 30, 30, rep(14, ncol(step) - 3)))

leeme2 <- c("DE SALMON A DESEQ2: cómo se construyen las tablas",
"",
"PASO                          SOFTWARE                         QUÉ HACE                                                         ARCHIVO",
"0. Lecturas crudas            Illumina (servicio)              Pares de lecturas por muestra                                     raw_data/*.fastq.gz",
"1. Limpieza                   fastp v1.3.3                     Quita adaptadores, colas poli-G y bases de baja calidad           work/trimmed/",
"2. Separar rRNA               RiboDetector v0.3.1              Separa lecturas ribosomales (van a la taxonomía Kraken2)          work/rrna_split/",
"3. Cuantificación             Salmon v1.10.3                   Asigna cada lectura no-rRNA a un transcrito de G. chilensis o     results/07_salmon/<muestra>/quant.sf",
"                                                               A. humile (índice dual; el genoma de G. chilensis como 'decoy')   (hoja 1 de este libro)",
"4. Transcrito -> gen          tximport v1.38.2 (R)             Suma los transcritos de cada gen y guarda su largo efectivo       results/20_counts/txi_dual.rds (hoja 2)",
"5. Filtro                     R                                Solo genes con ≥10 lecturas en ≥3 muestras (7.567 de 7.901)       —",
"6. Normalización              DESeq2 v1.50.2                   Corrige profundidad de secuenciación y largo del gen               counts_normalized.tsv (hoja 3)",
"7. Modelo                     DESeq2                           Binomial negativo ~ 0 + grupo (12 grupos); estima dispersión       results/21_DE_host/dds_group.rds",
"                                                               de cada gen con las 35 muestras",
"8. Contrastes                 DESeq2 (prueba de Wald)          15 comparaciones (A, B, C); p y FDR (Benjamini-Hochberg)          results/21_DE_host/<contraste>.tsv",
"9. Pruebas globales           DESeq2 (LRT)                     Cualquier efecto de la infección; interacción triple              LRT_*.tsv",
"10. Contracción del log2FC    ashr v2.2-63                     Encoge cambios inciertos hacia 0                                  columna log2FoldChange_ashr",
"11. Anotación                 eggNOG-mapper v2.1.15,           Nombre, función, KEGG, Pfam, CAZymes                              00_annotation/",
"                              InterProScan 5.78 (Pfam), run_dbcan 5.2.9",
"12. Tablas                    R: 30_export_tables.R (formato original), 31_friendly_tables.R (este libro y el LEGIBLE)",
"",
"HOJAS DE ESTE LIBRO",
"  1 Salmon crudo Usand57       : el archivo quant.sf tal cual sale de Salmon, para una muestra.",
"  2 Conteos por gen (tximport) : lecturas por gen y muestra, las 35 muestras (lo que recibe DESeq2).",
"  3 Conteos normalizados       : los mismos conteos corregidos por DESeq2.",
"  4 Ejemplo un gen             : un gen seguido desde Salmon hasta el FDR, con el cálculo a mano al lado del de DESeq2.",
"",
"Scripts: scripts/06_salmon_index.sh, scripts/07_salmon_quant.sh, scripts/R/20_import_counts.R, scripts/R/21_DE_host.R, scripts/R/30_export_tables.R, scripts/R/31_friendly_tables.R.")
writeData(wb2, 1, data.frame(x = leeme2), colNames = FALSE)
addStyle(wb2, 1, createStyle(fontName = "Courier New", fontSize = 10), rows = 3:length(leeme2), cols = 1, gridExpand = TRUE)
addStyle(wb2, 1, st_title, rows = 1, cols = 1); setColWidths(wb2, 1, 1, 170)
saveWorkbook(wb2, file.path(out, "Del_Salmon_a_DESeq2.xlsx"), overwrite = TRUE)
fwrite(step, file.path(out, "ejemplo_un_gen_pasos_1a4.tsv"), sep = "\t"); fwrite(summ, file.path(out, "ejemplo_un_gen_pasos_5a11.tsv"), sep = "\t")
cat("OK Del_Salmon_a_DESeq2.xlsx; gen de ejemplo:", g, "\n")
