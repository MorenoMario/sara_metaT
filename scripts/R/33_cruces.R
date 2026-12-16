# 33 · Cruces de los genes que responden a la infección (familia A), para reducir las listas a algo manejable.
# Criterio acordado con el usuario (2026-12-15):
#   · DEG = padj < 0,05, SIN filtro de fold change (el filtro de 2 veces va como columna marcada, no redefine nada).
#   · "Los genes de una fase" = los que responden en sensible O en resistente de esa fase (unión).
#   · Los cruces ORDENAN y REDUCEN; no prueban diferencias entre fases ni entre fenotipos. Para eso están las
#     hojas C (interacción S vs R por fase) y el LRT2, que se cruzan en la hoja de control.
# Salidas en results/tables/07_cruces/:
#   Cruces_infeccion_LEGIBLE.xlsx, matriz_cruces.tsv, upset_6_contrastes.pdf, upset_3_fases.pdf, heatmap_nucleo.pdf
# Uso (Slurm): sbatch -J R33 --export=ALL,RSCRIPT=$HOME/.conda/envs/metaT_micro/bin/Rscript scripts/12_run_R.sh scripts/R/33_cruces.R
suppressPackageStartupMessages({ library(data.table); library(openxlsx); library(UpSetR)
                                 library(ComplexHeatmap); library(circlize) })
proj <- "/home/mmoreno/Usandizaga_metaT"; R <- file.path(proj, "results")
out  <- file.path(R, "tables/07_cruces"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

PH <- c(F = "Hembra", M = "Macho", T = "Tetrasporofito")
PT <- c(S = "Sensible", R = "Resistente")
key <- CJ(ph = c("F","M","T"), pt = c("S","R"), sorted = FALSE)[order(ph, pt)]
key[, id  := sprintf("A_%s_%s_IvsC", ph, pt)]
key[, lab := sprintf("%s %s", PH[ph], PT[pt])]

A <- lapply(setNames(key$id, key$id), function(i)
  fread(file.path(R, "21_DE_host", paste0(i, ".tsv")), sep = "\t"))
ann <- fread(file.path(R, "tables/00_annotation/Gchi_functional_annotation.tsv"), sep = "\t", quote = "")
ann[, GOs := NULL]
Cs  <- lapply(setNames(c("F","M","T"), c("F","M","T")), function(p)
  fread(file.path(R, "21_DE_host", sprintf("C_%s_interaction.tsv", p)), sep = "\t"))
L1 <- fread(file.path(R, "21_DE_host/LRT_any_treatment_effect.tsv"), sep = "\t")
L2 <- fread(file.path(R, "21_DE_host/LRT_3way_interaction.tsv"), sep = "\t")

# ------------------------------------------------------------------ matriz base
sig_of  <- function(x) x[!is.na(padj) & padj < 0.05, gene]
lists   <- lapply(A, sig_of)
names(lists) <- key$lab
universe <- sort(Reduce(union, lists))
cat(sprintf("Genes probados: %d | unión de los 6 contrastes: %d\n", nrow(A[[1]]), length(universe)))

col_of <- function(i, col) A[[i]][[col]][match(universe, A[[i]][["gene"]])]
S  <- as.data.table(lapply(key$id, function(i) { p <- col_of(i, "padj"); !is.na(p) & p < 0.05 }))
LF <- as.data.table(lapply(key$id, function(i) col_of(i, "log2FC_shrunk")))
PJ <- as.data.table(lapply(key$id, function(i) col_of(i, "padj")))
setnames(S, key$lab); setnames(LF, key$lab); setnames(PJ, key$lab)

phase_sig <- as.data.table(lapply(c("F","M","T"), function(p) rowSums(S[, key[ph == p, lab], with = FALSE]) > 0))
setnames(phase_sig, PH[c("F","M","T")])
pt_sig <- as.data.table(lapply(c("S","R"), function(p) rowSums(S[, key[pt == p, lab], with = FALSE]) > 0))
setnames(pt_sig, PT[c("S","R")])

pat_phase <- apply(phase_sig, 1, function(v) paste(names(phase_sig)[v], collapse = " + "))
pat_phase <- ifelse(rowSums(phase_sig) == 3, "Las 3 fases (núcleo)",
             ifelse(rowSums(phase_sig) == 1, paste("Solo", pat_phase), pat_phase))
cat_pt <- ifelse(pt_sig[[1]] & pt_sig[[2]], "Sensible y Resistente",
          ifelse(pt_sig[[1]], "Solo Sensible", "Solo Resistente"))

sgn <- function(i) { s <- as.matrix(S)[i, ]; l <- as.numeric(LF[i, ])[s]
  if (!length(l)) return(NA_character_)
  if (all(l > 0)) "Todas SUBEN" else if (all(l < 0)) "Todas BAJAN" else "MIXTO (sube en unas, baja en otras)" }
dirc <- vapply(seq_along(universe), sgn, character(1))
two  <- vapply(seq_along(universe), function(i) {
  s <- as.matrix(S)[i, ]; any(abs(as.numeric(LF[i, ])[s]) > 1, na.rm = TRUE) }, logical(1))

a <- ann[match(universe, gene)]
mat <- data.table(
  `Gen (ID)` = universe, `Nombre del gen` = a$Preferred_name, `Función (descripción eggNOG)` = a$Description,
  `Nº de fases (de 3) donde responde` = rowSums(phase_sig),
  `Patrón por fase` = pat_phase,
  `Categoría por fenotipo` = cat_pt,
  `Dirección del cambio` = dirc,
  `¿Algún cambio > 2 veces?` = ifelse(two, "SÍ", "no"),
  `Nº de contrastes (de 6)` = rowSums(S))

st_title <- createStyle(fontSize = 14, textDecoration = "bold")
st_note  <- createStyle(fontSize = 10, fontColour = "#404040")
st_h <- function(col) createStyle(fgFill = col, textDecoration = "bold", wrapText = TRUE, valign = "top",
                                  border = "Bottom", halign = "center")
H_MAIN <- st_h("#BDD7EE"); H_MEAN <- st_h("#FFE699"); H_SMP <- st_h("#E7E6E6")
H_ANN  <- st_h("#C6E0B4"); H_TEC  <- st_h("#F2F2F2")
st_up <- createStyle(fontColour = "#9C0006", bgFill = "#FFC7CE")
st_dn <- createStyle(fontColour = "#1F4E79", bgFill = "#DDEBF7")
st_mx <- createStyle(fontColour = "#7F6000", bgFill = "#FFF2CC")
annot_cols <- function(g) { x <- ann[match(g, gene)]
  data.table(`Ortólogo KEGG (KO)` = x$KEGG_ko, `Rutas KEGG` = x$KEGG_Pathway, `Dominios Pfam` = x$PFAMs,
             `Descripción Pfam` = x$Pfam_desc, `CAZy (eggNOG)` = x$CAZy, `CAZyme (dbCAN)` = x$CAZyme_dbCAN,
             `Enzima (EC)` = x$EC, `Categoría COG` = x$COG_category) }

LFn <- copy(LF); setnames(LFn, paste0("log2 Inf vs Ctrl\n", names(LF)))
Sn  <- copy(S)[, lapply(.SD, function(v) ifelse(v, "SÍ", "no"))]; setnames(Sn, paste0("¿Significativo?\n", names(S)))
PJn <- copy(PJ)[, lapply(.SD, signif, 3)]; setnames(PJn, paste0("TÉCNICO: FDR\n", names(PJ)))
full <- cbind(mat, LFn, Sn, annot_cols(universe), PJn)
full <- full[order(-`Nº de fases (de 3) donde responde`, -`Nº de contrastes (de 6)`, `Gen (ID)`)]
fwrite(full, file.path(out, "matriz_cruces.tsv"), sep = "\t")

# ------------------------------------------------------------------ hoja de control contra C y LRT
getp <- function(x, g) { p <- x$padj[match(g, x$gene)]; p }
ctrl <- data.table(`Gen (ID)` = universe, `Patrón por fase` = pat_phase, `Categoría por fenotipo` = cat_pt,
  `FDR interacción Hembra (C1)` = signif(getp(Cs$F, universe), 3),
  `FDR interacción Macho (C2)` = signif(getp(Cs$M, universe), 3),
  `FDR interacción Tetra (C3)` = signif(getp(Cs$T, universe), 3),
  `FDR LRT1 (responde a la infección)` = signif(getp(L1, universe), 3),
  `FDR LRT2 (interacción triple)` = signif(getp(L2, universe), 3))
anyC <- Reduce(`|`, lapply(Cs, function(x) { p <- getp(x, universe); !is.na(p) & p < 0.05 }))
sig2 <- { p <- getp(L2, universe); !is.na(p) & p < 0.05 }
ctrl[, `¿La interacción respalda que S y R responden distinto?` := ifelse(anyC, "SÍ (alguna hoja C significativa)", "no")]
ctrl[, `¿LRT2 significativo? (la respuesta depende de fase Y fenotipo)` := ifelse(sig2, "SÍ", "no")]

# ------------------------------------------------------------------ resumen
rp <- mat[, .N, by = .(`Patrón por fase`)][order(-N)]
rf <- mat[, .N, by = .(`Categoría por fenotipo`)][order(-N)]
rd <- mat[, .N, by = .(`Dirección del cambio`)][order(-N)]
r2 <- mat[, .N, by = .(`¿Algún cambio > 2 veces?`)][order(-N)]
chk <- data.table(
  `Categoría` = c("Solo Sensible", "Solo Resistente", "Sensible y Resistente"),
  `Genes` = sapply(c("Solo Sensible","Solo Resistente","Sensible y Resistente"), function(k) sum(cat_pt == k)),
  `Con interacción C significativa` = sapply(c("Solo Sensible","Solo Resistente","Sensible y Resistente"),
                                             function(k) sum(cat_pt == k & anyC)),
  `% respaldado por la interacción` = sapply(c("Solo Sensible","Solo Resistente","Sensible y Resistente"),
                                             function(k) round(100 * sum(cat_pt == k & anyC) / sum(cat_pt == k), 1)))
chk2 <- data.table(
  `Patrón por fase` = rp$`Patrón por fase`,
  `Genes` = rp$N,
  `Con LRT2 significativo` = sapply(rp$`Patrón por fase`, function(k) sum(pat_phase == k & sig2)),
  `% respaldado por el LRT2` = sapply(rp$`Patrón por fase`, function(k) round(100 * sum(pat_phase == k & sig2) / sum(pat_phase == k), 1)))

# ------------------------------------------------------------------ libro
wb <- createWorkbook()
for (s in c("LEEME","Resumen","Matriz de cruces","Nucleo 3 fases","Control interaccion")) addWorksheet(wb, s)

wsheet <- function(name, title, notes, dt, blocks, start = NULL, w = NULL) {
  writeData(wb, name, title, startRow = 1); addStyle(wb, name, st_title, rows = 1, cols = 1)
  for (i in seq_along(notes)) { writeData(wb, name, notes[i], startRow = 1 + i)
    addStyle(wb, name, st_note, rows = 1 + i, cols = 1) }
  hr <- length(notes) + 3
  writeData(wb, name, dt, startRow = hr, withFilter = TRUE, keepNA = FALSE)
  col0 <- 1
  for (b in blocks) { addStyle(wb, name, b$style, rows = hr, cols = col0:(col0 + b$n - 1), gridExpand = TRUE)
    col0 <- col0 + b$n }
  setRowHeights(wb, name, hr, 48); freezePane(wb, name, firstActiveRow = hr + 1, firstActiveCol = 2)
  setColWidths(wb, name, 1:ncol(dt), if (is.null(w)) c(26, 14, 42, rep(14, ncol(dt) - 3)) else w)
  j <- match("Dirección del cambio", names(dt)); rr <- (hr + 1):(hr + nrow(dt))
  if (!is.na(j)) {
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "SUBEN", style = st_up)
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "BAJAN", style = st_dn)
    conditionalFormatting(wb, name, cols = j, rows = rr, type = "contains", rule = "MIXTO", style = st_mx) }
  hr
}
blocks_full <- list(list(n = 3, style = H_MAIN), list(n = 6, style = H_MAIN), list(n = 6, style = H_MEAN),
                    list(n = 6, style = H_SMP), list(n = 8, style = H_ANN), list(n = 6, style = H_TEC))
wsheet("Matriz de cruces",
  sprintf("Los %d genes que responden a la infección en al menos uno de los 6 contrastes", nrow(full)),
  c("Un gen entra si tiene FDR < 0,05 en al menos uno de los 6 contrastes Infectado vs Control (familia A). NO se filtró por fold change.",
    "'Nº de fases' usa el criterio de unión: una fase cuenta si el gen responde en su sensible O en su resistente.",
    "Amarillo: log2 contraído (ashr) en cada contraste, esté o no significativo. Gris: si en ese contraste alcanza FDR < 0,05.",
    "Dirección: entre los contrastes donde SÍ es significativo. MIXTO = sube en unos y baja en otros (ojo al interpretarlo como 'compartido').",
    "AVISO: que un gen salga en una fase y no en otra NO demuestra que la respuesta sea distinta entre fases; ver la hoja 'Control interaccion'."),
  full, blocks_full)
nuc <- full[`Patrón por fase` == "Las 3 fases (núcleo)"]
wsheet("Nucleo 3 fases",
  sprintf("Los %d genes que responden a la infección en las 3 fases", nrow(nuc)),
  c("Subconjunto de la hoja anterior: responden en hembra, macho y tetrasporofito (criterio de unión dentro de cada fase).",
    sprintf("De ellos, %d tienen algún cambio mayor de 2 veces y %d cambian de forma coherente en todas las comparaciones donde son significativos.",
            sum(nuc$`¿Algún cambio > 2 veces?` == "SÍ"), sum(nuc$`Dirección del cambio` != "MIXTO (sube en unas, baja en otras)")),
    "Es el candidato a 'respuesta general a la infección', independiente de fase y fenotipo."),
  nuc, blocks_full)
wsheet("Control interaccion",
  "Control: ¿las pruebas formales respaldan las categorías de los cruces?",
  c("Las hojas C prueban si la respuesta a la infección difiere entre Sensible y Resistente DENTRO de cada fase.",
    "El LRT2 prueba si la respuesta depende a la vez de la fase y del fenotipo.",
    "Un gen clasificado 'Solo Sensible' en los cruces solo puede llamarse específico de sensibles si además su interacción es significativa.",
    "No hay prueba calculada de fase contra fase (p. ej. hembra vs macho): el LRT2 es lo más cercano disponible."),
  ctrl, list(list(n = 3, style = H_MAIN), list(n = 5, style = H_TEC), list(n = 2, style = H_MAIN)),
  w = c(26, 26, 22, rep(16, 5), 40, 40))

writeData(wb, "Resumen", "Resumen de los cruces", startRow = 1)
addStyle(wb, "Resumen", st_title, rows = 1, cols = 1)
rowi <- 3
put <- function(tit, dt) { writeData(wb, "Resumen", tit, startRow = rowi); addStyle(wb, "Resumen", st_title, rows = rowi, cols = 1)
  writeData(wb, "Resumen", dt, startRow = rowi + 1)
  addStyle(wb, "Resumen", H_MAIN, rows = rowi + 1, cols = 1:ncol(dt), gridExpand = TRUE)
  rowi <<- rowi + nrow(dt) + 4 }
put("Genes por contraste (FDR < 0,05, sin filtro de fold change)",
    data.table(`Contraste` = names(lists), `Genes` = lengths(lists)))
put("Patrón por fase (criterio de unión)", rp)
put("Categoría por fenotipo", rf)
put("Dirección del cambio", rd)
put("¿Algún cambio mayor de 2 veces?", r2)
put("Control: categorías por fenotipo respaldadas por la interacción (hojas C)", chk)
put("Control: patrones por fase respaldados por el LRT2", chk2)
setColWidths(wb, "Resumen", 1:4, c(34, 12, 24, 24))

leeme <- c(
"CRUCES DE LOS GENES QUE RESPONDEN A LA INFECCIÓN",
"",
"Para qué sirve este archivo: reducir las seis listas de genes de la familia A (Infectado vs Control) a unas pocas",
"categorías con las que se pueda trabajar, en vez de mirar miles de genes contraste por contraste.",
"",
"CRITERIOS (acordados antes de generarlo)",
"  · Un gen 'responde' si tiene FDR < 0,05. NO se aplicó filtro de fold change: la columna '¿Algún cambio > 2 veces?'",
"    marca cuáles lo superan, para que pueda filtrarse en Excel sin rehacer nada.",
"  · 'Los genes de una fase' = los que responden en el sensible O en el resistente de esa fase (criterio de unión).",
"  · Los log2 son los contraídos con ashr, los mismos del libro del hospedero.",
"",
"HOJAS",
"  Resumen             : cuántos genes hay en cada categoría, y el control contra las pruebas formales.",
"  Matriz de cruces    : todos los genes de la unión, con su patrón, su dirección y sus valores en los 6 contrastes.",
"  Nucleo 3 fases      : los que responden en las tres fases.",
"  Control interaccion : para cada gen, el FDR de las hojas C y de los dos LRT.",
"",
"LO QUE ESTE ARCHIVO NO DEMUESTRA",
"  Que un gen aparezca en una categoría y no en otra NO es una prueba estadística de diferencia. La ausencia de",
"  significancia en una fase puede deberse solo a que quedó justo por encima del umbral, o a que ese grupo tiene",
"  menos potencia (macho sensible control tiene n = 2). Para afirmar 'específico de sensibles' o 'específico de una",
"  fase' hay que apoyarse en la interacción: hojas C y LRT2, cruzadas en la hoja 'Control interaccion'.",
"",
"FIGURAS (misma carpeta)",
"  upset_6_contrastes.pdf : solapamiento de las seis listas.",
"  upset_3_fases.pdf      : solapamiento de las tres fases (criterio de unión).",
"  heatmap_nucleo.pdf     : log2 de los genes del núcleo en los seis contrastes.")
writeData(wb, "LEEME", data.frame(x = leeme), colNames = FALSE)
addStyle(wb, "LEEME", st_title, cols = 1, gridExpand = TRUE,
         rows = which(leeme %in% c("CRUCES DE LOS GENES QUE RESPONDEN A LA INFECCIÓN","CRITERIOS (acordados antes de generarlo)",
                                   "HOJAS","LO QUE ESTE ARCHIVO NO DEMUESTRA","FIGURAS (misma carpeta)")))
setColWidths(wb, "LEEME", 1, 150)
saveWorkbook(wb, file.path(out, "Cruces_infeccion_LEGIBLE.xlsx"), overwrite = TRUE)

# ------------------------------------------------------------------ figuras
pdf(file.path(out, "upset_6_contrastes.pdf"), width = 9, height = 6)
print(upset(fromList(lists), nsets = 6, order.by = "freq", nintersects = 25,
            mainbar.y.label = "Genes compartidos", sets.x.label = "Genes por contraste",
            text.scale = c(1.3, 1.2, 1.1, 1, 1.3, 1.1)))
dev.off()
ph_lists <- lapply(setNames(c("F","M","T"), PH[c("F","M","T")]), function(p) Reduce(union, lists[key[ph == p, lab]]))
pdf(file.path(out, "upset_3_fases.pdf"), width = 7, height = 5)
print(upset(fromList(ph_lists), nsets = 3, order.by = "freq",
            mainbar.y.label = "Genes compartidos", sets.x.label = "Genes por fase",
            text.scale = c(1.3, 1.2, 1.1, 1, 1.3, 1.1)))
dev.off()

hm <- as.matrix(LF[match(nuc$`Gen (ID)`, universe)])
rownames(hm) <- sub("^Gchi\\|", "", nuc$`Gen (ID)`); colnames(hm) <- key$lab
lim <- quantile(abs(hm), 0.98, na.rm = TRUE)
pdf(file.path(out, "heatmap_nucleo.pdf"), width = 7, height = max(6, nrow(hm) * 0.12))
draw(Heatmap(hm, name = "log2\nInf vs Ctrl",
     col = colorRamp2(c(-lim, 0, lim), c("#1F4E79", "white", "#9C0006")),
     cluster_columns = FALSE, show_row_names = nrow(hm) <= 200, row_names_gp = gpar(fontsize = 5),
     column_names_gp = gpar(fontsize = 9), column_title = sprintf("Núcleo: %d genes que responden en las 3 fases", nrow(hm))))
dev.off()

cat(sprintf("OK  union=%d  nucleo=%d  soloS=%d  soloR=%d\n",
            nrow(full), nrow(nuc), sum(cat_pt == "Solo Sensible"), sum(cat_pt == "Solo Resistente")))
