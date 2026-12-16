# 34 · Anotación funcional de los 189 genes del núcleo (responden a la infección en las 3 fases).
# Prueba de SOBRE-REPRESENTACIÓN (hipergeométrica) del núcleo frente a los 7.567 genes probados, en:
#   GO (eggNOG) · rutas KEGG (eggNOG) · dominios Pfam (InterProScan) · categorías COG · conjuntos curados (R23)
# Se analiza el núcleo completo y, por separado, los que suben y los que bajan en todas las comparaciones.
# OJO: esto es distinto de fgsea (R23). fgsea usa el ranking de UN contraste sin umbral; aquí se pregunta si una
#      lista ya definida (el núcleo) está enriquecida respecto del universo de genes probados.
# Salidas en results/tables/08_nucleo/
# Uso (Slurm): sbatch -J R34 --export=ALL,RSCRIPT=$HOME/.conda/envs/metaT_micro/bin/Rscript scripts/12_run_R.sh scripts/R/34_nucleo_anotacion.R
suppressPackageStartupMessages({ library(data.table); library(openxlsx); library(ggplot2) })
proj <- "/home/mmoreno/Usandizaga_metaT"; R <- file.path(proj, "results")
out  <- file.path(R, "tables/08_nucleo"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

mat <- fread(file.path(R, "tables/07_cruces/matriz_cruces.tsv"), sep = "\t", na.strings = c("", "NA"))
nuc <- mat[`Patrón por fase` == "Las 3 fases (núcleo)"]
univ <- fread(file.path(R, "21_DE_host/A_F_S_IvsC.tsv"), sep = "\t")$gene      # los 7.567 genes probados
ann  <- fread(file.path(R, "tables/00_annotation/Gchi_functional_annotation.tsv"), sep = "\t",
              quote = "", na.strings = c("", "-", "NA"))
pf   <- fread(file.path(R, "11_annotation/Gchi.pfam.tsv"), header = FALSE, sep = "\t", fill = TRUE)
cur  <- fread(file.path(R, "23_genesets/curated_sets_members.tsv"), sep = "\t")

core <- nuc$`Gen (ID)`
dn   <- nuc[`Dirección del cambio` == "Todas BAJAN", `Gen (ID)`]
up   <- nuc[`Dirección del cambio` == "Todas SUBEN", `Gen (ID)`]
mx   <- nuc[`Dirección del cambio` %like% "MIXTO", `Gen (ID)`]
cat(sprintf("universo %d | núcleo %d (bajan %d, suben %d, mixtos %d)\n", length(univ), length(core), length(dn), length(up), length(mx)))

# ------------------------------------------------------------------ librerías de conjuntos (sobre el universo)
explode <- function(col, sep = ",") {
  x <- ann[gene %in% univ & !is.na(get(col)), .(gene, val = get(col))]
  unique(x[, .(term = trimws(unlist(strsplit(val, sep)))), by = gene])
}
go_dt   <- explode("GOs")
kegg_dt <- explode("KEGG_Pathway")[term %like% "^map"]
cog_dt  <- explode("COG_category", sep = "")
pf[, gene := paste0("Gchi|", sub("\\.t[0-9]+$", "", V1))]   # V1 es la proteína (Gchil7274.t1); los genes llevan prefijo
pf_dt   <- unique(pf[gene %in% univ & V5 != "", .(gene, term = V5)])
pf_name <- unique(pf[, .(term = V5, name = V6)])[!duplicated(term)]
cur_dt  <- unique(cur[gene %in% univ, .(gene, term = set)])

mk <- function(dt, minS, maxS) { s <- split(dt$gene, dt$term); s[lengths(s) %between% c(minS, maxS)] }
libs <- list(GO = mk(go_dt, 10, 500), KEGG = mk(kegg_dt, 5, 500), Pfam = mk(pf_dt, 5, 500),
             COG = mk(cog_dt, 5, 99999), Curados = mk(cur_dt, 3, 99999))
cat("conjuntos por librería:", paste(sprintf("%s=%d", names(libs), lengths(libs)), collapse = "  "), "\n")

# ------------------------------------------------------------------ sobre-representación (hipergeométrica)
ora <- function(sets, hits, universe, min_hits = 2) {
  N <- length(universe); n <- length(intersect(hits, universe))
  r <- rbindlist(lapply(names(sets), function(t) {
    S <- intersect(sets[[t]], universe); K <- length(S); k <- length(intersect(S, hits))
    if (k < min_hits) return(NULL)
    data.table(term = t, genes_en_el_conjunto = K, genes_del_grupo_en_el_conjunto = k,
               esperados = round(n * K / N, 2), veces_mas_de_lo_esperado = round((k / n) / (K / N), 2),
               p = phyper(k - 1, K, N - K, n, lower.tail = FALSE),
               genes = paste(sub("^Gchi\\|", "", intersect(S, hits)), collapse = ";")) }))
  if (!nrow(r)) return(r)
  r[, FDR := p.adjust(p, "BH")][order(p)]
}
grupos <- list(`Núcleo completo (189)` = core, `Solo los que BAJAN (128)` = dn, `Solo los que SUBEN (32)` = up)
names(grupos) <- c(sprintf("Núcleo completo (%d)", length(core)), sprintf("Solo los que BAJAN (%d)", length(dn)),
                   sprintf("Solo los que SUBEN (%d)", length(up)))
RES <- rbindlist(lapply(names(grupos), function(g) rbindlist(lapply(names(libs), function(l) {
  r <- ora(libs[[l]], grupos[[g]], univ); if (!nrow(r)) return(NULL)
  cbind(grupo = g, libreria = l, r) }))), fill = TRUE)

# nombres legibles de los términos
nm <- data.table(term = character(), nombre = character())
nm <- rbind(nm, tryCatch({ suppressPackageStartupMessages(library(GO.db))
  g <- unique(RES[libreria == "GO", term])
  as.data.table(AnnotationDbi::select(GO.db, g, c("TERM","ONTOLOGY"), "GOID"))[, .(term = GOID, nombre = paste0(TERM, " [", ONTOLOGY, "]"))]
}, error = function(e) { message("GO.db no disponible: ", conditionMessage(e)); NULL }), fill = TRUE)
nm <- rbind(nm, tryCatch({ k <- KEGGREST::keggList("pathway")
  data.table(term = sub("^path:", "", names(k)), nombre = unname(k))
}, error = function(e) { message("KEGG REST no disponible: ", conditionMessage(e)); NULL }), fill = TRUE)
nm <- rbind(nm, pf_name[, .(term, nombre = name)], fill = TRUE)
COGL <- c(A="Procesamiento y modificación de ARN", B="Estructura de la cromatina", C="Producción y conversión de energía",
  D="Ciclo celular y división", E="Transporte y metabolismo de aminoácidos", F="Transporte y metabolismo de nucleótidos",
  G="Transporte y metabolismo de carbohidratos", H="Transporte y metabolismo de coenzimas", I="Transporte y metabolismo de lípidos",
  J="Traducción y biogénesis ribosomal", K="Transcripción", L="Replicación, recombinación y reparación",
  M="Pared/membrana/envoltura celular", N="Motilidad celular", O="Plegamiento y chaperonas (control de calidad de proteínas)",
  P="Transporte y metabolismo de iones inorgánicos", Q="Metabolitos secundarios (biosíntesis y transporte)",
  S="Función desconocida", T="Transducción de señales", U="Tráfico intracelular y secreción",
  V="Mecanismos de defensa", W="Estructuras extracelulares", Y="Estructura nuclear", Z="Citoesqueleto")
nm <- rbind(nm, data.table(term = names(COGL), nombre = unname(COGL)), fill = TRUE)
nm <- unique(nm, by = "term")
RES[, nombre := nm$nombre[match(term, nm$term)]]
setcolorder(RES, c("grupo","libreria","term","nombre"))
fwrite(RES, file.path(out, "sobrerrepresentacion_nucleo.tsv"), sep = "\t")
cat(sprintf("términos probados %d | con FDR < 0,05: %d | con p < 0,05: %d\n",
            nrow(RES), sum(RES$FDR < 0.05, na.rm = TRUE), sum(RES$p < 0.05)))

# ------------------------------------------------------------------ libro
st_title <- createStyle(fontSize = 14, textDecoration = "bold")
st_note  <- createStyle(fontSize = 10, fontColour = "#404040")
st_h <- function(col) createStyle(fgFill = col, textDecoration = "bold", wrapText = TRUE, valign = "top",
                                  border = "Bottom", halign = "center")
H_MAIN <- st_h("#BDD7EE"); H_MEAN <- st_h("#FFE699"); H_ANN <- st_h("#C6E0B4"); H_TEC <- st_h("#F2F2F2")
st_si <- createStyle(textDecoration = "bold")

wb <- createWorkbook()
sheets <- c("LEEME","Resumen","Los 189 genes","Enriquecimiento GO","Enriquecimiento KEGG","Enriquecimiento Pfam",
            "Categorias COG","Conjuntos curados")
for (s in sheets) addWorksheet(wb, s)

wsheet <- function(name, title, notes, dt, blocks, w = NULL, sig_col = "FDR") {
  writeData(wb, name, title, startRow = 1); addStyle(wb, name, st_title, rows = 1, cols = 1)
  for (i in seq_along(notes)) { writeData(wb, name, notes[i], startRow = 1 + i)
    addStyle(wb, name, st_note, rows = 1 + i, cols = 1) }
  hr <- length(notes) + 3
  writeData(wb, name, dt, startRow = hr, withFilter = TRUE, keepNA = FALSE)
  col0 <- 1
  for (b in blocks) { addStyle(wb, name, b$style, rows = hr, cols = col0:(col0 + b$n - 1), gridExpand = TRUE)
    col0 <- col0 + b$n }
  setRowHeights(wb, name, hr, 48); freezePane(wb, name, firstActiveRow = hr + 1, firstActiveCol = 2)
  setColWidths(wb, name, 1:ncol(dt), if (is.null(w)) rep(16, ncol(dt)) else w)
  j <- match(sig_col, names(dt))
  if (!is.na(j) && nrow(dt)) conditionalFormatting(wb, name, cols = j, rows = (hr+1):(hr+nrow(dt)),
    rule = "<0.05", style = st_si)
}

enr_sheet <- function(name, lib, extra = character()) {
  d <- RES[libreria == lib, .(`Grupo analizado` = grupo, `Término` = term, `Nombre` = nombre,
    `Genes del término en el universo` = genes_en_el_conjunto, `Genes del grupo en el término` = genes_del_grupo_en_el_conjunto,
    `Esperados por azar` = esperados, `Veces más de lo esperado` = veces_mas_de_lo_esperado,
    `p (hipergeométrica)` = signif(p, 3), `FDR` = signif(FDR, 3), `Genes` = genes)]
  wsheet(name, sprintf("Sobre-representación en %s", lib),
    c(sprintf("Universo: los %d genes probados en los contrastes de infección. Grupos: el núcleo completo y, por separado, los que bajan y los que suben.", length(univ)),
      "'Veces más de lo esperado' = proporción del término en el grupo / proporción en el universo. FDR en negrita si < 0,05.",
      "Solo se muestran términos con al menos 2 genes del grupo. El FDR se corrigió dentro de cada librería y grupo por separado.",
      extra),
    d, list(list(n = 3, style = H_MAIN), list(n = 4, style = H_MEAN), list(n = 2, style = H_TEC), list(n = 1, style = H_ANN)),
    w = c(24, 16, 52, 14, 14, 12, 13, 13, 11, 70))
}
enr_sheet("Enriquecimiento GO", "GO", "Conjuntos GO de 10 a 500 genes, igual que en fgsea (R23).")
enr_sheet("Enriquecimiento KEGG", "KEGG", "Rutas KEGG (identificadores 'map') de 5 a 500 genes.")
enr_sheet("Enriquecimiento Pfam", "Pfam", "Dominios Pfam con al menos 5 genes en el universo (InterProScan, Pfam 38.2).")
enr_sheet("Categorias COG", "COG", "Un gen puede tener varias letras COG; cada letra se cuenta por separado.")
enr_sheet("Conjuntos curados", "Curados",
  "AVISO de la auditoría: Phenolic_biosyn (4 genes), Halogenation (dominio PAP2, inespecífico) e Immune_recept (incluye PF00069, todas las quinasas) no son interpretables tal como están.")

# hoja de genes
g189 <- nuc[, .(`Gen (ID)`, `Nombre del gen`, `Función (descripción eggNOG)`, `Dirección del cambio`,
  `¿Algún cambio > 2 veces?`, `Nº de contrastes (de 6)`, `Categoría por fenotipo`)]
lf <- nuc[, .SD, .SDcols = patterns("^log2 Inf vs Ctrl")]
an <- nuc[, .(`Ortólogo KEGG (KO)`, `Rutas KEGG`, `Dominios Pfam`, `Descripción Pfam`, `CAZyme (dbCAN)`,
              `Enzima (EC)`, `Categoría COG`)]
an[, `Categoría COG (en palabras)` := sapply(strsplit(ifelse(is.na(`Categoría COG`), "", `Categoría COG`), ""),
     function(v) paste(na.omit(COGL[v]), collapse = "; "))]
d189 <- cbind(g189, lf, an)[order(`Dirección del cambio`, -`Nº de contrastes (de 6)`)]
wsheet("Los 189 genes", sprintf("Los %d genes que responden a la infección en las 3 fases", nrow(d189)),
  c("Mismo subconjunto que la hoja 'Nucleo 3 fases' de Cruces_infeccion_LEGIBLE.xlsx, con la anotación desplegada.",
    sprintf("Con descripción funcional de eggNOG: %d de %d. Los demás solo tienen dominios o ninguna anotación.",
            sum(!is.na(nuc$`Función (descripción eggNOG)`)), nrow(nuc)),
    "Los seis log2 son Infectado vs Control, contraídos con ashr; están aunque no sean significativos en esa comparación."),
  d189, list(list(n = 3, style = H_MAIN), list(n = 4, style = H_MAIN), list(n = ncol(lf), style = H_MEAN),
             list(n = ncol(an), style = H_ANN)),
  w = c(26, 14, 46, 24, 12, 12, 20, rep(13, ncol(lf)), 22, 22, 22, 30, 14, 12, 12, 40), sig_col = NA_character_)

# resumen
rowi <- 3
put <- function(tit, dt) { writeData(wb, "Resumen", tit, startRow = rowi); addStyle(wb, "Resumen", st_title, rows = rowi, cols = 1)
  writeData(wb, "Resumen", dt, startRow = rowi + 1)
  addStyle(wb, "Resumen", H_MAIN, rows = rowi + 1, cols = 1:ncol(dt), gridExpand = TRUE); rowi <<- rowi + nrow(dt) + 4 }
writeData(wb, "Resumen", "Resumen de la anotación funcional del núcleo", startRow = 1)
addStyle(wb, "Resumen", st_title, rows = 1, cols = 1)
put("Composición del núcleo", data.table(`Grupo` = c("Núcleo (responden en las 3 fases)","Bajan en todas","Suben en todas","Mixtos (suben en unas, bajan en otras)"),
                                          `Genes` = c(length(core), length(dn), length(up), length(mx))))
cob <- data.table(`Anotación` = c("Descripción funcional (eggNOG)","Ortólogo KEGG (KO)","Ruta KEGG","Dominio Pfam","CAZyme (dbCAN)","Sin ninguna anotación"),
  `Genes del núcleo` = c(sum(!is.na(nuc$`Función (descripción eggNOG)`)), sum(!is.na(nuc$`Ortólogo KEGG (KO)`)),
    sum(!is.na(nuc$`Rutas KEGG`)), sum(!is.na(nuc$`Dominios Pfam`)), sum(!is.na(nuc$`CAZyme (dbCAN)`)),
    sum(is.na(nuc$`Función (descripción eggNOG)`) & is.na(nuc$`Dominios Pfam`) & is.na(nuc$`Ortólogo KEGG (KO)`))))
cob[, `% del núcleo` := round(100 * `Genes del núcleo` / length(core), 1)]
put("Cuántos de los 189 tienen anotación", cob)
cg <- RES[libreria == "COG" & grupo == names(grupos)[1],
          .(`Letra` = term, `Categoría` = nombre, `Genes del núcleo` = genes_del_grupo_en_el_conjunto,
            `Esperados` = esperados, `Veces` = veces_mas_de_lo_esperado, `FDR` = signif(FDR, 3))][order(-`Genes del núcleo`)]
put("Categorías COG del núcleo completo", cg)
sg <- RES[FDR < 0.05, .(`Grupo` = grupo, `Librería` = libreria, `Término` = term, `Nombre` = nombre,
  `Genes` = genes_del_grupo_en_el_conjunto, `Veces` = veces_mas_de_lo_esperado, `FDR` = signif(FDR, 3))][order(FDR)]
put(sprintf("Términos significativos (FDR < 0,05): %d", nrow(sg)),
    if (nrow(sg)) sg else data.table(`Resultado` = "Ningún término alcanza FDR < 0,05 en ninguna librería."))
setColWidths(wb, "Resumen", 1:7, c(40, 18, 18, 14, 12, 12, 12))

leeme <- c(
"ANOTACIÓN FUNCIONAL DEL NÚCLEO (189 GENES)",
"",
"El núcleo son los genes que responden a la infección (FDR < 0,05) en las TRES fases, usando el criterio de unión",
"dentro de cada fase (sensible O resistente). Salen de Cruces_infeccion_LEGIBLE.xlsx.",
"Es el conjunto más defendible de los cruces: al aparecer en las tres fases, no depende de la potencia de un grupo.",
"",
"QUÉ PRUEBA SE HIZO",
"  Sobre-representación (prueba hipergeométrica, equivalente al test exacto de Fisher de una cola).",
"  La pregunta es: entre los 189 genes del núcleo, ¿hay más genes de alguna función de los que cabría esperar",
"  si se hubieran sacado al azar de los 7.567 genes probados?",
"  Se corrigió por FDR (Benjamini-Hochberg) dentro de cada librería y cada grupo.",
"",
"EN QUÉ SE DIFERENCIA DE fgsea (R23)",
"  fgsea ordena TODOS los genes por el estadístico de un contraste y no usa umbral: detecta desplazamientos suaves",
"  de un conjunto entero. Aquí la lista ya está fijada (los 189) y se pregunta por su composición. Son preguntas",
"  distintas y pueden no coincidir; ninguna es 'la correcta'.",
"",
"HOJAS",
"  Resumen               : composición del núcleo, cuántos genes tienen anotación y qué términos salen significativos.",
"  Los 189 genes         : el listado completo con su anotación y sus seis log2.",
"  Enriquecimiento GO/KEGG/Pfam, Categorias COG, Conjuntos curados : una fila por término probado.",
"",
"PRECAUCIONES",
"  · 189 genes es una lista pequeña: la prueba tiene poca potencia y un solo gen puede mover el resultado.",
"    Por eso se muestran también los términos con p < 0,05 que no sobreviven al FDR; ésos son exploratorios.",
"  · Una parte del núcleo no tiene descripción funcional (ver la hoja Resumen). Los genes sin anotar no pueden",
"    enriquecer nada, así que el análisis solo ve la parte anotada del núcleo.",
"  · 'Veces más de lo esperado' con denominadores pequeños se dispara; mirar siempre junto al número de genes.",
"  · Los conjuntos curados Phenolic_biosyn, Halogenation e Immune_recept están cuestionados por la auditoría.",
"",
"FUENTE DE LAS BASES: eggNOG 5.0.2, Pfam 38.2 y dbCAN 5.2.9; ver docs/METHODS.md §2.6.6.")
writeData(wb, "LEEME", data.frame(x = leeme), colNames = FALSE)
addStyle(wb, "LEEME", st_title, cols = 1, gridExpand = TRUE,
         rows = which(leeme %in% c("ANOTACIÓN FUNCIONAL DEL NÚCLEO (189 GENES)","QUÉ PRUEBA SE HIZO",
                                   "EN QUÉ SE DIFERENCIA DE fgsea (R23)","HOJAS","PRECAUCIONES")))
setColWidths(wb, "LEEME", 1, 150)
saveWorkbook(wb, file.path(out, "Nucleo_189_anotacion_LEGIBLE.xlsx"), overwrite = TRUE)

# ------------------------------------------------------------------ figura: términos con p < 0,05
top <- RES[p < 0.05][order(p)][, head(.SD, 12), by = .(grupo, libreria)]
if (nrow(top)) {
  top[, etq := paste0(libreria, ": ", ifelse(is.na(nombre), term, substr(nombre, 1, 55)))]
  top[, etq := factor(etq, levels = rev(unique(etq[order(grupo, p)])))]
  ggsave(file.path(out, "nucleo_terminos_enriquecidos.pdf"),
    ggplot(top, aes(veces_mas_de_lo_esperado, etq, fill = FDR < 0.05)) +
      geom_col() + facet_wrap(~ grupo, scales = "free_y", ncol = 1) +
      scale_fill_manual(values = c(`FALSE` = "#BDD7EE", `TRUE` = "#9C0006"), labels = c("p < 0,05", "FDR < 0,05")) +
      labs(x = "Veces más de lo esperado por azar", y = NULL, fill = NULL,
           title = "Funciones sobre-representadas en el núcleo de 189 genes",
           subtitle = "Barras rojas: sobreviven a la corrección por FDR. Azules: solo p < 0,05 (exploratorias).") +
      theme_bw(base_size = 9) + theme(legend.position = "bottom"),
    width = 10, height = 11)
}
cat("OK Nucleo_189_anotacion_LEGIBLE.xlsx\n")
