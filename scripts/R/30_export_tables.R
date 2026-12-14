# 30 · Exportación de todas las tablas de resultados (para el equipo, material suplementario y repositorio).
# Solo lee resultados ya calculados (pasos 04–25) salvo una excepción: reajusta el modelo DESeq2 con TIN para
# exportar los resultados completos de sensibilidad (antes solo se guardaba el resumen).
# Salida: results/tables/<bloque>/...  (TSV; y un libro .xlsx por bloque si openxlsx está instalado)
# Formatos "originales":
#  - DESeq2: columnas de results() sin renombrar (baseMean, log2FoldChange, lfcSE, stat, pvalue, padj)
#            + log2FoldChange_ashr (lfcShrink) + anotación funcional.
#  - Bracken: formato de combine_bracken_outputs.py (name, taxonomy_id, taxonomy_lvl, <S>_num, <S>_frac).
#  - Kraken2: lecturas por clado (columna 2 del k2report) por rango, en formato ancho, con linaje.
# Uso: RSCRIPT=~/.conda/envs/metaT_micro/bin/Rscript sbatch -J R30 scripts/12_run_R.sh scripts/R/30_export_tables.R
suppressPackageStartupMessages({ library(data.table); library(DESeq2); library(jsonlite) })
proj <- "/home/mmoreno/Usandizaga_metaT"; R <- file.path(proj, "results")
T0 <- file.path(R, "tables"); dir.create(T0, showWarnings = FALSE)
od <- function(x) { p <- file.path(T0, x); dir.create(p, showWarnings = FALSE, recursive = TRUE); p }
w  <- function(x, dir, f) fwrite(x, file.path(dir, f), sep = "\t", na = "NA", quote = FALSE)
meta <- fread(file.path(proj, "config/samples.tsv"))
book <- list()                       # hojas para los .xlsx: book[[bloque]][[hoja]] <- data.table

# ---------------------------------------------------------------- anotación funcional
read_emapper <- function(sp) {
  e <- fread(cmd = paste("grep -v '^##'", file.path(R, "11_annotation", paste0(sp, ".emapper.annotations"))),
             sep = "\t", quote = "")
  setnames(e, 1, "query")
  e[, gene := paste0(sp, "|", if (sp == "Gchi") sub("\\.t[0-9]+$", "", query) else sub("\\.p[0-9]+$", "", query))]
  e[, lapply(.SD, function(v) paste(unique(v[v != "-"]), collapse = ";")), by = gene,
    .SDcols = c("Preferred_name","Description","COG_category","EC","KEGG_ko","KEGG_Pathway","CAZy","PFAMs","GOs")]
}
read_pfam <- function(sp) {
  p <- fread(file.path(R, "11_annotation", paste0(sp, ".pfam.tsv")), header = FALSE, sep = "\t", fill = TRUE)
  p[, gene := paste0(sp, "|", if (sp == "Gchi") sub("\\.t[0-9]+$", "", V1) else sub("\\.p[0-9]+$", "", V1))]
  p[, .(Pfam_acc = paste(unique(V5), collapse = ";"), Pfam_desc = paste(unique(V6), collapse = ";")), by = gene]
}
read_dbcan <- function(sp) {
  d <- fread(file.path(R, "11_annotation", paste0("dbcan_", sp), "overview.tsv"), sep = "\t")
  setnames(d, 1, "query"); d <- d[`#ofTools` >= 2]          # criterio dbCAN: ≥ 2 herramientas coinciden
  d[, gene := paste0(sp, "|", if (sp == "Gchi") sub("\\.t[0-9]+$", "", query) else sub("\\.p[0-9]+$", "", query))]
  d[, .(CAZyme_dbCAN = paste(unique(`Recommend Results`), collapse = ";")), by = gene]
}
annot <- lapply(c(Gchi = "Gchi", Ahum = "Ahum"), function(sp)
  Reduce(function(a, b) merge(a, b, by = "gene", all = TRUE), list(read_emapper(sp), read_pfam(sp), read_dbcan(sp))))
ann <- function(x, sp) { y <- merge(annot[[sp]][, !"GOs"], x, by = "gene", all.y = TRUE, sort = FALSE)
  setcolorder(y, names(x)); y }   # columnas originales primero, anotación al final
D <- od("00_annotation")
for (sp in names(annot)) w(annot[[sp]], D, paste0(sp, "_functional_annotation.tsv"))

# ---------------------------------------------------------------- 01 QC por muestra
D <- od("01_QC")
fp <- rbindlist(lapply(meta$sample, function(s) {
  j <- fromJSON(file.path(R, "04_qc", paste0(s, ".fastp.json")))
  b <- j$summary$before_filtering; a <- j$summary$after_filtering; f <- j$filtering_result
  data.table(sample = s, reads_raw = b$total_reads, q30_raw = b$q30_rate, reads_trimmed = a$total_reads,
             q30_trimmed = a$q30_rate, mean_len_R1_trimmed = a$read1_mean_length,
             pct_retained = 100 * a$total_reads / b$total_reads,
             too_short = f$too_short_reads, low_quality = f$low_quality_reads,
             adapter_trimmed_reads = j$adapter_cutting$adapter_trimmed_reads %||% NA_real_)
}))
rr  <- fread(file.path(R, "rrna_counts.tsv"), header = FALSE, col.names = c("sample","pairs_nonrRNA","pairs_rRNA"))
rr[, pct_rRNA := 100 * pairs_rRNA / (pairs_nonrRNA + pairs_rRNA)]
sal <- fread(file.path(R, "20_counts/organism_assignment_summary.tsv"))[, .(sample, salmon_processed = processed,
         salmon_mapped = mapped, salmon_decoy = decoy, host_reads, epi_reads_all = epi_reads, pct_host, pct_epi, pct_unassigned)]
tin <- rbindlist(lapply(list.files(file.path(R, "08_tin"), "summary\\.txt$", full.names = TRUE), fread))
tin <- tin[, .(sample = sub("_host_mapped_Gchi.sorted.bam", "", Bam_file), TIN_median = `TIN(median)`, TIN_mean = `TIN(mean)`)]
load <- fread(file.path(R, "22_epiphyte/epiphyte_load.tsv"))[, .(sample, epi_specific_reads = epi_reads, epiphyte_load = load)]
qc <- Reduce(function(a, b) merge(a, b, by = "sample", all.x = TRUE), list(meta, fp, rr, sal, tin, load))
w(qc, D, "sample_QC_summary.tsv"); book$QC$samples <- qc

# ---------------------------------------------------------------- 02 DESeq2 hospedero
D <- od("02_DESeq2_host")
dds <- readRDS(file.path(R, "21_DE_host/dds_group.rds"))
w(data.table(gene = rownames(dds), counts(dds)), D, "counts_raw_filtered.tsv")
w(data.table(gene = rownames(dds), counts(dds, normalized = TRUE)), D, "counts_normalized.tsv")
w(data.table(gene = rownames(dds), assay(vst(dds, blind = TRUE))), D, "vst_blind.tsv")
w(data.table(gene = rownames(dds), normalizationFactors(dds)), D, "normalization_factors_tximport.tsv")
w(as.data.table(as.data.frame(colData(dds)), keep.rownames = "sample_rowname"), D, "colData.tsv")
fix_cols <- function(f) {                      # tablas de 21: renombrar a las columnas originales de results()
  x <- fread(f, sep = "\t"); setnames(x, c("log2FC","log2FC_shrunk"), c("log2FoldChange","log2FoldChange_ashr"), skip_absent = TRUE)
  setcolorder(x, intersect(c("gene","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj","log2FoldChange_ashr"), names(x))); x
}
cons <- sub("\\.tsv$", "", list.files(file.path(R, "21_DE_host"), "^[ABC]_.*\\.tsv$"))
allres <- list()
for (nm in cons) {
  x <- fix_cols(file.path(R, "21_DE_host", paste0(nm, ".tsv"))); allres[[nm]] <- x
  xa <- ann(x, "Gchi")[order(pvalue)]
  w(xa, D, paste0(nm, "_DESeq2_results.tsv"))
  w(xa[padj < 0.05], D, paste0(nm, "_DEG_padj05.tsv"))
  book$DESeq2_host[[nm]] <- xa[padj < 0.05]
}
for (nm in c("LRT_any_treatment_effect","LRT_3way_interaction")) {
  x <- ann(fread(file.path(R, "21_DE_host", paste0(nm, ".tsv")), sep = "\t"), "Gchi")[order(pvalue)]
  w(x, D, paste0(nm, "_DESeq2_results.tsv")); book$DESeq2_host[[nm]] <- x[padj < 0.05]
}
# matriz ancha gen × contraste (log2FC, padj)
wide <- dcast(rbindlist(lapply(names(allres), function(n) allres[[n]][, .(gene, contrast = n, log2FoldChange, padj)])),
              gene ~ contrast, value.var = c("log2FoldChange","padj"))
w(ann(wide, "Gchi"), D, "all_contrasts_log2FC_padj_wide.tsv")
summ <- fread(file.path(R, "21_DE_host/DEG_summary.tsv")); w(summ, D, "DEG_summary.tsv"); book$DESeq2_host$DEG_summary <- summ
pca <- fread(file.path(R, "21_DE_host/pca_vst.tsv")); w(pca, D, "PCA_vst_top1000.tsv")
# Sensibilidad TIN: resultados completos (reajuste con TIN estandarizado como covariable)
d <- readRDS(file.path(R, "20_counts/txi_dual.rds")); md <- as.data.frame(d$meta); rownames(md) <- md$sample
md$TIN_z <- as.numeric(scale(tin$TIN_median[match(md$sample, tin$sample)]))
ddt <- DESeqDataSetFromTximport(d$txi_host, colData = md, design = ~ 0 + group + TIN_z)
ddt <- DESeq(ddt[rownames(dds), ], quiet = TRUE)
g <- levels(ddt$group); D2 <- od("02_DESeq2_host/TIN_sensitivity")
for (nm in grep("^A_", cons, value = TRUE)) {
  p <- strsplit(nm, "_")[[1]]; v <- setNames(numeric(length(g) + 1), c(paste0("group", g), "TIN_z"))
  v[paste0("group", p[2], "_", p[3], "_I")] <- 1; v[paste0("group", p[2], "_", p[3], "_C")] <- -1
  r <- results(ddt, contrast = v, alpha = 0.05)
  w(ann(data.table(gene = rownames(r), as.data.frame(r)), "Gchi")[order(pvalue)], D2, paste0(nm, "_TINadj_DESeq2_results.tsv"))
}
w(fread(file.path(R, "21_DE_host/sensitivity_TIN.tsv")), D2, "sensitivity_TIN_summary.tsv")

# ---------------------------------------------------------------- 03 epífito
D <- od("03_epiphyte")
ld <- fread(file.path(R, "22_epiphyte/epiphyte_load.tsv")); w(ld, D, "epiphyte_load_per_sample.tsv"); book$Epiphyte$load <- ld
em <- fread(file.path(R, "22_epiphyte/load_S_vs_R_by_phase.tsv"))
em[, p.value_holm_across_phases := p.adjust(p.value, "holm")]   # R22 ajustaba dentro de fase (1 prueba): Holm real entre las 3 fases
w(em, D, "load_S_vs_R_by_phase_emmeans.tsv"); book$Epiphyte$load_SvsR <- em
bg <- fread(file.path(R, "20_counts/Ahum_gene_background.tsv")); w(ann(bg, "Ahum"), D, "Ahum_gene_background_specificity.tsv")
dde <- readRDS(file.path(R, "22_epiphyte/dds_epiphyte.rds"))
w(data.table(gene = rownames(dde), counts(dde, normalized = TRUE)), D, "Ahum_counts_normalized_infected.tsv")
for (f in list.files(file.path(R, "22_epiphyte"), "^Ahum_.*onS_vs_onR\\.tsv$", full.names = TRUE)) {
  x <- ann(fread(f, sep = "\t"), "Ahum")[order(pvalue)]
  w(x, D, sub("\\.tsv$", "_DESeq2_results.tsv", basename(f))); book$Epiphyte[[sub("\\.tsv$", "", basename(f))]] <- x[padj < 0.05]
}
# CAZymes agarolíticas / de pared del epífito (GH16, GH50, GH86, GH117, GH2, sulfatasas) y su expresión
caz <- annot$Ahum[grepl("GH16|GH50|GH86|GH117|GH96|GH118|CE|PL", CAZyme_dbCAN) | grepl("sulfatase", Description, ignore.case = TRUE)]
nc  <- counts(dde, normalized = TRUE)
cz  <- merge(caz, data.table(gene = rownames(nc), mean_norm_count = rowMeans(nc)), by = "gene", all.x = TRUE)
w(cz[order(-mean_norm_count)], D, "Ahum_CAZymes_agar_cellwall_expression.tsv"); book$Epiphyte$CAZymes <- cz

# ---------------------------------------------------------------- 04 genes y rutas específicas
D <- od("04_genesets_pathways")
fg <- fread(file.path(R, "23_genesets/fgsea_all.tsv"))
go_ids <- unique(fg[library == "GO", pathway]); kg_ids <- unique(fg[library == "KEGG", pathway])
go_names <- tryCatch({ suppressPackageStartupMessages(library(GO.db))
  as.data.table(AnnotationDbi::select(GO.db, go_ids, c("TERM","ONTOLOGY"), "GOID"))[, .(pathway = GOID, term_name = TERM, ontology = ONTOLOGY)]
}, error = function(e) data.table(pathway = character(), term_name = character(), ontology = character()))
kg_names <- tryCatch({ k <- KEGGREST::keggList("pathway")
  data.table(pathway = sub("^path:", "", names(k)), term_name = unname(k), ontology = "KEGG")
}, error = function(e) { message("KEGG REST no disponible: ", conditionMessage(e)); data.table(pathway = character(), term_name = character(), ontology = character()) })
fg <- merge(fg, rbind(go_names, kg_names), by = "pathway", all.x = TRUE)
for (lib in c("curated","GO","KEGG")) {
  x <- fg[library == lib][order(contrast, pval)]; w(x, D, paste0("fgsea_", lib, "_all_contrasts.tsv"))
  book$Genesets[[paste0("fgsea_", lib, if (lib == "curated") "" else "_padj05")]] <-
    if (lib == "curated") x else x[padj < 0.05]
}
# Conjuntos curados: cada gen miembro con su log2FC/padj en los 15 contrastes + anotación + si está en el leading edge
mem <- fread(file.path(R, "23_genesets/curated_sets_members.tsv"))
le  <- fg[library == "curated", .(gene = unlist(strsplit(leadingEdge, ","))), by = .(set = pathway, contrast)]
le  <- le[, .(leading_edge_in = paste(contrast, collapse = ";")), by = .(set, gene)]
cm  <- merge(merge(mem, le, by = c("set","gene"), all.x = TRUE), wide, by = "gene", all.x = TRUE)
cm  <- ann(cm, "Gchi")
w(cm[order(set, gene)], D, "curated_sets_genes_by_contrast.tsv"); book$Genesets$curated_genes <- cm
# Genes de rutas clave (KEGG / GO destacados en los resultados), con todos los contrastes
key <- list(Ribosome_map03010 = "map03010", Carbon_metabolism_map01200 = "map01200",
            Secondary_metabolites_map01110 = "map01110", ER_protein_processing_map04141 = "map04141",
            Proteasome_map03050 = "map03050", Photosynthesis_map00195 = "map00195",
            Chloroplast_GO0009507 = "GO:0009507")
kt <- rbindlist(lapply(names(key), function(k) {
  col <- if (grepl("^GO:", key[[k]])) "GOs" else "KEGG_Pathway"
  gg <- annot$Gchi[grepl(key[[k]], get(col), fixed = TRUE), gene]
  if (!length(gg)) return(NULL); data.table(pathway = k, gene = gg)
}))
w(ann(merge(kt, wide, by = "gene", all.x = TRUE), "Gchi")[order(pathway, gene)], D, "key_pathways_genes_by_contrast.tsv")

# ---------------------------------------------------------------- 05 Kraken2 / Bracken
parse_k2 <- function(f) {
  x <- fread(f, header = FALSE, sep = "\t", quote = "", strip.white = FALSE,
             col.names = c("pct","clade_reads","direct_reads","rank","taxid","name"))
  dep <- (nchar(x$name) - nchar(sub("^ +", "", x$name))) %/% 2 + 1L; x[, name := trimws(name)]
  keep <- x$rank %in% c("U","R","D","P","C","O","F","G")   # core_nt tiene >600 mil filas: linaje solo para rangos usados
  st <- character(64); lin <- character(nrow(x))
  for (i in seq_len(nrow(x))) { st[dep[i]] <- x$name[i]; if (keep[i]) lin[i] <- paste(st[seq_len(dep[i])], collapse = ";") }
  x[, lineage := lin][, sample := sub("\\.k2report$", "", basename(f))][keep]
}
for (frac in c("rrna","mrna")) {
  D <- od(file.path("05_kraken_bracken", frac)); src <- file.path(R, "09_taxonomy", frac)
  k <- rbindlist(lapply(list.files(src, "^Usand[0-9]+\\.k2report$", full.names = TRUE), parse_k2))
  cls <- k[rank %in% c("U","R"), .(reads = sum(clade_reads)), by = .(sample, rank)]
  cls <- dcast(cls, sample ~ rank, value.var = "reads", fill = 0); setnames(cls, c("U","R"), c("unclassified","classified"), skip_absent = TRUE)
  cls[, pct_classified := 100 * classified / (classified + unclassified)]
  w(cls, D, "kraken2_classification_summary.tsv"); book[[paste0("Kraken_", frac)]]$summary <- cls
  for (rk in c("D","P","C","O","F","G")) {
    m <- dcast(k[rank == rk], taxid + name + lineage ~ sample, value.var = "clade_reads", fill = 0)
    w(m, D, sprintf("kraken2_clade_reads_rank%s.tsv", rk))
  }
  # Bracken combinado (formato combine_bracken_outputs.py)
  b <- rbindlist(lapply(list.files(src, "\\.genus\\.bracken$", full.names = TRUE), function(f)
         fread(f, sep = "\t")[, sample := sub("\\..*", "", basename(f))]))
  bn <- dcast(b, name + taxonomy_id + taxonomy_lvl ~ sample, value.var = "new_est_reads", fill = 0, fun.aggregate = sum)
  bf <- dcast(b, name + taxonomy_id + taxonomy_lvl ~ sample, value.var = "fraction_total_reads", fill = 0, fun.aggregate = sum)
  ss <- setdiff(names(bn), c("name","taxonomy_id","taxonomy_lvl"))
  setnames(bn, ss, paste0(ss, ".bracken_num")); setnames(bf, ss, paste0(ss, ".bracken_frac"))
  cb <- merge(bn, bf, by = c("name","taxonomy_id","taxonomy_lvl"))
  cb <- merge(unique(k[rank == "G", .(taxonomy_id = taxid, lineage)], by = "taxonomy_id"), cb, by = "taxonomy_id", all.y = TRUE)
  setcolorder(cb, c("name","taxonomy_id","taxonomy_lvl","lineage", as.vector(rbind(paste0(ss, ".bracken_num"), paste0(ss, ".bracken_frac")))))
  w(cb[order(-rowSums(cb[, paste0(ss, ".bracken_num"), with = FALSE]))], D, "bracken_genus_combined_all_taxa.tsv")
  # Microbiota filtrada (Bacteria/Archaea sin organelos; la que usa R25) y abundancia relativa
  gc <- fread(file.path(R, "25_microbiome", paste0(frac, "_genus_counts.tsv")))
  rel <- copy(gc); sc <- setdiff(names(rel), "genus"); rel[, (sc) := lapply(.SD, function(v) 100 * v / sum(v)), .SDcols = sc]
  w(gc, D, "microbiota_genus_counts_BacteriaArchaea.tsv"); w(rel, D, "microbiota_genus_relabund_pct.tsv")
  w(fread(file.path(R, "25_microbiome", paste0(frac, "_domain_reads.tsv"))), D, "bracken_reads_by_domain.tsv")
  # Diversidad alfa por muestra (como en R25: Shannon sobre la tabla filtrada)
  mm <- as.matrix(gc[, -1]); sh <- apply(mm, 2, function(x) { p <- x[x > 0] / sum(x); -sum(p * log(p)) })
  w(merge(meta, data.table(sample = names(sh), shannon = sh, genera_observed = colSums(mm > 0)), by = "sample"),
    D, "alpha_diversity_per_sample.tsv")
  for (f in c("permanova","betadisper")) file.copy(file.path(R, "25_microbiome", paste0(frac, "_", f, ".txt")), D, overwrite = TRUE)
  an <- rbindlist(lapply(c("Resistant","Sensitive"), function(pt)
    fread(file.path(R, "25_microbiome", sprintf("%s_ancombc2_IvsC_%s.tsv", frac, pt)))[, phenotype := pt]), fill = TRUE)
  w(an, D, "ANCOMBC2_IvsC_by_phenotype_full.tsv")
  sig <- an[diff_treatmentInfected == TRUE, .(phenotype, taxon, lfc_Infected = lfc_treatmentInfected, se = se_treatmentInfected,
            q = q_treatmentInfected, robust = diff_robust_treatmentInfected, passed_ss = passed_ss_treatmentInfected)][order(phenotype, -lfc_Infected)]
  w(sig, D, "ANCOMBC2_IvsC_significant.tsv"); book[[paste0("Kraken_", frac)]]$ANCOMBC2_sig <- sig
  book[[paste0("Kraken_", frac)]]$top_genera_relabund <- rel[order(-rowMeans(rel[, -1]))][1:min(.N, 50)]
}

# ---------------------------------------------------------------- libros Excel (opcional)
if (requireNamespace("openxlsx", quietly = TRUE)) {
  for (bk in names(book)) {
    wb <- openxlsx::createWorkbook()
    for (sh in names(book[[bk]])) { s <- substr(gsub("[^A-Za-z0-9_]", "_", sh), 1, 31)
      openxlsx::addWorksheet(wb, s); openxlsx::writeData(wb, s, book[[bk]][[sh]]); openxlsx::freezePane(wb, s, firstRow = TRUE) }
    openxlsx::saveWorkbook(wb, file.path(T0, paste0(bk, ".xlsx")), overwrite = TRUE)
  }
} else message("openxlsx no instalado: solo TSV.")
# Índice de archivos
idx <- data.table(file = list.files(T0, recursive = TRUE))
idx[, size_kb := round(file.size(file.path(T0, file)) / 1024, 1)]
w(idx, T0, "INDEX.tsv"); print(idx)
