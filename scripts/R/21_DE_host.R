# 21 · Expresión diferencial del HOSPEDERO (G. chilensis), alineada con el MS (§2.7 / §3).
# Modelo de medias por celda: ~ 0 + group (12 grupos = fase × fenotipo × tratamiento), igual que la química.
# Familias de contrastes (idénticas a las del MS para H2O2 y fenoles):
#   A) Infectado vs Control dentro de cada fase × fenotipo          (6)
#   B) Sensible vs Resistente dentro de cada fase × tratamiento      (6)
#   C) Interacción (I−C)_S − (I−C)_R dentro de cada fase             (3)  <- "¿difiere la respuesta R vs S?"
# + LRT global: genes con cualquier efecto de tratamiento (tratamiento y todas sus interacciones).
# Corrección: BH (FDR) por contraste a nivel de gen (Holm se reserva para las pruebas de conjuntos, ver 23).
# Sensibilidad: mismo análisis con TIN mediano (paso 08) como covariable -> ¿sobreviven los DEGs a la
# degradación diferencial del ARN de las infectadas?
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(ggplot2) })
proj <- "/home/mmoreno/Usandizaga_metaT"
out  <- file.path(proj, "results/21_DE_host"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- readRDS(file.path(proj, "results/20_counts/txi_dual.rds")); meta <- as.data.frame(d$meta)
rownames(meta) <- meta$sample

# Covariable de integridad (TIN mediano por muestra)
tin_f <- list.files(file.path(proj, "results/08_tin"), "\\.summary\\.txt$", full.names = TRUE)
if (length(tin_f)) {
  tin <- rbindlist(lapply(tin_f, fread))
  tin[, sample := sub("_host_mapped_Gchi.sorted.bam", "", Bam_file)]
  meta$TIN <- tin$`TIN(median)`[match(meta$sample, tin$sample)]
}

fit_dds <- function(design, meta) {
  dds <- DESeqDataSetFromTximport(d$txi_host, colData = meta, design = design)
  keep <- rowSums(counts(dds) >= 10) >= 3      # >= 10 lecturas en >= 3 muestras (n mínimo por grupo)
  DESeq(dds[keep, ], parallel = FALSE)
}
dds <- fit_dds(~ 0 + group, meta)
saveRDS(dds, file.path(out, "dds_group.rds"))

# --- QC global: PCA (vst), ¿se separan por fase/ploidía, tratamiento, RQN/TIN, origen de la cepa? ---
vsd <- vst(dds, blind = TRUE)
pc  <- plotPCA(vsd, intgroup = c("phase","phenotype","treatment"), returnData = TRUE, ntop = 1000)
pc  <- pc[, !duplicated(names(pc))]                       # plotPCA (DESeq2 1.50) repite columnas de intgroup
pc  <- cbind(pc, meta[pc$name, setdiff(c("RQN","strain_origin","TIN"), names(pc)), drop = FALSE])
fwrite(pc, file.path(out, "pca_vst.tsv"), sep = "\t")
p <- ggplot(pc, aes(PC1, PC2, colour = treatment, shape = phase)) + geom_point(size = 3) +
  facet_wrap(~ phenotype) + theme_bw() +
  labs(x = sprintf("PC1 (%.0f%%)", 100*attr(pc,"percentVar")[1]), y = sprintf("PC2 (%.0f%%)", 100*attr(pc,"percentVar")[2]))
ggsave(file.path(out, "pca_vst.pdf"), p, width = 8, height = 4)

# --- Contrastes ---
g <- levels(dds$group)          # p.ej. "F_R_C" ...
vec <- function(plus, minus) { v <- setNames(numeric(length(g)), paste0("group", g))
  v[paste0("group", plus)] <- 1/length(plus); v[paste0("group", minus)] <- v[paste0("group", minus)] - 1/length(minus); v }
C <- list()
for (ph in c("F","M","T")) for (pt in c("R","S"))
  C[[sprintf("A_%s_%s_IvsC", ph, pt)]] <- vec(sprintf("%s_%s_I", ph, pt), sprintf("%s_%s_C", ph, pt))
for (ph in c("F","M","T")) for (tr in c("C","I"))
  C[[sprintf("B_%s_%s_SvsR", ph, tr)]] <- vec(sprintf("%s_S_%s", ph, tr), sprintf("%s_R_%s", ph, tr))
for (ph in c("F","M","T")) {
  v <- vec(sprintf("%s_S_I", ph), sprintf("%s_S_C", ph)) - vec(sprintf("%s_R_I", ph), sprintf("%s_R_C", ph))
  C[[sprintf("C_%s_interaction", ph)]] <- v
}

shrink_type <- if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"
summ <- list()
for (nm in names(C)) {
  r  <- results(dds, contrast = C[[nm]], alpha = 0.05)
  rs <- lfcShrink(dds, contrast = C[[nm]], res = r, type = shrink_type, quiet = TRUE)
  tab <- data.table(gene = rownames(r), baseMean = r$baseMean, log2FC = r$log2FoldChange,
                    log2FC_shrunk = rs$log2FoldChange, lfcSE = r$lfcSE, stat = r$stat,
                    pvalue = r$pvalue, padj = r$padj)[order(pvalue)]
  fwrite(tab, file.path(out, paste0(nm, ".tsv")), sep = "\t")
  summ[[nm]] <- data.table(contrast = nm,
    up   = tab[padj < 0.05 & log2FC_shrunk >  1, .N],
    down = tab[padj < 0.05 & log2FC_shrunk < -1, .N],
    any_fdr05 = tab[padj < 0.05, .N])
}
summ <- rbindlist(summ); fwrite(summ, file.path(out, "DEG_summary.tsv"), sep = "\t"); print(summ)

# --- LRT: ¿qué genes responden al tratamiento en algún grupo? ---
dds_lrt <- DESeqDataSetFromTximport(d$txi_host, colData = meta, design = ~ phase * phenotype * treatment)
dds_lrt <- dds_lrt[rownames(dds), ]
dds_lrt <- DESeq(dds_lrt, test = "LRT", reduced = ~ phase * phenotype)
lrt <- results(dds_lrt); fwrite(data.table(gene = rownames(lrt), as.data.frame(lrt))[order(pvalue)],
                                file.path(out, "LRT_any_treatment_effect.tsv"), sep = "\t")
# LRT de la triple interacción (análogo al F de 3 vías del MS)
dds_3w <- DESeq(dds_lrt, test = "LRT", reduced = ~ (phase + phenotype + treatment)^2)
r3 <- results(dds_3w); fwrite(data.table(gene = rownames(r3), as.data.frame(r3))[order(pvalue)],
                              file.path(out, "LRT_3way_interaction.tsv"), sep = "\t")

# --- Sensibilidad a la integridad del ARN ---
if (!is.null(meta$TIN) && all(!is.na(meta$TIN))) {
  meta$TIN_z <- as.numeric(scale(meta$TIN))
  dds_t <- fit_dds(~ 0 + group + TIN_z, meta)
  sens <- rbindlist(lapply(grep("^A_", names(C), value = TRUE), function(nm) {
    v <- c(C[[nm]], TIN_z = 0)
    r <- results(dds_t, contrast = v, alpha = 0.05)
    base <- fread(file.path(out, paste0(nm, ".tsv")), sep = "\t")
    data.table(contrast = nm, DEG_base = base[padj < 0.05, .N], DEG_TIN = sum(r$padj < 0.05, na.rm = TRUE),
               overlap = length(intersect(base[padj < 0.05, gene], rownames(r)[which(r$padj < 0.05)])),
               cor_log2FC = cor(base$log2FC, r[base$gene, "log2FoldChange"], use = "complete.obs"))
  }))
  fwrite(sens, file.path(out, "sensitivity_TIN.tsv"), sep = "\t"); print(sens)
} else message("Sin TIN completo: correr paso 08 para el análisis de sensibilidad.")
