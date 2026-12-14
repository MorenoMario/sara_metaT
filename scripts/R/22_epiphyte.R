# 22 · Epífito (A. humile) en muestras infectadas.
#  (1) Carga de infección = lecturas mRNA asignadas a genes Ahum específicos / (Gchi + Ahum).
#      Valida el fenotipo con datos moleculares: ¿las cepas "resistentes" llevan menos epífito activo?
#      Modelo: GLM cuasibinomial  carga ~ fase * fenotipo  + contrastes emmeans S vs R por fase (Holm).
#  (2) Expresión del epífito sobre hospederos R vs S, por fase (DESeq2, solo infectadas, n = 3 por celda).
#      Atención a CAZymes de degradación de agar (GH16, GH50, GH86, GH117, sulfatasas) y proteínas secretadas.
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(emmeans); library(ggplot2) })
proj <- "/home/mmoreno/Usandizaga_metaT"
out  <- file.path(proj, "results/22_epiphyte"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
d  <- readRDS(file.path(proj, "results/20_counts/txi_dual.rds")); meta <- as.data.frame(d$meta)
bg <- fread(file.path(proj, "results/20_counts/Ahum_gene_background.tsv"), sep = "\t")
spec <- bg[epi_specific == TRUE, gene]

# (1) carga
host <- colSums(d$txi_host$counts); epi <- colSums(d$txi_epi$counts[spec, , drop = FALSE])
meta$epi_reads <- round(epi[meta$sample]); meta$host_reads <- round(host[meta$sample])
meta$load <- meta$epi_reads / (meta$epi_reads + meta$host_reads)
fwrite(meta, file.path(out, "epiphyte_load.tsv"), sep = "\t")
inf <- subset(meta, treatment == "Infected"); inf$phase <- droplevels(inf$phase)
m <- glm(cbind(epi_reads, host_reads) ~ phase * phenotype, family = quasibinomial, data = inf)
print(car::Anova(m, type = 3, test = "F"))
em <- emmeans(m, ~ phenotype | phase, type = "response")
ct <- summary(contrast(em, "revpairwise"), adjust = "holm", infer = TRUE)   # Sensible / Resistente (odds ratio)
ct$p.value_holm_across_phases <- p.adjust(ct$p.value, "holm")   # con by = phase, adjust= no corrige entre fases
fwrite(as.data.table(ct), file.path(out, "load_S_vs_R_by_phase.tsv"), sep = "\t"); print(ct)
ggsave(file.path(out, "epiphyte_load.pdf"),
  ggplot(meta, aes(phase, 100*load, colour = phenotype, shape = treatment)) +
    geom_point(position = position_dodge(0.6), size = 2.5) + scale_y_log10() + theme_bw() +
    labs(y = "% mRNA A. humile (genes específicos)"), width = 6, height = 4)

# (2) expresión del epífito: solo infectadas y genes específicos
txi <- lapply(d$txi_epi[c("abundance","counts","length")], function(x) x[spec, inf$sample])
txi$countsFromAbundance <- "no"
inf$cell <- factor(paste(inf$phase, substr(inf$phenotype,1,1), sep = "_"))
dds <- DESeqDataSetFromTximport(txi, colData = inf, design = ~ 0 + cell)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
dds <- DESeq(dds)
for (ph in levels(inf$phase)) {
  r <- results(dds, contrast = list(paste0("cell", ph, "_S"), paste0("cell", ph, "_R")), alpha = 0.05)
  fwrite(data.table(gene = rownames(r), as.data.frame(r))[order(pvalue)],
         file.path(out, sprintf("Ahum_%s_onS_vs_onR.tsv", ph)), sep = "\t")
}
saveRDS(dds, file.path(out, "dds_epiphyte.rds"))
