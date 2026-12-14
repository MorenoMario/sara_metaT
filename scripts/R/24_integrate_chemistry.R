# 24 · Integración transcriptoma ↔ indicadores de estrés oxidativo (H2O2, fenoles; MS §3).
# Requiere data/chemistry.csv con columnas: tube_id, phase(F/M/T), phenotype, treatment, H2O2_nmol_gFW,
#   phenolics_ugGAE_gFW  y, si los tubos de química y de ARN son los MISMOS talos, una columna sample (UsandNN).
# Dos niveles, según lo que permita el diseño:
#  (a) Nivel de grupo (siempre posible): por cada fase × fenotipo, razón I/C de la química (log10, de medias
#      geométricas, como en el MS) vs NES / log2FC del conjunto curado correspondiente. 6 puntos -> descriptivo.
#  (b) Nivel de muestra (solo si sample está presente): correlación de Spearman entre la puntuación del
#      conjunto (media de vst z-score) y el indicador, más módulos WGCNA vs rasgos.
suppressPackageStartupMessages({ library(data.table); library(DESeq2); library(ggplot2) })
proj <- "/home/mmoreno/Usandizaga_metaT"
out  <- file.path(proj, "results/24_chemistry"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
chem <- fread(file.path(proj, "data/chemistry.csv"))
gs   <- fread(file.path(proj, "results/23_genesets/fgsea_all.tsv"))[library == "curated"]

# (a) nivel de grupo
gm <- chem[, .(H2O2 = mean(log10(H2O2_nmol_gFW), na.rm = TRUE),
               phen = mean(log10(phenolics_ugGAE_gFW), na.rm = TRUE)), by = .(phase, phenotype, treatment)]
rat <- dcast(gm, phase + phenotype ~ treatment, value.var = c("H2O2","phen"))
rat[, `:=`(log10ratio_H2O2 = H2O2_Infected - H2O2_Control, log10ratio_phen = phen_Infected - phen_Control)]
rat[, contrast := sprintf("A_%s_%s_IvsC", phase, substr(phenotype, 1, 1))]
grp <- merge(gs[family == "A", .(contrast, pathway, NES)], rat[, .(contrast, log10ratio_H2O2, log10ratio_phen)], by = "contrast")
fwrite(grp, file.path(out, "group_level_chem_vs_sets.tsv"), sep = "\t")
ggsave(file.path(out, "group_level.pdf"),
  ggplot(melt(grp, measure.vars = c("log10ratio_H2O2","log10ratio_phen")), aes(value, NES, label = contrast)) +
    geom_hline(yintercept = 0, lty = 2) + geom_vline(xintercept = 0, lty = 2) + geom_point() +
    facet_grid(pathway ~ variable, scales = "free_x") + theme_bw() +
    labs(x = "log10 (Infectado / Control) química", y = "NES del conjunto (I vs C)"),
  width = 7, height = 12)

# (b) nivel de muestra
if ("sample" %in% names(chem) && any(!is.na(chem$sample))) {
  dds <- readRDS(file.path(proj, "results/21_DE_host/dds_group.rds")); v <- assay(vst(dds, blind = FALSE))
  z <- t(scale(t(v)))
  mem <- fread(file.path(proj, "results/23_genesets/curated_sets_members.tsv"), sep = "\t")
  score <- mem[gene %in% rownames(z), .(sample = colnames(z), score = colMeans(z[gene, , drop = FALSE])), by = set]
  s <- merge(score, chem[!is.na(sample)], by = "sample")
  cors <- s[, .(rho_H2O2 = cor(score, H2O2_nmol_gFW, method = "spearman"),
                p_H2O2 = cor.test(score, H2O2_nmol_gFW, method = "spearman", exact = FALSE)$p.value,
                rho_phen = cor(score, phenolics_ugGAE_gFW, method = "spearman", use = "complete.obs"),
                p_phen = cor.test(score, phenolics_ugGAE_gFW, method = "spearman", exact = FALSE)$p.value), by = set]
  cors[, `:=`(p_H2O2_holm = p.adjust(p_H2O2, "holm"), p_phen_holm = p.adjust(p_phen, "holm"))]
  fwrite(cors, file.path(out, "sample_level_spearman.tsv"), sep = "\t"); print(cors)
} else message("Química sin correspondencia muestra-a-muestra: solo nivel de grupo.")
