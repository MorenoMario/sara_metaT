# Auditoría del modelo DESeq2 del hospedero (paso 21) y de las tablas exportadas. Solo lee; no modifica resultados.
# Uso: srun -p basic -w n001 -c 2 --mem 16G $HOME/.conda/envs/metaT_micro/bin/Rscript scripts/checks/audit_deseq2.R
suppressPackageStartupMessages({ library(DESeq2); library(data.table) })
proj <- "/home/mmoreno/Usandizaga_metaT"; R <- file.path(proj, "results")
say <- function(...) cat(sprintf(...), "\n")
dds <- readRDS(file.path(R, "21_DE_host/dds_group.rds")); md <- as.data.frame(colData(dds))
cfg <- fread(file.path(proj, "config/samples.tsv"))

say("== 1. Metadatos: colData vs config/samples.tsv")
x <- merge(as.data.table(md)[, .(sample, g1 = as.character(group))], cfg[, .(sample, g2 = group)], by = "sample")
say("muestras: %d ; grupos distintos entre colData y samples.tsv: %d", nrow(x), x[g1 != g2, .N])
say("diseño: %s ; resultsNames: %s", deparse(design(dds)), paste(head(resultsNames(dds), 3), collapse = ","))
print(table(md$group))

say("== 2. Normalización y dispersión")
nf <- normalizationFactors(dds); sf <- exp(colMeans(log(nf)))
lib <- colSums(counts(dds))
say("factor de normalización medio por muestra: rango %.2f–%.2f ; cor(factor, tamaño de librería) = %.2f", min(sf), max(sf), cor(sf, lib))
say("genes: %d ; dispersión mediana %.3f ; genes con dispersión > 1: %d", nrow(dds), median(dispersions(dds), na.rm = TRUE), sum(dispersions(dds) > 1, na.rm = TRUE))
say("ajuste de tendencia de dispersión: %s", attr(dispersionFunction(dds), "fitType"))
say("genes que no convergieron (betaConv FALSE): %d", sum(!mcols(dds)$betaConv, na.rm = TRUE))

say("== 3. Valores atípicos (Cook) y filtrado independiente, por contraste")
cook <- assays(dds)[["cooks"]]; say("genes con algún Cook > 99%% F (p=%d, m-p=%d): %d", ncol(model.matrix(design(dds), md)),
  ncol(dds) - ncol(model.matrix(design(dds), md)), sum(apply(cook, 1, max) > qf(.99, 12, ncol(dds) - 12), na.rm = TRUE))
top_out <- sort(table(colnames(cook)[apply(cook, 1, which.max)][apply(cook, 1, max) > qf(.99, 12, ncol(dds) - 12)]), decreasing = TRUE)
say("muestras que más aportan atípicos: %s", paste(names(top_out)[1:5], top_out[1:5], sep = "=", collapse = ", "))
for (f in list.files(file.path(R, "21_DE_host"), "^[ABC]_.*\\.tsv$", full.names = TRUE)) {
  t <- fread(f, sep = "\t"); nm <- sub("\\.tsv$", "", basename(f))
  say("%-18s probados %d | padj NA %d (pvalue NA %d = Cook/ todo cero) | DEG %d | |ashr|>|MLE| %d",
      nm, nrow(t), sum(is.na(t$padj)), sum(is.na(t$pvalue)), sum(t$padj < 0.05, na.rm = TRUE),
      sum(abs(t$log2FC_shrunk) > abs(t$log2FC) + 1e-6, na.rm = TRUE))
}

say("== 4. Recalcular un contraste desde el objeto guardado (reproducibilidad)")
g <- levels(dds$group); v <- setNames(numeric(length(g)), paste0("group", g)); v["groupF_R_I"] <- 1; v["groupF_R_C"] <- -1
r <- results(dds, contrast = v, alpha = 0.05); t <- fread(file.path(R, "21_DE_host/A_F_R_IvsC.tsv"), sep = "\t")
say("A_F_R_IvsC recalculado: max |dif log2FC| = %.2e ; max |dif padj| = %.2e ; DEG %d vs %d",
    max(abs(r[t$gene, "log2FoldChange"] - t$log2FC)), max(abs(r[t$gene, "padj"] - t$padj), na.rm = TRUE),
    sum(r$padj < 0.05, na.rm = TRUE), sum(t$padj < 0.05, na.rm = TRUE))
say("umbral del filtrado independiente (baseMean) = %.2f", metadata(r)$filterThreshold)

say("== 5. Tablas exportadas = resultados originales")
chk <- function(nm) { a <- fread(file.path(R, "21_DE_host", paste0(nm, ".tsv")), sep = "\t")
  b <- fread(file.path(R, "tables/02_DESeq2_host", paste0(nm, "_DESeq2_results.tsv")), sep = "\t", quote = "")
  b <- b[match(a$gene, b$gene)]
  c(n = nrow(a) == nrow(b), lfc = isTRUE(all.equal(a$log2FC, b$log2FoldChange, tolerance = 1e-9)),
    padj = isTRUE(all.equal(a$padj, b$padj, tolerance = 1e-9)), ashr = isTRUE(all.equal(a$log2FC_shrunk, b$log2FoldChange_ashr, tolerance = 1e-9))) }
ex <- sapply(sub("\\.tsv$", "", list.files(file.path(R, "21_DE_host"), "^[ABC]_.*\\.tsv$")), chk)
say("contrastes con alguna discrepancia en tables/02: %d de %d", sum(!apply(ex, 2, all)), ncol(ex))
if (requireNamespace("openxlsx", quietly = TRUE)) {
  L <- openxlsx::read.xlsx(file.path(R, "tables/06_tablas_legibles/DESeq2_hospedero_LEGIBLE.xlsx"), sheet = "A1 Hembra Res - Inf vs Ctrl", startRow = 7, check.names = FALSE)
  L <- L[match(t$gene, L[[1]]), ]
  say("LEGIBLE A1 vs original: max |dif FDR| = %.2e ; max |dif log2 contraído| = %.2e ; SÍ = %d",
      max(abs(L[[8]] - signif(t$padj, 3)), na.rm = TRUE), max(abs(L[[7]] - round(t$log2FC_shrunk, 3)), na.rm = TRUE), sum(L[[4]] == "SÍ")) }

say("== 6. Muestras atípicas / posibles cambios de etiqueta (vst, 1000 genes más variables)")
vs <- assay(vst(dds, blind = TRUE)); top <- head(order(apply(vs, 1, var), decreasing = TRUE), 1000)
cc <- cor(vs[top, ], method = "pearson")
nn <- sapply(colnames(cc), function(s) { o <- sort(cc[s, setdiff(colnames(cc), s)], decreasing = TRUE); names(o)[1] })
grp <- setNames(as.character(md$group), md$sample)
dd <- data.table(sample = names(nn), group = grp[names(nn)], vecino = nn, grupo_vecino = grp[nn])
dd[, misma_fase := substr(group, 1, 1) == substr(grupo_vecino, 1, 1)]
dd[, mismo_grupo := group == grupo_vecino]
say("vecino más cercano en la misma fase: %d/35 ; en el mismo grupo: %d/35", sum(dd$misma_fase), sum(dd$mismo_grupo))
print(dd[misma_fase == FALSE])
pc <- prcomp(t(vs[top, ])); pcs <- as.data.table(pc$x[, 1:4], keep.rownames = "sample")[, group := grp[sample]]
say("varianza PC1–4: %s %%", paste(round(100 * pc$sdev[1:4]^2 / sum(pc$sdev^2), 1), collapse = ", "))
for (k in 1:4) { a <- summary(aov(pcs[[paste0("PC", k)]] ~ substr(pcs$group, 1, 1) + substr(pcs$group, 3, 3) + substr(pcs$group, 5, 5)))[[1]]
  say("PC%d: R2 fase %.2f | fenotipo %.2f | tratamiento %.2f", k, a[1, 2] / sum(a[, 2]), a[2, 2] / sum(a[, 2]), a[3, 2] / sum(a[, 2])) }
ws <- sapply(md$sample, function(s) mean(cc[s, md$sample[md$group == md$group[md$sample == s] & md$sample != s]]))
say("correlación media con su propio grupo (más baja = posible atípica):"); print(round(sort(ws)[1:6], 3))

say("== 7. ¿Diseño pareado? Réplica i de Control y de Infectado = ¿misma cepa/aislado?")
res_vs <- vs[top, ] - t(apply(vs[top, ], 1, function(z) ave(z, md$group)))   # residuos tras quitar media de grupo
out <- rbindlist(lapply(unique(substr(md$group, 1, 3)), function(pp) {
  C <- md[md$group == paste0(pp, "_C"), ]; I <- md[md$group == paste0(pp, "_I"), ]
  rbindlist(lapply(seq_len(nrow(C)), function(i) rbindlist(lapply(seq_len(nrow(I)), function(j)
    data.table(celda = pp, C = C$sample[i], I = I$sample[j], rep_C = C$bio_replicate[i], rep_I = I$bio_replicate[j],
               misma_rep = C$bio_replicate[i] == I$bio_replicate[j], mismo_origen = C$strain_origin[i] == I$strain_origin[j],
               r = cor(res_vs[, C$sample[i]], res_vs[, I$sample[j]]))))))
}))
say("correlación de residuos C–I: misma réplica %.3f (n=%d) vs distinta %.3f (n=%d); Wilcoxon p = %.3g",
    out[misma_rep == TRUE, mean(r)], out[misma_rep == TRUE, .N], out[misma_rep == FALSE, mean(r)], out[misma_rep == FALSE, .N],
    wilcox.test(r ~ misma_rep, out)$p.value)
print(out[, .(r_misma_rep = round(mean(r[misma_rep]), 3), r_distinta = round(mean(r[!misma_rep]), 3)), by = celda])
fwrite(out, file.path(proj, "results/audit_pairing_residual_cor.tsv"), sep = "\t")

say("== 8. Integridad (TIN/RQN) vs tratamiento")
say("TIN: Control %.1f ± %.1f | Infectado %.1f ± %.1f ; Wilcoxon p = %.3g", mean(md$TIN[md$treatment == "Control"]), sd(md$TIN[md$treatment == "Control"]),
    mean(md$TIN[md$treatment == "Infected"]), sd(md$TIN[md$treatment == "Infected"]), wilcox.test(TIN ~ treatment, md)$p.value)
say("RQN: Control %.1f | Infectado %.1f ; Wilcoxon p = %.3g", mean(md$RQN[md$treatment == "Control"], na.rm = TRUE),
    mean(md$RQN[md$treatment == "Infected"], na.rm = TRUE), wilcox.test(RQN ~ treatment, md)$p.value)
say("cor(PC1, TIN) = %.2f ; cor(PC2, TIN) = %.2f ; cor(PC1, RQN) = %.2f", cor(pcs$PC1, md[pcs$sample, "TIN"]), cor(pcs$PC2, md[pcs$sample, "TIN"]),
    cor(pcs$PC1, md[pcs$sample, "RQN"], use = "complete.obs"))
