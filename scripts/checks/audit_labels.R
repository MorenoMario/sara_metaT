# Auditoría de etiquetas: correlación de cada muestra con el centroide de cada grupo (vst, excluyéndose a sí misma),
# y detalle de pareamiento C–I en cada celda fase × fenotipo.
suppressPackageStartupMessages({ library(DESeq2); library(data.table) })
R <- "/home/mmoreno/Usandizaga_metaT/results"
dds <- readRDS(file.path(R, "21_DE_host/dds_group.rds")); md <- as.data.frame(colData(dds)); g <- as.character(md$group)
vs <- assay(vst(dds, blind = TRUE)); top <- head(order(apply(vs, 1, var), decreasing = TRUE), 1000); v <- vs[top, ]
best <- rbindlist(lapply(colnames(v), function(s) {
  r <- sapply(unique(g), function(G) { m <- setdiff(md$sample[g == G], s); cor(v[, s], rowMeans(v[, m, drop = FALSE])) })
  o <- sort(r, decreasing = TRUE)
  data.table(sample = s, grupo = g[md$sample == s], r_propio = round(r[g[md$sample == s]], 3), mejor = names(o)[1], r_mejor = round(o[1], 3),
             segundo = names(o)[2], r_segundo = round(o[2], 3)) }))
best[, coincide := grupo == mejor]
print(best[order(coincide, sample)])
# fase: centroides por fase (sin tratamiento ni fenotipo)
ph <- substr(g, 1, 1)
fase <- rbindlist(lapply(colnames(v), function(s) { r <- sapply(c("F","M","T"), function(P) cor(v[, s], rowMeans(v[, setdiff(md$sample[ph == P], s)])))
  data.table(sample = s, fase = ph[md$sample == s], F = round(r["F"], 3), M = round(r["M"], 3), T = round(r["T"], 3), mejor = names(which.max(r))) }))
cat("\nMuestras cuya fase más parecida no es la declarada:\n"); print(fase[fase != mejor])
res <- v - t(apply(v, 1, function(z) ave(z, g)))
for (pp in c("M_S", "F_S", "F_R", "T_R")) { C <- md$sample[g == paste0(pp, "_C")]; I <- md$sample[g == paste0(pp, "_I")]
  m <- round(cor(res[, C], res[, I]), 2); dimnames(m) <- list(paste0(C, "(r", md[C, "bio_replicate"], ")"), paste0(I, "(r", md[I, "bio_replicate"], ")"))
  cat("\nResiduos C x I,", pp, "\n"); print(m) }
