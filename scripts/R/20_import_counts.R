# 20 · Importa Salmon (tximport), separa hospedero / epífito y calcula carga del epífito.
# Uso (vía Slurm): sbatch scripts/12_run_R.sh scripts/R/20_import_counts.R
suppressPackageStartupMessages({ library(tximport); library(data.table) })
proj <- "/home/mmoreno/Usandizaga_metaT"
out  <- file.path(proj, "results/20_counts"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

meta <- fread(file.path(proj, "config/samples.tsv"))
meta[, `:=`(phase = factor(phase, c("F","M","T")),
            phenotype = factor(phenotype, c("Resistant","Sensitive")),
            treatment = factor(treatment, c("Control","Infected")))]
meta[, group := factor(paste(phase, substr(phenotype,1,1), substr(treatment,1,1), sep = "_"))]

files <- file.path(proj, "results/07_salmon", meta$sample, "quant.sf"); names(files) <- meta$sample
stopifnot(all(file.exists(files)))
t2g <- fread(file.path(proj, "references/salmon_dual/tx2gene.tsv"), header = FALSE, sep = "\t",
             col.names = c("tx","gene","organism"))
txi <- tximport(files, type = "salmon", tx2gene = t2g[, .(tx, gene)], countsFromAbundance = "no")

org <- sub("\\|.*", "", rownames(txi$counts))          # Gchi / Ahum / Org (organelos, se reportan aparte)
fwrite(data.table(sample = colnames(txi$counts), organelle_reads = colSums(txi$counts[org == "Org", , drop = FALSE])),
       file.path(out, "organelle_reads.tsv"), sep = "\t")
sub_txi <- function(o) lapply(txi[c("abundance","counts","length")], function(m) m[org == o, , drop = FALSE]) |>
  c(list(countsFromAbundance = "no"))
txi_host <- sub_txi("Gchi"); txi_epi <- sub_txi("Ahum")
saveRDS(list(meta = meta, txi_host = txi_host, txi_epi = txi_epi), file.path(out, "txi_dual.rds"))

# Resumen de asignación por organismo (sobre lecturas no-rRNA)
mapinfo <- rbindlist(lapply(meta$sample, function(s) {
  j <- jsonlite::fromJSON(file.path(proj, "results/07_salmon", s, "aux_info/meta_info.json"))
  data.table(sample = s, processed = j$num_processed, mapped = j$num_mapped,
             decoy = j$num_decoy_fragments)
}))
mapinfo[, `:=`(host_reads = colSums(txi_host$counts)[sample], epi_reads = colSums(txi_epi$counts)[sample])]
mapinfo[, `:=`(pct_host = 100*host_reads/processed, pct_epi = 100*epi_reads/processed,
               pct_unassigned = 100*(processed - mapped - decoy)/processed)]
mapinfo <- merge(meta, mapinfo, by = "sample")
fwrite(mapinfo, file.path(out, "organism_assignment_summary.tsv"), sep = "\t")

# Genes Ahum detectados en CONTROLES = ruido de mapeo cruzado / contaminación del transcriptoma de A. humile.
ctrl <- meta[treatment == "Control", sample]; inf <- meta[treatment == "Infected", sample]
cpm_epi <- t(t(txi_epi$counts) / pmax(colSums(txi_host$counts) + colSums(txi_epi$counts), 1)) * 1e6
bg <- data.table(gene = rownames(cpm_epi),
                 max_cpm_control  = apply(cpm_epi[, ctrl, drop = FALSE], 1, max),
                 mean_cpm_infected = rowMeans(cpm_epi[, inf, drop = FALSE]))
bg[, epi_specific := max_cpm_control < 0.5 & mean_cpm_infected >= 1 ]   # umbrales a revisar con los datos
fwrite(bg, file.path(out, "Ahum_gene_background.tsv"), sep = "\t")
cat("Genes Ahum específicos (no detectados en controles):", sum(bg$epi_specific), "de", nrow(bg), "\n")
