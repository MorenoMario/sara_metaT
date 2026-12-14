# 25 · Holobionte: composición microbiana (rRNA SSU) y fracción activa (mRNA no hospedero).
#  - Diversidad alfa (Shannon) ~ fase * fenotipo * tratamiento
#  - Beta: distancia de Aitchison (CLR) + PERMANOVA adonis2 (por términos) + betadisper
#  - Abundancia diferencial por género: ANCOM-BC2, Infectado vs Control dentro de fenotipo (controlando fase)
# Solo se conservan géneros de Bacteria y Archaea, sin cloroplasto ni mitocondria (ver genus_lineage); así
# quedan fuera hospedero, epífito, organelos y demás eucariontes. Conteos por dominio en <frac>_domain_reads.tsv.
suppressPackageStartupMessages({ library(data.table); library(vegan); library(phyloseq) })
proj <- "/home/mmoreno/Usandizaga_metaT"
out  <- file.path(proj, "results/25_microbiome"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
meta <- fread(file.path(proj, "config/samples.tsv"))

# Linaje de cada género desde el k2report (indentación = profundidad). Sirve para quedarse solo con
# Bacteria/Archaea y excluir organelos: en SILVA el cloroplasto está bajo Cyanobacteria (orden "Chloroplast")
# y la mitocondria bajo Alphaproteobacteria (familia "Mitochondria"); con core_nt (taxonomía NCBI) las lecturas
# organelares se asignan al alga. Sin este filtro el plastidio del hospedero se contaría como cianobacteria.
genus_lineage <- function(report) {
  x <- fread(report, header = FALSE, sep = "\t", quote = "", strip.white = FALSE,
             col.names = c("pct","clade","direct","rank","taxid","name"))
  depth <- (nchar(x$name) - nchar(sub("^ +", "", x$name))) %/% 2 + 1L; nm <- trimws(x$name)
  gi <- which(x$rank == "G"); lin <- character(length(gi)); stack <- character(64); k <- 1L
  for (i in seq_len(nrow(x))) {
    stack[depth[i]] <- nm[i]
    if (k <= length(gi) && gi[k] == i) { lin[k] <- paste(stack[seq_len(depth[i])], collapse = ";"); k <- k + 1L }
  }
  data.table(taxid = x$taxid[gi], lineage = lin)
}
read_bracken <- function(dir) {
  f <- list.files(dir, "\\.genus\\.bracken$", full.names = TRUE)
  tab <- rbindlist(lapply(f, function(x) fread(x, sep = "\t")[, .(taxid = taxonomy_id, name, reads = new_est_reads,
                                                                  sample = sub("\\..*", "", basename(x)))]))
  lin <- unique(rbindlist(lapply(sub("\\.genus\\.bracken$", ".k2report", f), genus_lineage)), by = "taxid")
  tab <- merge(tab, lin, by = "taxid", all.x = TRUE)
  tab[, domain := fifelse(grepl("(^|;)Bacteria(;|$)", lineage), "Bacteria",
                  fifelse(grepl("(^|;)Archaea(;|$)", lineage), "Archaea", "other"))]
  tab[, organelle := grepl("(^|;)(Chloroplast|Mitochondria)(;|$)", lineage)]
  dom <- tab[, .(reads = sum(reads)), by = .(sample, class = fifelse(organelle, "organelle", domain))]
  fwrite(dcast(dom, sample ~ class, value.var = "reads", fill = 0), file.path(out, paste0(basename(dir), "_domain_reads.tsv")), sep = "\t")
  tab <- tab[domain %in% c("Bacteria","Archaea") & !organelle]
  # Nombres repetidos con distinto taxid (p.ej. "uncultured" en SILVA): se distinguen por taxid
  tab[, label := if (uniqueN(taxid) > 1) paste0(name, "_", taxid) else name, by = name]
  as.matrix(dcast(tab, label ~ sample, value.var = "reads", fun.aggregate = sum, fill = 0), rownames = "label")
}
for (frac in c("rrna","mrna")) {
  m <- read_bracken(file.path(proj, "results/09_taxonomy", frac))
  m <- m[rowSums(m > 0) >= 3, meta$sample[meta$sample %in% colnames(m)]]
  md <- as.data.frame(meta[match(colnames(m), sample)]); rownames(md) <- md$sample
  fwrite(data.table(genus = rownames(m), m), file.path(out, paste0(frac, "_genus_counts.tsv")), sep = "\t")

  md$shannon <- diversity(t(m), "shannon")
  print(anova(lm(shannon ~ phase * phenotype * treatment, md)))
  clr <- t(apply(m + 0.5, 2, function(x) log(x) - mean(log(x))))
  dist_a <- dist(clr)
  set.seed(1)
  pm <- adonis2(dist_a ~ phase * phenotype * treatment, data = md, by = "terms", permutations = 9999)
  print(pm); capture.output(pm, file = file.path(out, paste0(frac, "_permanova.txt")))
  bd <- betadisper(dist_a, md$group); capture.output(permutest(bd, permutations = 9999),
                                                     file = file.path(out, paste0(frac, "_betadisper.txt")))
  if (requireNamespace("ANCOMBC", quietly = TRUE)) {
    ps <- phyloseq(otu_table(m, taxa_are_rows = TRUE), sample_data(md))
    for (pt in c("Resistant","Sensitive")) {
      a <- ANCOMBC::ancombc2(subset_samples(ps, phenotype == pt), fix_formula = "phase + treatment",
                             p_adj_method = "BH", prv_cut = 0.1, group = NULL)
      fwrite(as.data.table(a$res), file.path(out, sprintf("%s_ancombc2_IvsC_%s.tsv", frac, pt)), sep = "\t")
    }
  }
}
