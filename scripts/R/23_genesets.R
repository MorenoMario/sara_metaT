# 23 · Conjuntos de genes ligados a las hipótesis del MS + enriquecimiento GO/KEGG.
# Conjuntos curados por dominios Pfam (InterProScan, paso 11), pensados para leerse junto a la química:
#   ROS_production   -> H2O2 (estallido oxidativo; Weinberger & Friedlander 2000; Küpper et al. 2002)
#   ROS_scavenging   -> balance de H2O2 y consumo de antioxidantes
#   Oxylipin_lipid   -> LOX/fosfolipasas inducidas por epífitos en G. chilensis (Weinberger et al. 2011);
#                       peroxidación lipídica
#   Phenolic_biosyn  -> fenoles solubles (Folin–Ciocalteu)
#   Halogenation     -> haloperoxidasas dependientes de vanadio (consumen H2O2; típicas de algas rojas)
#   Immune_recept / Stress_chaperones -> reconocimiento, estrés general   (Cell_wall_CAZy: no implementado)
# Prueba: fgsea sobre el estadístico de Wald de cada contraste del paso 21; Holm dentro de cada familia de
# contrastes (mismo criterio que la química), y BH para GO/KEGG.
suppressPackageStartupMessages({ library(data.table); library(fgsea) })
proj <- "/home/mmoreno/Usandizaga_metaT"
de   <- file.path(proj, "results/21_DE_host"); out <- file.path(proj, "results/23_genesets")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

pf <- fread(file.path(proj, "results/11_annotation/Gchi.pfam.tsv"), header = FALSE, sep = "\t", fill = TRUE)
pf <- unique(pf[, .(prot = V1, pfam = V5, pfname = V6)])
pf[, gene := paste0("Gchi|", sub("\\.t[0-9]+$", "", prot))]

curated <- list(
  ROS_production    = c("PF08022","PF08030","PF01794"),          # NADPH oxidasa (Rboh/NOX): FAD/NAD binding, Ferric_reduct
  ROS_scavenging    = c("PF00080","PF00081","PF02777","PF00199","PF00141","PF00255",
                        "PF00578","PF08534","PF10417","PF00085","PF00462","PF02798","PF00043","PF13417"),
  Oxylipin_lipid    = c("PF00305","PF01477","PF01734","PF00614","PF00388","PF00387"),   # LOX, PLAT, patatina/PLA, PLD, PLC
  Phenolic_biosyn   = c("PF00793","PF01474","PF01202","PF00221","PF00195","PF02797","PF00891"), # DAHPS, SK, PAL/HAL, PKS III, O-MT
  Halogenation      = c("PF01569"),                                # PAP2 (incluye vHPO; revisar manualmente)
  Immune_recept     = c("PF00931","PF00560","PF13855","PF00069"),  # NB-ARC, LRR, quinasas
  Stress_chaperones = c("PF00012","PF00183","PF00011"),            # HSP70/90/20
  Alt_oxidase       = c("PF01786")
)
sets <- lapply(curated, function(ids) unique(pf[pfam %in% ids, gene]))
sets <- sets[lengths(sets) >= 3]
fwrite(rbindlist(lapply(names(sets), function(s) data.table(set = s, gene = sets[[s]]))),
       file.path(out, "curated_sets_members.tsv"), sep = "\t")

# GO / KEGG desde eggNOG
eg <- fread(cmd = paste("grep -v '^##'", file.path(proj, "results/11_annotation/Gchi.emapper.annotations")),
            sep = "\t", quote = "")
setnames(eg, 1, "query"); eg[, gene := paste0("Gchi|", sub("\\.t[0-9]+$", "", query))]
explode <- function(col) eg[get(col) != "-", .(term = unlist(strsplit(get(col), ","))), by = gene]
go   <- explode("GOs");  go   <- split(go$gene, go$term);   go   <- go[lengths(go) %between% c(10, 500)]
kegg <- explode("KEGG_Pathway"); kegg <- kegg[grepl("^map", term)]
kegg <- split(kegg$gene, kegg$term); kegg <- kegg[lengths(kegg) %between% c(5, 500)]

res <- list()
for (f in list.files(de, "^[ABC]_.*\\.tsv$", full.names = TRUE)) {
  nm <- sub("\\.tsv$", "", basename(f)); t <- fread(f, sep = "\t")[!is.na(stat)]
  st <- setNames(t$stat, t$gene)
  for (lib in c("curated","GO","KEGG")) {
    S <- switch(lib, curated = sets, GO = go, KEGG = kegg)
    r <- as.data.table(fgseaMultilevel(S, st, minSize = 3, maxSize = 500, eps = 0))
    r[, `:=`(contrast = nm, family = substr(nm, 1, 1), library = lib)]
    res[[paste(nm, lib)]] <- r
  }
}
res <- rbindlist(res, fill = TRUE)
res[library == "curated", p_holm := p.adjust(pval, "holm"), by = .(family, pathway)]  # 6 (A/B) o 3 (C) contrastes
res[, leadingEdge := vapply(leadingEdge, paste, "", collapse = ",")]
fwrite(res, file.path(out, "fgsea_all.tsv"), sep = "\t")
print(res[library == "curated", .(contrast, pathway, NES = round(NES, 2), pval = signif(pval, 2), p_holm = signif(p_holm, 2))])
