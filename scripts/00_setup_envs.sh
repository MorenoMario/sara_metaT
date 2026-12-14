#!/bin/bash
#SBATCH --job-name=setup_envs
#SBATCH --partition=basic
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Crea SOLO lo que falta en el clúster (revisado con `conda env list` y `module avail`):
#   metaT_tools: ribodetector (rRNA), rseqc (TIN / degradación)
#   metaT_R:     R 4.5 + tximport, DESeq2, ashr, apeglm, fgsea, sva, RUVSeq, limma, edgeR,
#                vegan, phyloseq, ANCOMBC, emmeans, car, ComplexHeatmap, WGCNA
# Ya existentes y reutilizados: salmon 1.10.3 (env funannotate), Fastp, FastQC, MultiQC, SortMeRNA,
# Kraken2/Bracken, MEGAHIT, Prodigal, TransDecoder, eggNOG-mapper 2.1.15, dbCAN 5.2.9, InterProScan, SAMTOOLS.
set -eo pipefail   # sin -u: los scripts de activación de conda usan variables no definidas
module load Miniconda/py312_24.3.0-0
source /opt/miniconda/miniconda-py312_24.3.0-0/etc/profile.d/conda.sh
CMD=$(command -v mamba || command -v conda)

$CMD create -y -p $HOME/.conda/envs/metaT_tools -c conda-forge -c bioconda \
  ribodetector=0.3.1 rseqc=5.0.4 samtools=1.21 seqkit

$CMD create -y -p $HOME/.conda/envs/metaT_R -c conda-forge -c bioconda \
  r-base=4.5 bioconductor-tximport bioconductor-deseq2 bioconductor-apeglm r-ashr \
  bioconductor-fgsea bioconductor-sva bioconductor-ruvseq bioconductor-limma bioconductor-edger \
  bioconductor-phyloseq bioconductor-ancombc bioconductor-microbiome bioconductor-complexheatmap \
  r-vegan r-emmeans r-car r-wgcna r-tidyverse r-data.table r-pheatmap r-ggrepel r-patchwork r-upsetr

$HOME/.conda/envs/metaT_R/bin/Rscript -e 'for(p in c("tximport","DESeq2","ashr","fgsea","vegan","emmeans","WGCNA","ANCOMBC")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
