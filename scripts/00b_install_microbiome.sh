#!/bin/bash
#SBATCH --job-name=env_micro
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Entorno TEMPORAL para R25 (microbiota): clon de metaT_R + paquete Bioconductor 'microbiome'
# (requerido por ANCOMBC::ancombc2 con entrada phyloseq). Se deja metaT_R intacto.
# Eliminar al terminar el análisis:  conda env remove -p ~/.conda/envs/metaT_micro
set -eo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
source $CONDA_BASE/etc/profile.d/conda.sh
ENV=$HOME/.conda/envs/metaT_micro
CMD=$(command -v mamba || command -v conda)
[ -d $ENV ] || conda create -y --clone $HOME/.conda/envs/metaT_R -p $ENV
$CMD install -y --freeze-installed -p $ENV -c conda-forge -c bioconda bioconductor-microbiome
$ENV/bin/Rscript -e 'for (p in c("microbiome","ANCOMBC","phyloseq","vegan","data.table")) cat(p, as.character(packageVersion(p)), "\n")'
