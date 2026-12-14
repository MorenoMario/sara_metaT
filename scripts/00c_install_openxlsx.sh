#!/bin/bash
#SBATCH --job-name=env_xlsx
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Agrega openxlsx al entorno TEMPORAL metaT_micro (para los libros Excel de R30). metaT_R queda intacto.
set -eo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
source $CONDA_BASE/etc/profile.d/conda.sh
ENV=$HOME/.conda/envs/metaT_micro
CMD=$(command -v mamba || command -v conda)
$CMD install -y --freeze-installed -p $ENV -c conda-forge r-openxlsx
$ENV/bin/Rscript -e 'cat("openxlsx", as.character(packageVersion("openxlsx")), "\n")'
