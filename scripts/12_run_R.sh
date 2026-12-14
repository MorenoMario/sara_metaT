#!/bin/bash
#SBATCH --job-name=Rstep
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Ejecuta un script R del pipeline en Slurm:  sbatch -J R21 scripts/12_run_R.sh scripts/R/21_DE_host.R
set -euo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
cd $PROJ
$RSCRIPT --vanilla "$1"
$RSCRIPT -e 'sessionInfo()' > $LOGS/sessionInfo_$(basename "$1" .R).txt
