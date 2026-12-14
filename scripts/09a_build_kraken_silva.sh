#!/bin/bash
#SBATCH --job-name=k2_silva
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Base Kraken2 de SILVA SSU (138.x) para clasificar las lecturas de rRNA (composición del holobionte:
# bacterias, arqueas, eucariontes incl. diatomeas, hongos, otras algas). Se construye una vez en el proyecto.
set -euo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
module load Kraken2/kraken2
# n001 no tiene wget (falla 46559): usar reemplazo basado en curl
export PATH=$PROJ/tools/bin:$PATH; command -v curl >/dev/null || { echo 'sin curl' >&2; exit 1; }
DB=$PROJ/references/kraken2_silva; rm -rf $DB; mkdir -p $DB
kraken2-build --db $DB --special silva --threads 8
module load Bracken/bracken
bracken-build -d $DB -t 8 -k 35 -l 150
