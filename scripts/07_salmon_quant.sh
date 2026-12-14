#!/bin/bash
#SBATCH --job-name=salmon_q
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --array=1-35%3
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.err
# Cuantificación dual hospedero + epífito sobre lecturas no-rRNA. También guarda los nombres de lecturas
# no asignadas (para el microbioma, paso 09).
set -euo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
S=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $SAMPLES)
I=$PROJ/work/rrna_split; O=$RES/07_salmon/$S; mkdir -p $O
$SALMON quant -i $PROJ/references/salmon_dual/index -l A \
  -1 $I/${S}_nonrRNA_R1.fq.gz -2 $I/${S}_nonrRNA_R2.fq.gz \
  --validateMappings --seqBias --gcBias --numGibbsSamples 30 \
  --writeUnmappedNames -p 8 -o $O
