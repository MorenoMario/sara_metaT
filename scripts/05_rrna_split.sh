#!/bin/bash
#SBATCH --job-name=ribodet
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --array=1-35%4
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.err
# Separa rRNA / no-rRNA ANTES de cuantificar (el genoma de G. chilensis está enmascarado y sin rDNA, por
# eso el rRNA terminaba en las "no mapeadas" e inflaba el denominador del epífito: 7–60 % de esas lecturas).
#  - no-rRNA -> cuantificación hospedero/epífito (paso 07) y microbioma funcional (pasos 09–10)
#  - rRNA    -> perfil taxonómico del holobionte (SSU vs SILVA, paso 09)
set -eo pipefail   # sin -u: los scripts de activación de conda usan variables no definidas
source /home/mmoreno/Usandizaga_metaT/config/config.sh
source $CONDA_BASE/etc/profile.d/conda.sh; conda activate $TOOLS_ENV
S=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $SAMPLES)
T=$PROJ/work/trimmed; O=$PROJ/work/rrna_split; mkdir -p $O
ribodetector_cpu -t 8 -l 150 -e rrna --chunk_size 256 \
  -i $T/${S}_R1.fq.gz $T/${S}_R2.fq.gz \
  -o $O/${S}_nonrRNA_R1.fq.gz $O/${S}_nonrRNA_R2.fq.gz \
  -r $O/${S}_rRNA_R1.fq.gz $O/${S}_rRNA_R2.fq.gz
echo -e "$S\t$(( $(zcat $O/${S}_nonrRNA_R1.fq.gz | wc -l)/4 ))\t$(( $(zcat $O/${S}_rRNA_R1.fq.gz | wc -l)/4 ))" \
  >> $RES/rrna_counts.tsv
