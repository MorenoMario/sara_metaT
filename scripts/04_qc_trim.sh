#!/bin/bash
#SBATCH --job-name=fastp
#SBATCH --partition=basic
#SBATCH --array=1-35%4
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.err
# Recorte de adaptadores y calidad (fastp) + FastQC. MultiQC se corre al final del array:
#   sbatch --dependency=afterok:<JOBID> --wrap "module load MultiQC/v1.33; multiqc -o results/04_qc results/04_qc"
set -euo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
module load Fastp/fastp FastQC/fastqc-0.12.1
S=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $SAMPLES)
I1=$(ls $RAW_FASTQ/${S}_*R1*.fastq.gz | head -1); I2=${I1/R1/R2}
O=$RES/04_qc; mkdir -p $O $PROJ/work/trimmed
fastp -i $I1 -I $I2 \
  -o $PROJ/work/trimmed/${S}_R1.fq.gz -O $PROJ/work/trimmed/${S}_R2.fq.gz \
  --detect_adapter_for_pe --trim_poly_g --cut_right --cut_right_mean_quality 20 \
  --length_required 50 --thread 8 \
  --json $O/${S}.fastp.json --html $O/${S}.fastp.html
fastqc -t 4 -o $O $PROJ/work/trimmed/${S}_R1.fq.gz $PROJ/work/trimmed/${S}_R2.fq.gz
