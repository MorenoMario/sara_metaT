#!/bin/bash
#SBATCH --job-name=get_reads
#SBATCH --partition=basic
#SBATCH --array=1-35%4
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.err
# Obtiene FASTQ pareados por muestra.
#  a) Si existen los FASTQ crudos de IMR en $RAW_FASTQ (S_R1_001.fastq.gz), no hace nada.
#  b) Si no, los regenera desde el BAM del hospedero: bowtie2 -S sin --no-unal guarda TODAS las lecturas
#     (mapeadas + no mapeadas), así que el BAM ordenado contiene la biblioteca completa.
set -euo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
S=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $SAMPLES)
mkdir -p $RAW_FASTQ
R1=$RAW_FASTQ/${S}_R1.fastq.gz; R2=$RAW_FASTQ/${S}_R2.fastq.gz
if ls $RAW_FASTQ/${S}_*R1_001.fastq.gz >/dev/null 2>&1 || [[ -s $R1 ]]; then echo "$S: FASTQ ya presentes"; exit 0; fi

module load SAMTOOLS/samtools.1.20
BAM=$(find $SCREEN_HOST -name "${S}_host_mapped_Gchi.sorted.bam" | head -1)
[[ -s $BAM ]] || { echo "No encuentro BAM hospedero de $S"; exit 1; }
# solo lecturas primarias (excluye secundarias 0x100 y suplementarias 0x800)
samtools collate -@ 8 -u -O -T ${TMPDIR:-$PROJ/work}/${S}_col $BAM \
 | samtools fastq -@ 8 -F 0x900 -1 $R1 -2 $R2 -0 /dev/null -s /dev/null -n -
# control: nº de pares debe ≈ Total_Reads/2 de host_mapped_Gchi_stats.tsv
echo -e "$S\t$(( $(zcat $R1 | wc -l) / 4 ))" >> $LOGS/read_pairs_regenerated.tsv
