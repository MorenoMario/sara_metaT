#!/bin/bash
#SBATCH --job-name=tin
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --array=1-35%4
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.err
# Integridad del ARN a nivel de lecturas (TIN, RSeQC) sobre los BAM del hospedero ya existentes.
# Motivo: RQN de infectadas F y T (3.0–4.3) << controles (4.7–7.4) => degradación confundida con
# tratamiento. TIN mediano por muestra se usa como covariable en el análisis de sensibilidad (paso R/21).
# También cubre las muestras 72 y 73, que no tienen RQN (falló el Fragment Analyzer).
set -eo pipefail   # sin -u: los scripts de activación de conda usan variables no definidas
source /home/mmoreno/Usandizaga_metaT/config/config.sh
source $CONDA_BASE/etc/profile.d/conda.sh; conda activate $TOOLS_ENV
S=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $SAMPLES)
O=$RES/08_tin; mkdir -p $O
BED=$PROJ/references/Gchi/Gchi_genes.bed12
if [[ ! -s $BED ]]; then   # GTF augustus -> BED12 (una vez; carrera inocua entre tareas)
  module load Agat/agat
  agat_convert_sp_gff2bed.pl --gff $GCHI_GTF -o $BED.tmp.$SLURM_ARRAY_TASK_ID && mv -n $BED.tmp.$SLURM_ARRAY_TASK_ID $BED || true
fi
BAM=$(find $SCREEN_HOST -name "${S}_host_mapped_Gchi.sorted.bam" | head -1)
cd $O && tin.py -i $BAM -r $BED -c 10 > ${S}.tin.log
