#!/bin/bash
#SBATCH --job-name=k2_holo
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --array=1-35%2
#SBATCH --cpus-per-task=16
#SBATCH --mem=500G
#SBATCH --time=1-00:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.err
# Composición del holobionte en dos fracciones:
#  (a) rRNA (SSU) vs SILVA          -> quién está (incl. eucariontes)   [robusto aunque la librería sea poli-A]
#  (b) mRNA no asignado a Gchi/Ahum -> quién está ACTIVO (Kraken2 core_nt) [solo interpretable si la librería
#      NO fue de selección poli-A; ver PIPELINE.md §Advertencias]
# Memoria: core_nt (hash.k2d 250 GB) se carga en RAM; el diagnóstico (diag_unmapped_corent) llegó a ~470 GB MaxRSS.
# Se usa core_nt y no la base Standard porque Standard no tiene genomas de algas ni de organelos: las lecturas
# del propio hospedero ausentes de la referencia (7–30 % de las no asignadas) se clasificaban mal (p.ej. como cianobacterias).
KRAKEN_MRNA_DB=/home/kraken2-core-nt
set -eo pipefail   # sin -u: los scripts de activación de conda usan variables no definidas
source /home/mmoreno/Usandizaga_metaT/config/config.sh
module load Kraken2/kraken2 Bracken/bracken
S=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $SAMPLES)
I=$PROJ/work/rrna_split; W=$PROJ/work/nonhost; O=$RES/09_taxonomy; mkdir -p $W $O/rrna $O/mrna

# (a) rRNA
kraken2 --db $PROJ/references/kraken2_silva --threads 16 --paired --confidence 0.1 --gzip-compressed \
  --report $O/rrna/${S}.k2report --output /dev/null $I/${S}_rRNA_R1.fq.gz $I/${S}_rRNA_R2.fq.gz
bracken -d $PROJ/references/kraken2_silva -i $O/rrna/${S}.k2report -o $O/rrna/${S}.genus.bracken -r 150 -l G -t 10

# (b) mRNA no hospedero / no epífito: lecturas que Salmon no asignó ('u'); se excluyen las 'd' (señuelo = genoma Gchi)
awk '$2=="u"{print $1}' $RES/07_salmon/$S/aux_info/unmapped_names.txt | sed 's/\/[12]$//' | sort -u > $W/${S}.ids
source $CONDA_BASE/etc/profile.d/conda.sh; conda activate $TOOLS_ENV
for r in 1 2; do seqkit grep -j 8 -f $W/${S}.ids $I/${S}_nonrRNA_R$r.fq.gz -o $W/${S}_nonhost_R$r.fq.gz; done
conda deactivate
kraken2 --db $KRAKEN_MRNA_DB --threads 16 --paired --confidence 0.1 --gzip-compressed \
  --report $O/mrna/${S}.k2report --output /dev/null $W/${S}_nonhost_R1.fq.gz $W/${S}_nonhost_R2.fq.gz
bracken -d $KRAKEN_MRNA_DB -i $O/mrna/${S}.k2report -o $O/mrna/${S}.genus.bracken -r 150 -l G -t 10
