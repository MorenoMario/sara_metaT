#!/bin/bash
# Encadena el pipeline con dependencias de Slurm. Ejecutar desde el nodo de login: bash scripts/run_pipeline.sh
# (solo hace sbatch; todo el cómputo corre en Slurm). Revisar capacidad antes: sinfo / squeue.
# Pasos 10 (co-ensamblaje microbiano) y 24 (química) se lanzan a mano cuando se cumplan sus condiciones.
set -euo pipefail
cd /home/mmoreno/Usandizaga_metaT
sinfo -N -o "%N %P %C %e %T"; echo
sub() { sbatch --parsable "$@"; }

ENV=$(sub scripts/00_setup_envs.sh)
UNP=$(sub scripts/02_unpack_screens.sh)
K2S=$(sub scripts/09a_build_kraken_silva.sh)
IDX=$(sub scripts/06_salmon_index.sh)
ANN=$(sub --dependency=afterok:$ENV scripts/11_annotate_hosts.sh)
GET=$(sub --dependency=afterok:$UNP scripts/03_get_reads.sh)
QC=$(sub  --dependency=afterok:$GET scripts/04_qc_trim.sh)
sub --dependency=afterok:$QC --job-name=multiqc --partition=basic -c 2 --mem=4G \
    -o logs/multiqc.%j.out --wrap "module load MultiQC/v1.33; multiqc -f -o results/04_qc results/04_qc" >/dev/null
RRN=$(sub --dependency=afterok:$QC:$ENV scripts/05_rrna_split.sh)
TIN=$(sub --dependency=afterok:$UNP:$ENV scripts/08_rna_integrity_tin.sh)
SQ=$(sub  --dependency=afterok:$RRN:$IDX scripts/07_salmon_quant.sh)
TAX=$(sub --dependency=afterok:$SQ:$K2S scripts/09_holobiont_taxonomy.sh)
R20=$(sub --dependency=afterok:$SQ -J R20 scripts/12_run_R.sh scripts/R/20_import_counts.R)
R21=$(sub --dependency=afterok:$R20:$TIN -J R21 scripts/12_run_R.sh scripts/R/21_DE_host.R)
R22=$(sub --dependency=afterok:$R20 -J R22 scripts/12_run_R.sh scripts/R/22_epiphyte.R)
R23=$(sub --dependency=afterok:$R21:$ANN -J R23 scripts/12_run_R.sh scripts/R/23_genesets.R)
R25=$(sub --dependency=afterok:$TAX -J R25 scripts/12_run_R.sh scripts/R/25_microbiome.R)
echo "Enviados. squeue -u $USER"
