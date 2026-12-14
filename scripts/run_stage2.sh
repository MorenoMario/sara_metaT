#!/bin/bash
# Etapa 2 en un solo nodo (n001), máx ~32 CPUs simultáneas. Sin organelos (decisión del usuario 2026-12-12).
# A: 05 (24c) + 06 (8c) | B: 07 (24c) + 08 (8c) | C: 09a→09 (16c) + 11 (12c) + R en serie (4c)
set -euo pipefail
cd /home/mmoreno/Usandizaga_metaT
sub() { sbatch --parsable "$@"; }
RRN=$(sub scripts/05_rrna_split.sh)
IDX=$(sub scripts/06_salmon_index.sh)
SQ=$(sub  --dependency=afterok:$RRN:$IDX scripts/07_salmon_quant.sh)
TIN=$(sub --dependency=afterany:$RRN scripts/08_rna_integrity_tin.sh)
K2S=$(sub --dependency=afterany:$SQ:$TIN scripts/09a_build_kraken_silva.sh)
TAX=$(sub --dependency=afterok:$K2S:$SQ scripts/09_holobiont_taxonomy.sh)
ANN=$(sub --dependency=afterany:$SQ:$TIN scripts/11_annotate_hosts.sh)
R20=$(sub --dependency=afterok:$SQ:$TIN -J R20 scripts/12_run_R.sh scripts/R/20_import_counts.R)
R21=$(sub --dependency=afterok:$R20 -J R21 scripts/12_run_R.sh scripts/R/21_DE_host.R)
R22=$(sub --dependency=afterok:$R20 -J R22 scripts/12_run_R.sh scripts/R/22_epiphyte.R)
R23=$(sub --dependency=afterok:$R21:$ANN -J R23 scripts/12_run_R.sh scripts/R/23_genesets.R)
# R25 y R30 usan el entorno temporal metaT_micro (metaT_R + microbiome; scripts/00b_install_microbiome.sh)
MICRO=--export=ALL,RSCRIPT=$HOME/.conda/envs/metaT_micro/bin/Rscript
R25=$(sub --dependency=afterok:$TAX $MICRO -J R25 scripts/12_run_R.sh scripts/R/25_microbiome.R)
R30=$(sub --dependency=afterok:$R22:$R23:$R25 $MICRO -J R30 scripts/12_run_R.sh scripts/R/30_export_tables.R)
echo "stage2 $(date -Is) RRN=$RRN IDX=$IDX SQ=$SQ TIN=$TIN K2S=$K2S TAX=$TAX ANN=$ANN R20=$R20 R21=$R21 R22=$R22 R23=$R23 R25=$R25 R30=$R30" | tee -a logs/stage2_jobids.txt
