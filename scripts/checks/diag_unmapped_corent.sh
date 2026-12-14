#!/bin/bash
#SBATCH --job-name=diag_unmap
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --cpus-per-task=16
#SBATCH --mem=300G
#SBATCH --time=06:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Diagnóstico: ¿qué son las lecturas de mRNA que Salmon no asigna a nada ('u': ni genes ni genoma señuelo)?
# 200k pares 'u' de 3 muestras (tasa de mapeo baja/media/alta) -> Kraken2 core_nt (incluye organelos de algas rojas).
set -eo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
source $CONDA_BASE/etc/profile.d/conda.sh; conda activate $TOOLS_ENV
module load Kraken2/kraken2
DB=/home/kraken2-core-nt; N=200000
O=$RES/09_holobiont/diag_unmapped; W=$PROJ/work/diag_unmapped; mkdir -p $O $W
for S in Usand68 Usand70 Usand69; do
  awk '$2=="u"{print $1}' $RES/07_salmon/$S/aux_info/unmapped_names.txt | shuf -n $N --random-source=<(yes) > $W/$S.ids
  for r in R1 R2; do seqkit grep -j 4 -f $W/$S.ids $PROJ/work/rrna_split/${S}_nonrRNA_${r}.fq.gz -o $W/${S}_${r}.fq.gz; done
  kraken2 --db $DB --threads 16 --paired --confidence 0.1 --gzip-compressed \
    --report $O/$S.core_nt.k2report --output - $W/${S}_R1.fq.gz $W/${S}_R2.fq.gz 2> $O/$S.core_nt.log
  echo "== $S"; cat $O/$S.core_nt.log
done
# Resumen: % de pares por dominio, filo y los 25 géneros más abundantes
for S in Usand68 Usand70 Usand69; do
  echo "##### $S"; R=$O/$S.core_nt.k2report
  awk -F'\t' '$4=="U"||$4=="R"||$4=="D"||$4=="K"{gsub(/^ +/,"",$6); printf "%-6s %6.2f%%  %s\n",$4,$1,$6}' $R
  echo "-- filos (>0.5%)"; awk -F'\t' '$4=="P"&&$1>=0.5{gsub(/^ +/,"",$6); printf "%6.2f%%  %s\n",$1,$6}' $R
  echo "-- géneros top 25"; awk -F'\t' '$4=="G"{gsub(/^ +/,"",$6); printf "%6.2f%%\t%s\n",$1,$6}' $R | sort -k1,1gr | head -25
done | tee $O/summary.txt
rm -rf $W
