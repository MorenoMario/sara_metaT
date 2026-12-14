#!/bin/bash
#SBATCH --job-name=val_imr
#SBATCH --partition=basic
#SBATCH --nodelist=n002
#SBATCH --array=1-35%3
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=06:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.err
# Prueba 7: FASTQ originales del servicio (UsandizagaMTS.zip, MD5 verificado) vs FASTQ regenerados desde el BAM.
# Por muestra y lectura (R1, R2): nº de registros y huella del conjunto {nombre, secuencia, calidad}, independiente del orden.
# PASS si R1 y R2 coinciden en conteo y huella (suma y xor) y R1 == R2 en conteo.
set -uo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
module load Python/3.12.2
export UNZIP_DISABLE_ZIPBOMB_DETECTION=TRUE
FP="python3 -I $PROJ/scripts/checks/fq_fingerprint.py"
S=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $SAMPLES)
Z=$DRIVE/UsandizagaMTS.zip
O=$RES/03_validation; out=$O/$S.original_vs_regen.tsv
declare -A R
for r in R1 R2; do
  zf=$(unzip -Z1 $Z | grep -E "^${S}_S[0-9]+_L00[0-9]_${r}_001\.fastq\.gz$")
  ( unzip -p $Z "$zf" | zcat | $FP > $O/.$S.orig.$r ) &
  ( zcat $RAW_FASTQ/${S}_${r}.fastq.gz | $FP > $O/.$S.regen.$r ) &
done
wait
printf "sample\tread\tn_original\tn_regenerated\tfp_original\tfp_regenerated\tstatus\n" > $out
all=PASS
for r in R1 R2; do
  read no so xo < $O/.$S.orig.$r; read nr sr xr < $O/.$S.regen.$r
  st=$([[ "$no $so $xo" == "$nr $sr $xr" && $no -gt 0 ]] && echo PASS || echo FAIL); [[ $st == PASS ]] || all=FAIL
  printf "%s\t%s\t%s\t%s\t%s:%s\t%s:%s\t%s\n" $S $r $no $nr $so $xo $sr $xr $st >> $out
done
n1=$(awk 'NR==2{print $3}' $out); n2=$(awk 'NR==3{print $3}' $out); [[ $n1 == "$n2" ]] || all=FAIL
rm -f $O/.$S.orig.* $O/.$S.regen.*
cat $out; echo "OVERALL $S $all"
[[ $all == PASS ]]
