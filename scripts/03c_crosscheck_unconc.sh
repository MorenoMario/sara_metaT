#!/bin/bash
#SBATCH --job-name=val_unconc
#SBATCH --partition=basic
#SBATCH --array=1-35%4
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.err
# Prueba 8 de validación: cruce entre las dos corridas originales de bowtie2.
# En el protocolo original, la entrada del mapeo al epífito fue --un-conc-gz del mapeo al hospedero,
# es decir, los pares que NO alinearon de forma concordante. bowtie2 marca cada lectura con YT:Z:CP
# (par concordante), DP (discordante), UP (no pareado). Por lo tanto, para cada muestra:
#     lecturas del BAM hospedero SIN YT:Z:CP  ==  total de lecturas del BAM epífito
# Si coincide, el BAM del hospedero contiene todo lo que bowtie2 procesó en esa corrida.
# NO detecta una corrida cortada desde el inicio (SAM y un-conc se truncarían juntos): eso requiere el conteo de IMR.
# El BAM del epífito se lee directamente desde el zip (sin descomprimir los 45 GB).
set -uo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
module load SAMTOOLS/samtools.1.20
export UNZIP_DISABLE_ZIPBOMB_DETECTION=TRUE
S=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $SAMPLES)
HB=$(find $SCREEN_HOST -name "${S}_host_mapped_Gchi.sorted.bam" | head -1)
O=$RES/03_validation; mkdir -p $O; out=$O/$S.crosscheck.tsv

# Hospedero: lecturas primarias por categoría YT
read tot cp dp up other < <(samtools view -@ 2 -F 0x900 $HB \
  | awk '{t="NA"; for(i=12;i<=NF;i++) if(substr($i,1,5)=="YT:Z:"){t=substr($i,6); break}
          n++; c[t]++} END{print n+0, c["CP"]+0, c["DP"]+0, c["UP"]+0, n-c["CP"]-c["DP"]-c["UP"]}')
noncp=$((tot - cp))

# Epífito: total de registros y secundarios/suplementarios (deben ser 0), leído desde el zip
read etot esec < <(unzip -p $DRIVE/bowtie2_Ahum_epi_screen.zip ${S}_epi_mapped_Ahum.sorted.bam \
  | samtools view -@ 2 - | awk '{n++; if(and($2,0x900))s++} END{print n+0, s+0}')
orig_epi=$(awk -v s="${S}_epi_mapped_Ahum.sorted.bam" '$1==s{print $2}' $PROJ/metadata/epi_mapped_Ahum_stats.tsv)

status=$([[ $noncp == "$etot" && $esec == 0 && $etot == "$orig_epi" ]] && echo PASS || echo FAIL)
printf "sample\thost_total\thost_CP\thost_DP\thost_UP\thost_other\thost_nonCP\tepi_total\tepi_secondary\tepi_total_report\tdiff_nonCP_minus_epi\tstatus\n" > $out
printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%d\t%s\n" $S $tot $cp $dp $up $other $noncp $etot $esec "$orig_epi" $((noncp-etot)) $status >> $out
cat $out
[[ $status == PASS ]]
