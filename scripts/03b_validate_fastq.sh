#!/bin/bash
#SBATCH --job-name=val_fastq
#SBATCH --partition=basic
#SBATCH --array=1-35%4
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%A_%a.err
# Valida que los FASTQ regenerados (paso 03) contengan EXACTAMENTE las lecturas entregadas por IMR.
# Una muestra pasa solo si se cumplen TODAS las pruebas; resultado en results/03_validation/<S>.tsv
#  1. BAM sin alineamientos secundarios ni suplementarios (cada lectura aparece una sola vez)
#  2. BAM sin recorte duro (CIGAR 'H'), sin SEQ/QUAL vacíos ('*') => secuencia y calidad completas
#  3. Nº de pares en R1 = Nº en R2 = total de lecturas del BAM / 2 = Total_Reads/2 del informe original
#  4. R1 y R2 con los mismos nombres, en el mismo orden (pareamiento intacto), y sin nombres duplicados
#  5. Largo de secuencia = largo de calidad en cada lectura; distribución de largos (esperado 151 pb)
#  6. Orientación: 2.000 lecturas mapeadas en hebra reversa (flag 0x10) -> su secuencia en el FASTQ debe ser
#     el reverso-complemento de la del BAM (samtools fastq deshace la inversión), y la calidad invertida
#  7. Comparación con IMR (si existe config/imr_read_counts.tsv: sample<TAB>read_pairs) -> deben coincidir
# Nota: los nombres pierden el comentario Illumina ("1:N:0:índice"), porque bowtie2 lo descarta, y el orden de
# las lecturas cambia. Por eso los archivos NO serán idénticos byte a byte (md5) a los de IMR, aunque el
# contenido (lecturas, secuencias, calidades) sí lo sea.
set -uo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
module load SAMTOOLS/samtools.1.20
S=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $SAMPLES)
BAM=$(find $SCREEN_HOST -name "${S}_host_mapped_Gchi.sorted.bam" | head -1)
R1=$RAW_FASTQ/${S}_R1.fastq.gz; R2=$RAW_FASTQ/${S}_R2.fastq.gz
O=$RES/03_validation; mkdir -p $O; T=$PROJ/work/val_$S; mkdir -p $T
out=$O/$S.tsv; : > $out
rep() { printf "%s\t%s\t%s\t%s\n" "$S" "$1" "$2" "$3" >> $out; }   # muestra prueba valor PASS/FAIL

# 1-2. BAM
samtools flagstat -@ 4 -O tsv $BAM > $T/flagstat.tsv
tot=$(awk -F'\t' '$3=="total (QC-passed reads + QC-failed reads)"{print $1+$2}' $T/flagstat.tsv)
sec=$(awk -F'\t' '$3=="secondary"{print $1+$2}' $T/flagstat.tsv)
sup=$(awk -F'\t' '$3=="supplementary"{print $1+$2}' $T/flagstat.tsv)
rep bam_secondary "$sec" $([[ $sec == 0 ]] && echo PASS || echo FAIL)
rep bam_supplementary "$sup" $([[ $sup == 0 ]] && echo PASS || echo FAIL)
read hard noseq noqual < <(samtools view -@ 4 $BAM | awk '$6~/H/{h++} $10=="*"{s++} $11=="*"{q++} END{print h+0, s+0, q+0}')
rep bam_hardclipped "$hard" $([[ $hard == 0 ]] && echo PASS || echo FAIL)
rep bam_missing_seq_qual "$noseq/$noqual" $([[ $noseq == 0 && $noqual == 0 ]] && echo PASS || echo FAIL)
orig=$(awk -v s="$S" '$1==s"_host_mapped_Gchi.sorted.bam"{print $2}' $PROJ/metadata/host_mapped_Gchi_stats.tsv)
rep bam_total_vs_original_report "$tot/$orig" $([[ $tot == "$orig" ]] && echo PASS || echo FAIL)

# 3-5. FASTQ
zcat $R1 | awk 'NR%4==1{n=$1; sub(/^@/,"",n); print n > "/dev/stderr"} NR%4==2{l=length($0)} NR%4==0{if(length($0)!=l)bad++; L[l]++; c++}
  END{printf "%d\t%d\t", c, bad+0; for(k in L) printf "%s:%d,", k, L[k]; print ""}' 2> $T/n1.txt > $T/s1.txt
zcat $R2 | awk 'NR%4==1{n=$1; sub(/^@/,"",n); print n > "/dev/stderr"} NR%4==2{l=length($0)} NR%4==0{if(length($0)!=l)bad++; c++}
  END{printf "%d\t%d\n", c, bad+0}' 2> $T/n2.txt > $T/s2.txt
read n1 bad1 lens < $T/s1.txt; read n2 bad2 < $T/s2.txt
rep pairs_R1_R2 "$n1/$n2" $([[ $n1 == "$n2" ]] && echo PASS || echo FAIL)
rep pairs_vs_bam_total "$((n1*2))/$tot" $([[ $((n1*2)) == "$tot" ]] && echo PASS || echo FAIL)
rep seq_qual_length_mismatch "$((bad1+bad2))" $([[ $((bad1+bad2)) == 0 ]] && echo PASS || echo FAIL)
rep read_length_distribution_R1 "$lens" INFO
mism=$(paste $T/n1.txt $T/n2.txt | awk '$1!=$2' | wc -l)
rep R1_R2_name_order_mismatch "$mism" $([[ $mism == 0 ]] && echo PASS || echo FAIL)
dup=$(sort -S 2G -T $T $T/n1.txt | uniq -d | wc -l)
rep duplicated_names "$dup" $([[ $dup == 0 ]] && echo PASS || echo FAIL)

# 6. Orientación (2.000 lecturas R1 en hebra reversa)
samtools view -f 0x50 -F 0x900 $BAM | awk 'NR%997==0' | head -2000 | awk '{print $1"\t"$10"\t"$11}' > $T/rev.tsv
zcat $R1 | awk -v F=$T/rev.tsv 'BEGIN{while((getline l < F)>0){split(l,a,"\t"); s[a[1]]=a[2]; q[a[1]]=a[3]; n++}}
  NR%4==1{nm=$1; sub(/^@/,"",nm)} NR%4==2{sq=$0} NR%4==0 && (nm in s){
    rc=""; for(i=length(sq);i>=1;i--){b=substr(sq,i,1); rc=rc (b=="A"?"T":b=="T"?"A":b=="C"?"G":b=="G"?"C":b)}
    rq=""; for(i=length($0);i>=1;i--) rq=rq substr($0,i,1)
    if(rc==s[nm] && rq==q[nm]) ok++; else bad++; seen++}
  END{print seen+0, ok+0, bad+0, n}' > $T/orient.txt
read seen ok bad n < $T/orient.txt
rep orientation_revcomp_check "$ok/$seen (de $n)" $([[ $seen -gt 0 && $bad == 0 && $seen == $n ]] && echo PASS || echo FAIL)

# 7. IMR
if [[ -s $PROJ/config/imr_read_counts.tsv ]]; then
  imr=$(awk -v s=$S '$1==s{print $2}' $PROJ/config/imr_read_counts.tsv)
  rep pairs_vs_IMR "$n1/$imr" $([[ "$n1" == "$imr" ]] && echo PASS || echo FAIL)
else rep pairs_vs_IMR "sin_dato_IMR" PENDING; fi

rm -rf $T
grep -q FAIL $out && { echo "$S: FALLA la validación"; cat $out; exit 1; } || echo "$S: validación OK"
