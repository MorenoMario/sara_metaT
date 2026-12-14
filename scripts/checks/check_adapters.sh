#!/bin/bash
# Verifica si las lecturas de los BAM del hospedero traen adaptadores / recorte previo.
# Uso (Slurm): srun -p basic -c 2 --mem=4G -t 00:30:00 bash scripts/checks/check_adapters.sh Usand57 Usand77
# Para cada muestra extrae su BAM del zip a work/checks, y analiza:
#   - lecturas MAPEADAS (submuestreo 1 %)  y  NO MAPEADAS (primeras 200k; donde se esperan los adaptadores)
#   - distribución de largos (150 fijo = sin recorte; variable = recortadas)
#   - % con adaptador TruSeq (AGATCGGAAGAGC), Nextera (CTGTCTCTTATACACATCT) y poli-G (>=20 G al final)
# samtools fastq devuelve las lecturas en su orientación original (deshace el reverso-complemento del BAM).
set -u   # sin pipefail: 'head' corta la tubería a propósito
module load SAMTOOLS/samtools.1.20
P=/home/mmoreno/Usandizaga_metaT; W=$P/work/checks; mkdir -p $W
for S in "$@"; do
  B=${S}_host_mapped_Gchi.sorted.bam
  [[ -s $W/$B ]] || unzip -oq $P/raw_data/drive/bowtie2_Gchi_host_screen.zip "$B" "$B.bai" -d $W
  for frac in mapped unmapped; do
    if [[ $frac == mapped ]]; then REG=""; FLT="-F 0x904 -s 42.01"; else REG="*"; FLT=""; fi
    { samtools view -u $FLT $W/$B ${REG:+"$REG"} | samtools fastq - | awk 'NR%4==2' | head -200000; } 2>/dev/null \
    | awk -v s=$S -v f=$frac '{n++; L[length($0)]++; if(length($0)<150)short++
         if(index($0,"AGATCGGAAGAGC"))tru++; if(index($0,"CTGTCTCTTATACACATCT"))nex++; if($0~/G{20}$/)pg++}
       END{printf "%s\t%s\tn=%d\tlen150=%.1f%%\t<150=%.1f%%\tTruSeq=%.2f%%\tNextera=%.2f%%\tpolyG=%.2f%%\tlargos_top:",
             s,f,n,100*L[150]/n,100*short/n,100*tru/n,100*nex/n,100*pg/n
           PROCINFO["sorted_in"]="@val_num_desc"; k=0; for(l in L){if(k++<5)printf " %s(%.1f%%)",l,100*L[l]/n}; print ""}'
  done
done
