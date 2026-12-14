#!/bin/bash
#SBATCH --job-name=coassembly
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --cpus-per-task=32
#SBATCH --mem=300G
#SBATCH --time=4-00:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Metatranscriptoma funcional de la fracción microbiana (holobionte sin Gchi/Ahum).
# Correr SOLO si (1) la librería no fue poli-A y (2) el paso 09 muestra suficientes lecturas no-hospedero
# (orientativo: > 1 M pares no asignados por muestra en total). n001 es el único nodo con > 256 GB.
#  1. Co-ensamblaje MEGAHIT de todas las muestras
#  2. Clasificación de contigs euk/prok (Tiara) y taxonomía (Kraken2)
#  3. ORFs: Prodigal -p meta (procariotas)
#  4. Anotación funcional: eggNOG-mapper (KO, GO, COG), dbCAN (CAZymes: agarasas GH16/GH50/GH86/GH117, sulfatasas)
#  5. Cuantificación por muestra con Salmon sobre los ORFs
set -euo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
W=$PROJ/work/nonhost; O=$RES/10_microbial; mkdir -p $O; cd $O
R1=$(ls $W/*_nonhost_R1.fq.gz | paste -sd,); R2=$(ls $W/*_nonhost_R2.fq.gz | paste -sd,)

module load MEGAHIT/MEGAHIT-v1.2.9
[[ -s megahit/final.contigs.fa ]] || megahit -1 $R1 -2 $R2 -t 32 -m 0.8 --min-contig-len 300 --presets meta-sensitive -o megahit
module purge

module load Tiara/tiara;   tiara -i megahit/final.contigs.fa -o tiara.tsv -t 32 -m 1000 || true; module purge
module load Kraken2/kraken2; kraken2 --db $KRAKEN_DB --threads 32 --report contigs.k2report --output contigs.k2out megahit/final.contigs.fa; module purge
module load Prodigal/prodigal-2.6.3; prodigal -p meta -i megahit/final.contigs.fa -a orfs.faa -d orfs.fna -f gff -o orfs.gff -q; module purge
sed -i 's/\*$//' orfs.faa

module load Eggnog/2.1.15
emapper.py -i orfs.faa --itype proteins -m diamond --cpu 32 -o eggnog --output_dir . --override
module purge
module load dbCAN/5.2.9
run_dbcan CAZyme_annotation --input_raw_data orfs.faa --mode protein --output_dir dbcan --db_dir $DBCAN_DB --threads 32
module purge

sed 's/ .*//' orfs.fna > orfs.clean.fna
$SALMON index -t orfs.clean.fna -i salmon_orfs -p 32
for f in $W/*_nonhost_R1.fq.gz; do s=$(basename $f _nonhost_R1.fq.gz)
  $SALMON quant -i salmon_orfs -l A -1 $f -2 ${f/_R1/_R2} --validateMappings -p 32 -o quant/$s; done
