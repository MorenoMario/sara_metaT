#!/bin/bash
#SBATCH --job-name=annot
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Anotación funcional de G. chilensis (8.042 proteínas) y A. humile (44.623 ORFs TransDecoder).
#  eggNOG-mapper -> GO, KO, KEGG pathway, Pfam (nombres), descripción  => TERM2GENE para enriquecimiento
#  InterProScan (Pfam)                                                  => conjuntos curados de defensa/estrés oxidativo
#  dbCAN                                                                => CAZymes (paredes celulares/agar)
# Puede correr en paralelo con los pasos 03–07 (no depende de ellos).
set -eo pipefail   # sin -u: los scripts de activación de conda usan variables no definidas
source /home/mmoreno/Usandizaga_metaT/config/config.sh
O=$RES/11_annotation; mkdir -p $O; cd $O
sed 's/^>\([^ ]*\).*/>\1/; s/\*$//' $GCHI_AA > Gchi.faa
module load Python/3.12.2
# A. humile: el archivo trae CDS nucleotídicos -> traducir (marco 1; ORFs TransDecoder)
source $CONDA_BASE/etc/profile.d/conda.sh; conda activate $TOOLS_ENV
seqkit translate -w 0 $AHUM_CDS | sed 's/^>\([^ ]*\).*/>\1/; s/\*$//' > Ahum.faa
conda deactivate

for sp in Gchi Ahum; do
  module load Eggnog/2.1.15
  emapper.py -i $sp.faa --itype proteins -m diamond --sensmode more-sensitive --tax_scope Eukaryota \
    --cpu 12 -o $sp --output_dir . --override
  module purge
  module load Interproscan/5.78-109.0
  interproscan.sh -i $sp.faa -appl Pfam -f TSV -cpu 12 -dp -o $sp.pfam.tsv
  module purge
  module load dbCAN/5.2.9
  run_dbcan CAZyme_annotation --input_raw_data $sp.faa --mode protein --output_dir dbcan_$sp --db_dir $DBCAN_DB --threads 12
  module purge
done
