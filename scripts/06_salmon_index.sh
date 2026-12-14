#!/bin/bash
#SBATCH --job-name=salmon_idx
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Índice Salmon COMPETITIVO dual: CDS de G. chilensis + ORFs de A. humile, con el genoma de G. chilensis
# como señuelo (decoy). Ambos son algas rojas: el mapeo secuencial (hospedero -> epífito) deja que lecturas
# de genes conservados del hospedero caigan en el epífito (los controles sin epífito tienen 0.1–0.6 % de
# lecturas "Ahum"). Con mapeo competitivo cada lectura se asigna al organismo con mejor alineamiento.
set -euo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
O=$PROJ/references/salmon_dual; mkdir -p $O; cd $O

sed 's/^>\([^ ]*\).*/>Gchi|\1/' $GCHI_CDS  > targets.fa
sed 's/^>\([^ ]*\).*/>Ahum|\1/' $AHUM_CDS >> targets.fa
# Organelos (plastidio/mitocondria): el genoma "masked.deconta" no los incluye y en algas rojas el
# plastidio aporta una fracción grande del ARN. Sin ellos, esas lecturas quedarían "no asignadas" y
# Kraken2 las clasificaría como cianobacterias/alfaproteobacterias (falso microbioma).
# Colocar en $ORGANELLES un FASTA multi-registro con encabezados Gchi_pt|..., Gchi_mt|..., Ahum_pt|... (NCBI).
if [[ -s ${ORGANELLES:-/nonexistent} ]]; then
  sed 's/^>\([^ ]*\).*/>Org|\1/' $ORGANELLES >> targets.fa
else
  echo "AVISO: sin genomas de organelos (\$ORGANELLES). Ver PIPELINE.md, paso 06." >&2
fi
grep '^>' $GCHI_GENOME | sed 's/^>//; s/ .*//' > decoys.txt
cat targets.fa $GCHI_GENOME > gentrome.fa

# tx2gene: Gchi  Gchil7425.t1 -> Gchil7425 ; Ahum  TRINITY_DN0_c0_g1.p2 -> TRINITY_DN0_c0_g1
grep '^>' targets.fa | sed 's/^>//' | awk -F'|' '{g=$2; if($1=="Gchi") sub(/\.t[0-9]+$/,"",g); else if($1=="Ahum") sub(/\.p[0-9]+$/,"",g); print $0"\t"$1"|"g"\t"$1}' \
  > tx2gene.tsv

$SALMON index -t gentrome.fa -d decoys.txt -i index -k 31 -p 8
rm gentrome.fa
