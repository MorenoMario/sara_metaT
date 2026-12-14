#!/bin/bash
#SBATCH --job-name=diag_epi
#SBATCH --partition=basic
#SBATCH --nodelist=n002
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Diagnóstico del FAIL de la prueba 8 en Usand87 y Usand103:
# ¿de qué BAM del hospedero (y de qué categoría YT: CP/DP/UP) vienen las lecturas de sus BAM del epífito?
set -uo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
module load SAMTOOLS/samtools.1.20 Python/3.12.2
export UNZIP_DISABLE_ZIPBOMB_DETECTION=TRUE
O=$RES/03_validation/diag_epi; mkdir -p $O; W=${TMPDIR:-$PROJ/work}/diag_epi_$SLURM_JOB_ID; mkdir -p $W
for S in Usand87 Usand103; do
  unzip -p $DRIVE/bowtie2_Ahum_epi_screen.zip ${S}_epi_mapped_Ahum.sorted.bam \
    | samtools view -@ 2 - | cut -f1 > $W/epi_$S.names
  samtools view -@ 2 -F 0x900 $SCREEN_HOST/${S}_host_mapped_Gchi.sorted.bam \
    | awk '{t="NA"; for(i=12;i<=NF;i++) if(substr($i,1,5)=="YT:Z:"){t=substr($i,6);break}; print $1"\t"t}' > $W/host_$S.names
done
python3 -I - "$W" "$O" <<'PY'
import sys, collections
W,O=sys.argv[1:]
S=["Usand87","Usand103"]
epi={}
for s in S:
    c=collections.Counter(l.rstrip("\n") for l in open(f"{W}/epi_{s}.names"))
    epi[s]=c
    print(f"epi_{s}: records={sum(c.values())} unique_names={len(c)} names_x2={sum(1 for v in c.values() if v==2)}")
print(f"epi overlap 87∩103 names: {len(epi['Usand87'].keys() & epi['Usand103'].keys())}")
rows=[]; seen={s:set() for s in S}
for h in S:
    hostn=set(); cnt=collections.Counter()
    for l in open(f"{W}/host_{h}.names"):
        n,t=l.rstrip("\n").split("\t"); hostn.add(n)
        for e in S:
            if n in epi[e]: cnt[(e,t)]+=1
    for e in S:
        found=epi[e].keys() & hostn; seen[e]|=found
        rows.append((e,h,len(found),cnt[(e,"CP")],cnt[(e,"DP")],cnt[(e,"UP")]))
    # ejemplo de prefijo de nombre (instrumento:corrida:flowcell:carril)
    print(f"host_{h} reads={sum(1 for _ in open(f'{W}/host_{h}.names'))} example_name={next(iter(hostn))}")
for e in S: print(f"epi_{e} example_name={next(iter(epi[e]))}  names_not_in_87_or_103={len(epi[e].keys()-seen[e])}")
with open(f"{O}/epi_vs_host_overlap.tsv","w") as f:
    f.write("epi_bam\thost_bam\tshared_names\tshared_reads_CP\tshared_reads_DP\tshared_reads_UP\n")
    for r in rows: f.write("\t".join(map(str,r))+"\n")
print(open(f"{O}/epi_vs_host_overlap.tsv").read())
PY
rm -rf $W
