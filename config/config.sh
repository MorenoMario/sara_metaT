# Configuración central del pipeline. Se carga con: source config/config.sh
# Todos los pasos se ejecutan con sbatch (ver CLAUDE.md). Antes de enviar: sinfo / squeue.

export PROJ=/home/mmoreno/Usandizaga_metaT
export SAMPLES=$PROJ/config/samples.tsv          # 35 muestras, columna 1 = UsandNN
export LOGS=$PROJ/logs
export RES=$PROJ/results

# --- Datos de entrada ---
export DRIVE=$PROJ/raw_data/drive
export SCREEN_HOST=$PROJ/raw_data/bowtie2_Gchi_host_screen   # contenido del zip (BAM hospedero + no mapeadas)
export SCREEN_EPI=$PROJ/raw_data/bowtie2_Ahum_epi_screen     # contenido del zip (BAM epífito + no mapeadas)
export RAW_FASTQ=$PROJ/raw_data/fastq                        # FASTQ crudos IMR (si se consiguen) o regenerados desde BAM

# --- Referencias ---
export GCHI_GENOME=$PROJ/references/Gchi/Gchilensis_M9_masked.deconta.fa
export GCHI_GTF=$PROJ/references/Gchi/Gchilensis_M9.augustus.hints_deconta.gtf
export GCHI_CDS=$PROJ/references/Gchi/Gchilensis_M9.augustus.hints.cds_deconta.fasta
export GCHI_AA=$PROJ/references/Gchi/Gchilensis_M9.augustus.hints.aa_deconta.fasta
export AHUM_CDS=$PROJ/references/Ahum/Acrochaetium_humille_Transcriptome.fas   # ORFs TransDecoder de Trinity
export ORGANELLES=$PROJ/references/organelles/organelles.fa   # NO USADO (decisión 2026-12-12: índice sin organelos) — plastidio + mitocondria (Gchi, Ahum o parientes)
export SILVA_SSU=/home/databases/SILVA/SILVA_138.2_SSURef_NR99_tax_silva.fasta   # NO USADO: 09a construye SILVA 138.1 con kraken2-build --special silva
export KRAKEN_DB=/home/databases/kraken2_db_20260226   # NO USADO por 09 (mRNA usa core_nt: /home/kraken2-core-nt)
export DBCAN_DB=/home/databases/dbcan/dbcan_db_5.2.9

# --- Software (lo ya instalado en el clúster; ver PIPELINE.md §Software) ---
export CONDA_BASE=/opt/miniconda/miniconda-py312_24.3.0-0
export SALMON=$CONDA_BASE/envs/funannotate/bin/salmon         # salmon 1.10.3
export RSCRIPT=${RSCRIPT:-$HOME/.conda/envs/metaT_R/bin/Rscript}           # R 4.5 + Bioconductor (scripts/00_setup_envs.sh)
export TOOLS_ENV=$HOME/.conda/envs/metaT_tools                 # ribodetector, rseqc

# --- Recursos por tarea de array (ajustar tras revisar sinfo; máx. simultáneo con %N) ---
export ARRAY_MAX_PARALLEL=4
