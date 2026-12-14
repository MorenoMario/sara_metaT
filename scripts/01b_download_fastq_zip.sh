#!/bin/bash
#SBATCH --job-name=dl_fastq
#SBATCH --partition=basic
#SBATCH --nodelist=n001
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Descarga los FASTQ originales del servicio (UsandizagaMTS.zip, ~100 GB) y verifica MD5 contra Drive.
set -euo pipefail
FOLDER_ID=1tl3dlCJF_sS5YaYp3OkHk3y6PBQBr20O
DEST=/home/mmoreno/Usandizaga_metaT/raw_data/drive
F=UsandizagaMTS.zip
echo "Inicio: $(date)  Nodo: $(hostname)"
rclone copy gdrive: "$DEST" --drive-root-folder-id "$FOLDER_ID" --include "/$F" \
  --transfers 1 --drive-chunk-size 64M --retries 10 --low-level-retries 20 \
  --stats 10m --stats-one-line -v
remote=$(rclone md5sum gdrive: --drive-root-folder-id "$FOLDER_ID" --include "/$F" | awk '{print $1}')
local=$(md5sum "$DEST/$F" | awk '{print $1}')
echo -e "file\tmd5_drive\tmd5_local\tsize_local" ; echo -e "$F\t$remote\t$local\t$(stat -c %s $DEST/$F)"
echo "$local  ./$F" >> "$DEST/md5sums.txt"
[[ -n $remote && $remote == "$local" ]] && echo "MD5 OK" || { echo "MD5 DISTINTO"; exit 1; }
echo "Fin: $(date)"
