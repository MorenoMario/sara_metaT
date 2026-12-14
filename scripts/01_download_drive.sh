#!/bin/bash
#SBATCH --job-name=dl_drive
#SBATCH --partition=basic
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
set -euo pipefail

# Descarga la carpeta compartida de Google Drive del proyecto (solo lectura, remoto rclone "gdrive").
FOLDER_ID=1tl3dlCJF_sS5YaYp3OkHk3y6PBQBr20O
DEST=/home/mmoreno/Usandizaga_metaT/raw_data/drive

mkdir -p "$DEST"
echo "Inicio: $(date)  Nodo: $(hostname)"

rclone copy gdrive: "$DEST" \
  --drive-root-folder-id "$FOLDER_ID" \
  --transfers 4 --checkers 8 \
  --drive-chunk-size 64M \
  --retries 10 --low-level-retries 20 \
  --stats 5m --stats-one-line -v

# Verificación: compara tamaños y hashes MD5 con Drive
rclone check gdrive: "$DEST" --drive-root-folder-id "$FOLDER_ID" --one-way
( cd "$DEST" && md5sum ./*.zip > md5sums.txt )

echo "Fin: $(date)"
