#!/bin/bash
#SBATCH --job-name=unpack
#SBATCH --partition=basic
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.out
#SBATCH --error=/home/mmoreno/Usandizaga_metaT/logs/%x.%j.err
# Descomprime los BAM de bowtie2 y VERIFICA lo extraído. Falla (exit 1) si algo no cuadra.
# Ruta B: solo hace falta el BAM del hospedero. Para el del epífito: sbatch scripts/02_unpack_screens.sh bowtie2_Ahum_epi_screen
# Notas sobre estos zip:
#  - El unzip del sistema los marca como "zip bomb" (falso positivo) -> se desactiva esa detección.
#  - Traen una entrada vacía "/" que hace que unzip termine con código 2 aunque extraiga todo bien.
#    Por eso el código de salida de unzip NO es el criterio; el criterio es la verificación de lo extraído:
#    (1) cada archivo del zip existe con el MISMO tamaño en bytes,
#    (2) el CRC-32 de cada archivo extraído coincide con el CRC-32 registrado en el zip,
#    (3) samtools quickcheck de cada BAM (cabecera y bloque EOF).
#  - Si todos los archivos ya existen con el tamaño correcto, no se vuelve a extraer (solo se verifica).
set -eo pipefail
source /home/mmoreno/Usandizaga_metaT/config/config.sh
module load SAMTOOLS/samtools.1.20 Python/3.12.2
export UNZIP_DISABLE_ZIPBOMB_DETECTION=TRUE
cd $PROJ/raw_data
for z in ${@:-bowtie2_Gchi_host_screen}; do
  zip=$DRIVE/$z.zip
  ok_sizes() { python3 -I - "$zip" "$z" <<'EOF'
import sys, zipfile, os
zf = zipfile.ZipFile(sys.argv[1]); d = sys.argv[2]; bad = 0
for i in zf.infolist():
    if i.is_dir() or i.filename.strip("/") == "": continue
    p = os.path.join(d, i.filename.lstrip("/"))
    if not os.path.isfile(p) or os.path.getsize(p) != i.file_size: bad += 1
sys.exit(1 if bad else 0)
EOF
  }
  if ok_sizes; then echo "$z: ya extraído con tamaños correctos; se omite la extracción"
  else
    set +e; unzip -oq $zip -d $z; rc=$?; set -e
    echo "unzip $z código de salida: $rc (2 es esperable por la entrada '/' vacía; se verifica abajo)"
  fi

  # (1) tamaños + (2) CRC-32 de lo extraído vs lo registrado en el zip
  python3 -I - "$zip" "$z" <<'EOF' | tee $LOGS/$z.verify.tsv
import sys, zipfile, os, zlib
zf = zipfile.ZipFile(sys.argv[1]); d = sys.argv[2]; n = bad = 0
print("file\tsize_zip\tsize_disk\tcrc_zip\tcrc_disk\tstatus")
for i in zf.infolist():
    if i.is_dir() or i.filename.strip("/") == "": continue
    n += 1; p = os.path.join(d, i.filename.lstrip("/"))
    if not os.path.isfile(p):
        print(f"{i.filename}\t{i.file_size}\tNA\t{i.CRC:08x}\tNA\tFALTA"); bad += 1; continue
    crc = 0
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""): crc = zlib.crc32(chunk, crc)
    size = os.path.getsize(p); ok = size == i.file_size and crc == i.CRC
    bad += not ok
    print(f"{i.filename}\t{i.file_size}\t{size}\t{i.CRC:08x}\t{crc:08x}\t{'OK' if ok else 'FALLA'}")
print(f"# archivos: {n}; con problemas: {bad}", file=sys.stderr)
sys.exit(1 if bad else 0)
EOF
  # (3) BAM
  bad=$(samtools quickcheck -v $z/*.bam | wc -l)
  echo "BAM: $(ls $z/*.bam | wc -l); fallan quickcheck: $bad"
  [[ $bad == 0 ]] || exit 1
done
echo "EXTRACCIÓN VERIFICADA"
