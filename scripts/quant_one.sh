#!/bin/bash
# quant_one.sh SAMPLE R1_FILENAME : stream first 2M reads of R1 from OSDR, quantify with kallisto single-end
set -o pipefail
S=$1; F=$2; K=/usr/local/lib/python3.13/site-packages/kb_python/bins/linux/kallisto/kallisto
[ -s q/$S/abundance.tsv ] && exit 0
mkdir -p q/$S fq
curl -sL -m 900 "https://osdr.nasa.gov/geode-py/ws/studies/OSD-375/download?source=datamanager&file=$F" | gzip -dc 2>/dev/null | head -n 8000000 > fq/$S.fq
n=$(($(wc -l < fq/$S.fq)/4)); echo "$S reads=$n"
$K quant -i bd.idx -o q/$S --single -l 200 -s 30 -t 2 fq/$S.fq > q/$S/log.txt 2>&1
grep -E "processed|pseudoaligned" q/$S/log.txt | tr '\n' ' '; echo
rm -f fq/$S.fq
