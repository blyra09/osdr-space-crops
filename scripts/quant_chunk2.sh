#!/bin/bash
# quant_chunk2.sh SAMPLE R1_FILENAME : robustness check. Stream reads 2,000,001-4,000,000 of R1 from OSDR
# (a second chunk that does not overlap the frozen analysis's first 2M reads) and quantify with kallisto
# using exactly the same index and settings as quant_one.sh.
set -o pipefail
S=$1; F=$2; K=/usr/local/lib/python3.13/site-packages/kb_python/bins/linux/kallisto/kallisto
[ -s q2/$S/abundance.tsv ] && exit 0
mkdir -p q2/$S fq2
curl -sL -m 1500 "https://osdr.nasa.gov/geode-py/ws/studies/OSD-375/download?source=datamanager&file=$F" | gzip -dc 2>/dev/null | head -n 16000000 | tail -n +8000001 > fq2/$S.fq
n=$(($(wc -l < fq2/$S.fq)/4)); echo "$S chunk2_reads=$n"
$K quant -i bd.idx -o q2/$S --single -l 200 -s 30 -t 1 fq2/$S.fq > q2/$S/log.txt 2>&1
grep -E "processed|pseudoaligned" q2/$S/log.txt | tr '\n' ' '; echo
rm -f fq2/$S.fq
