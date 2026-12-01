#!/usr/bin/env bash
set -euo pipefail

BASE_DIR="/home/susan/nanopore"
SUB_DIR="/home/susan/nanopore/results/subsample"
FLYE_OUT="${BASE_DIR}/results/flye"
CMP_DIR="${BASE_DIR}/results/compare"
QUAST_OUT="${BASE_DIR}/results/quast"
BUSCO_OUT="${BASE_DIR}/results/busco"

mkdir -p "$FLYE_OUT" "$CMP_DIR" "$QUAST_OUT" "$BUSCO_OUT"

for run in len1kb_50x len5kb_50x len10kb_50x; do
  mkdir -p "${FLYE_OUT}/${run}"
  /usr/bin/time -v flye \
    --nano-raw "${SUB_DIR}/${run}.fastq.gz" \
    --out-dir "${FLYE_OUT}/${run}" \
    --threads 8 \
    2> "${FLYE_OUT}/${run}_time.log"
done

seqkit grep -p "contig_4" "${FLYE_OUT}/len1kb_50x/assembly.fasta" > "${CMP_DIR}/1kb_contig4.fa"
seqkit grep -p "contig_2" "${FLYE_OUT}/len1kb_50x/assembly.fasta" > "${CMP_DIR}/1kb_contig2.fa"
seqkit grep -p "contig_2" "${FLYE_OUT}/len10kb_50x/assembly.fasta" > "${CMP_DIR}/10kb_contig2_48kb.fa"

minimap2 -x asm5 --cs "${CMP_DIR}/10kb_contig2_48kb.fa" "${CMP_DIR}/1kb_contig4.fa" > "${CMP_DIR}/c4_vs_48kb.paf"
minimap2 -x asm5 --cs "${CMP_DIR}/10kb_contig2_48kb.fa" "${CMP_DIR}/1kb_contig2.fa" > "${CMP_DIR}/c2_vs_48kb.paf"

quast.py \
  -t 8 \
  -o "$QUAST_OUT" \
  --labels "len1kb_50x,len5kb_50x,len10kb_50x" \
  "${FLYE_OUT}/len1kb_50x/assembly.fasta" \
  "${FLYE_OUT}/len5kb_50x/assembly.fasta" \
  "${FLYE_OUT}/len10kb_50x/assembly.fasta"

for run in len1kb_50x len5kb_50x len10kb_50x; do
  busco \
    -i "${FLYE_OUT}/${run}/assembly.fasta" \
    -l lactobacillales_odb10 \
    -o "${BUSCO_OUT}/${run}" \
    -m genome \
    -c 8
done
