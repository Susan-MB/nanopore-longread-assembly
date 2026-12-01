#!/usr/bin/env bash
set -euo pipefail

READS="/home/susan/nanopore/results/subsample/len5kb_50x.fastq.gz"
FLY_FA="/home/susan/nanopore/results/subsample/results/flye/len5kb_50x/assembly.fasta"
MEDAKA_BASE="/home/susan/nanopore/results/medaka"
BUSCO_BASE="/home/susan/nanopore/results/busco"

FAST_MODEL="r1041_e82_400bps_fast_g632"
mkdir -p "${MEDAKA_BASE}/len5kb_50x"
medaka_consensus \
  -i "$READS" \
  -d "$FLY_FA" \
  -o "${MEDAKA_BASE}/len5kb_50x" \
  -t 8 \
  -m "$FAST_MODEL"

busco \
  -i "${MEDAKA_BASE}/len5kb_50x/consensus.fasta" \
  -l lactobacillales_odb10 \
  -o "${BUSCO_BASE}/len5kb_50x_polished" \
  -m genome \
  -c 8 \
  -f

ALT_MODEL="r1041_e82_400bps_hac_g632"
mkdir -p "${MEDAKA_BASE}/len5kb_50x_${ALT_MODEL}"
medaka_consensus \
  -i "$READS" \
  -d "$FLY_FA" \
  -o "${MEDAKA_BASE}/len5kb_50x_${ALT_MODEL}" \
  -t 8 \
  -m "$ALT_MODEL"

busco \
  -i "${MEDAKA_BASE}/len5kb_50x_${ALT_MODEL}/consensus.fasta" \
  -l lactobacillales_odb10 \
  -o "${BUSCO_BASE}/len5kb_50x_${ALT_MODEL}" \
  -m genome \
  -c 8 \
  -f
