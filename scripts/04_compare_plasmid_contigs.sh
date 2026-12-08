#!/usr/bin/env bash
# Align the 41.9 kb and 9.4 kb contigs of the 1 kb assembly against the 48.4 kb contig of the 10 kb assembly.
set -euo pipefail
OUT=results/compare
mkdir -p "$OUT"

seqkit grep -p "contig_4" results/flye/len1kb_50x/assembly.fasta  > "$OUT/1kb_contig4.fa"
seqkit grep -p "contig_2" results/flye/len1kb_50x/assembly.fasta  > "$OUT/1kb_contig2.fa"
seqkit grep -p "contig_2" results/flye/len10kb_50x/assembly.fasta > "$OUT/10kb_contig2_48kb.fa"

minimap2 -x asm5 --cs "$OUT/10kb_contig2_48kb.fa" "$OUT/1kb_contig4.fa" > "$OUT/c4_vs_48kb.paf"
minimap2 -x asm5 --cs "$OUT/10kb_contig2_48kb.fa" "$OUT/1kb_contig2.fa" > "$OUT/c2_vs_48kb.paf"
cat "$OUT"/*.paf
