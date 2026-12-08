#!/usr/bin/env bash
set -euo pipefail
READS="${1:?usage: $0 reads.fastq.gz}"
OUT=results/qc
mkdir -p "$OUT"

NanoPlot --fastq "$READS" --threads 8 --outdir "$OUT/nanoplot_raw"

for cut in 1000 5000 10000; do
  zcat "$READS" | awk -v cut="$cut" '
  NR%4==2 {
    L = length($0); n++; total += L
    if (L >= cut) { kept_reads++; kept_bases += L }
    else          { short_reads++; short_bases += L }
  }
  END {
    printf "cutoff: %d bp\n", cut
    printf "total:   %d reads, %.1f Mb\n", n, total/1e6
    printf "removed: %d reads (%.2f%%), %.1f Mb (%.2f%%)\n", short_reads, short_reads/n*100, short_bases/1e6, short_bases/total*100
    printf "kept:    %d reads (%.2f%%), %.1f Mb (%.2f%%)\n", kept_reads, kept_reads/n*100, kept_bases/1e6, kept_bases/total*100
  }'
done | tee "$OUT/length_cutoff_counts.txt"
