#!/usr/bin/env bash
set -euo pipefail

RAW_FQ="/home/susan/nanopore/SRR41292141_1.fastq.gz"
OUTDIR="/home/susan/nanopore/results/subsample"
mkdir -p "$OUTDIR"

for cut in 1000 5000 10000; do
  zcat "$RAW_FQ" | awk -v cut="$cut" '
    NR%4==2 {
      L = length($0)
      n++; total += L
      if (L >= cut) { kept_reads++; kept_bases += L }
      else          { short_reads++; short_bases += L }
    }
    END {
      printf "cutoff: %d bp\n", cut
      printf "total:   %d reads, %.1f Mb\n", n, total/1e6
      printf "removed: %d reads (%.2f%%), %.1f Mb (%.2f%%)\n", short_reads, short_reads/n*100, short_bases/1e6, short_bases/total*100
      printf "kept:    %d reads (%.2f%%), %.1f Mb (%.2f%%)\n", kept_reads, kept_reads/n*100, kept_bases/1e6, kept_bases/total*100
    }'
done

for len_label in "1kb:1000" "5kb:5000" "10kb:10000"; do
  tag="${len_label%%:*}"
  min_len="${len_label##*:}"
  tmp_fq="${OUTDIR}/tmp_${tag}.fastq.gz"
  out_fq="${OUTDIR}/len${tag}_50x.fastq.gz"

  seqkit seq -m "$min_len" "$RAW_FQ" -o "$tmp_fq"
  rasusa reads \
    --coverage 50 \
    --genome-size 3.7mb \
    --seed 42 \
    --output "$out_fq" \
    "$tmp_fq"
  rm -f "$tmp_fq"
done

seqkit stats -a "$OUTDIR"/len1kb_50x.fastq.gz "$OUTDIR"/len5kb_50x.fastq.gz "$OUTDIR"/len10kb_50x.fastq.gz
