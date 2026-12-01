# Project Notes — Nanopore De Novo Assembly (`SRR41292141`)

## 1. System & Environment Notes
- **Machine:** ThinkPad E14 Gen 7 running Linux (Ubuntu root on `/dev/nvme0n1p5`, 12 GiB RAM, 16 CPU threads).
- **Disk management:** Root partition briefly hit 100% during intermediate runs/caches and was cleaned up (removing unneeded Conda caches/environments, empty trash, and temporary files) to free space (~16 GB available after cleanup).
- **Setup & tooling:** Configured Docker, Java, Nextflow, and ran `nf-core/demo` (`-profile test,docker`), plus Conda environments for read QC/subsampling (`seqkit`, `rasusa`, `NanoPlot`), Flye (`flye-env`), `minimap2`, QUAST (`quast-env`), BUSCO (`busco`), and Medaka (`medaka` / `medaka-env`).

## 2. Dataset & Organism
- **ENA Run:** `SRR41292141` (PromethION sequencing, January 2024 run date).
- **Organism / Sample:** *Lactiplantibacillus pentosus* (Tax ID `1589`, order Lactobacillales), sample `GMNL-77`.
- **Subsampled Read Sets:** Filtered by minimum read length and subsampled to ~50x coverage assuming a ~3.7 Mb genome (`seed 42`): `len1kb_50x`, `len5kb_50x`, and `len10kb_50x`.

## 3. Flye Assembly & Repeat Hypothesis (`minimap2`)
- **`len1kb_50x`:** Produced a fragmented 3-contig assembly (~3.62 Mb chromosome, ~41.9 kb `contig_4`, and a 9.4 kb linear repeat contig `contig_2` with `alt_group = 2`).
- **`len5kb_50x` & `len10kb_50x`:** Resolved into 2 circular contigs (~3.62 Mb chromosome and ~48.4 kb plasmid).
- **`minimap2 -x asm5 --cs` check:** Aligning `1kb` `contig_4` (41,924 bp) and `contig_2` (9,400 bp) against the `10kb` 48,410 bp contig showed that the 9.4 kb repeat contig spans the junction/gap in `contig_4`, explaining why `1kb` reads broke the plasmid into two pieces while `5kb` and `10kb` reads bridged the repeat.

## 4. QUAST, BUSCO & Medaka Polishing
- **BUSCO Lineage:** `lactobacillales_odb10` (`n = 402` BUSCO groups, genome mode).
- **Primary Medaka Run (`len5kb_50x`):** Polished `results/subsample/results/flye/len5kb_50x/assembly.fasta` using inferred `fast` model `r1041_e82_400bps_fast_g632` (`-t 8`).
  - **BUSCO before polishing:** `85.8%` Complete (`42` Fragmented, `15` Missing; total length `3,670,308` bp, `2` contigs).
  - **BUSCO after polishing (`fast` model):** `92.3%` Complete (`371/402`: `91.8%` single-copy [`369`], `0.5%` duplicated [`2`], `6.2%` fragmented [`25`], `1.5%` missing [`6`]; total length `3,670,894` bp, `2` contigs, `0.000%` gaps, `3 Mbp` N50).
- **Alternative Model Check (`r1041_e82_400bps_hac_g632`):** Returned `87.1%` Complete (`350/402`: `86.8%` single-copy [`349`], `0.2%` duplicated [`1`], `10.2%` fragmented [`41`], `2.7%` missing [`11`]), outperforming the unpolished baseline slightly (`+1.3` percentage points) but scoring below the `fast` model run (`92.3%`).

## 5. Final Decision & Caveats
- **Retained Primary Assembly:** Keep the Medaka-polished `len5kb_50x` consensus (`r1041_e82_400bps_fast_g632`) as the primary assembly because it preserves the clean 2-contig structure while achieving the highest BUSCO completeness (`92.3%`).
- **Metadata Caveat:** ENA metadata and FASTQ headers lacked explicit flow-cell chemistry and basecaller version details; the `fast` model was inferred from read quality (~Q10.6 median, ~Q15–17 max), filename/run context, and the January 2024 PromethION run date, and not every available model was exhaustively benchmarked.
