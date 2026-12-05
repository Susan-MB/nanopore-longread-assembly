# Long-read assembly of *Lactiplantibacillus pentosus* GMNL-77 from public Oxford Nanopore data

A small, documented project that goes from raw public Nanopore reads to a polished bacterial genome assembly, and tests how the minimum read length affects the result.

**Main findings**

- A complete circular chromosome (~3.62 Mb) was assembled from every read set tested.
- Minimum read lengths of 5 kb and 10 kb gave the same clean result (chromosome + one circular ~48 kb contig). A 1 kb minimum left the ~48 kb contig fragmented into two pieces.
- Polishing with Medaka raised BUSCO completeness of the 5 kb assembly from 85.8% to 92.3%.
- The basecaller and chemistry are not documented in the public record, so the Medaka model was chosen by inference (see [Limitations](#limitations)).

---

## 1. Data

| | |
|---|---|
| Accession | SRR41292141 (experiment SRX35787926, sample SRS31213389, study SRP747822) |
| Platform | Oxford Nanopore PromethION, whole-genome sequencing, single-end |
| Strain label | GMNL-77 |
| Organism | *Lactiplantibacillus pentosus* (formerly *Lactobacillus pentosus*), as listed on the ENA run page. Consistent with published literature describing GMNL-77 as *L. pentosus* (Chen et al., 2017, *J Food Drug Anal* 25(3)). |
| Reads | 487,219 reads, 3,125,672,909 bases |
| Submitter file name | `20240131-NPL2401580-P6-PAU20852-fast_barcode08.pass_01.fastq.gz` |
| Download | ~3 GB. File used: `SRR41292141_1.fastq.gz`, MD5 of this file: `cff8a241fb21caa8fb60ec2c82d74141`. The read count of the downloaded file (487,219) matches the ENA record. |
| Genome size used | ~3.7 Mb (approximate). Used for coverage calculations only; the final assemblies total ~3.67 Mb. |

The record gives no basecaller, basecalling model, or pore type, and the FASTQ headers contain only a read UUID. The submitter's file name suggests multiplexed barcode 08 and reads that passed the instrument's quality filter. It also contains the word `fast`, which may indicate the fast basecalling tier.

---

## 2. Read QC (NanoPlot)

NanoPlot was run on the full file for quality control only. It does not remove any reads.

| Metric | Value |
|---|---|
| Number of reads | 487,219 |
| Total bases | 3,125.7 Mb |
| Mean read length | 6,415 bp |
| Median read length | 2,899 bp |
| Read length N50 | 14,965 bp |
| Mean / median read quality | Q10.1 / Q10.6 |
| Reads with mean quality > Q10 | 314,745 (64.6%, 2,155.5 Mb) |
| Reads with mean quality > Q15 | 9 |
| Reads with mean quality > Q20 | 0 |
| Raw coverage (3,126 Mb / 3.7 Mb) | ~845x |

Interpretation:

- Read lengths are skewed. The mean is more than twice the median, but N50 is ~15 kb, so most of the bases sit in long reads.
- Quality is modest, with almost no reads above Q15. A quality cutoff above ~Q10 would discard nearly everything, so **no quality filter was applied**. Only read length was varied.
- Coverage is far above what an assembler needs, so the data can be subsampled.

---

## 3. Length filtering and subsampling

Reads were filtered by minimum length alone, then each set was randomly subsampled to the **same coverage (50x)**, so that read length is the only variable between sets.

Counts after length filtering alone (from an awk script, see below):

| Min length | Reads kept | Bases kept | Coverage (/3.7 Mb) | Reads removed | Bases removed |
|---|---|---|---|---|---|
| none | 487,219 | 3,126 Mb | ~845x | | |
| 1 kb | 370,527 | 3,056 Mb | ~826x | 24% | 2.2% |
| 5 kb | 178,575 | 2,579 Mb | ~697x | 63% | 17.5% |
| 10 kb | 100,669 | 2,023 Mb | ~547x | 79% | 35% |

A 1 kb filter removes about a quarter of the reads but only ~2% of the bases, because short reads contribute very little sequence.

Subsampled sets (verified with `seqkit stats`):

| Set | Reads | Total bases | Mean length | N50 | Mean quality |
|---|---|---|---|---|---|
| len1kb_50x | 22,397 | 185.0 Mb | 8,260 | 15,505 | 10.3 |
| len5kb_50x | 12,690 | 185.0 Mb | 14,579 | 18,553 | 10.26 |
| len10kb_50x | 9,230 | 185.0 Mb | 20,044 | 22,149 | 10.26 |

The three sets have the same total bases and nearly identical quality. They differ in read length.

Tools: `seqkit seq -m` for length filtering, `rasusa reads` for random subsampling (seed 42).

---

## 4. Assembly (Flye)

```bash
flye --nano-raw results/subsample/len10kb_50x.fastq.gz \
     --out-dir results/flye/len10kb_50x --threads 8
```

`--nano-raw` was chosen because the reads are ~Q10, below the accuracy assumed by Flye's higher-quality read modes. Same command for the other two sets.

| Set | Contigs | Chromosome | Other contigs |
|---|---|---|---|
| 1 kb | 3 | 3,621,926 bp, circular | 41,924 bp (circular); 9,400 bp (linear, flagged as repeat) |
| 5 kb | 2 | 3,621,898 bp, circular | 48,410 bp (circular) |
| 10 kb | 2 | 3,621,901 bp, circular | 48,410 bp (circular) |

### The extra contig in the 1 kb assembly

The 1 kb assembly has a 41.9 kb contig and a 9.4 kb contig instead of one 48.4 kb contig. To test whether they are part of the same plasmid, both were aligned (minimap2, `-x asm5`) against the 48,410 bp contig from the 10 kb assembly:

| 1 kb contig | Aligns to (48.4 kb contig) | Strand | Identity |
|---|---|---|---|
| contig_4, part 1 | 0 – 36,447 | reverse | ~99.98% |
| contig_4, part 2 | 42,934 – 48,410 | reverse | ~99.95% |
| contig_2 (9.4 kb) | 33,534 – 42,934 | reverse | ~99.96% |

Both 1 kb contigs map onto the same 48.4 kb plasmid-sized sequence at very high identity. Contig_2 covers a region (~33.5–42.9 kb) that contig_4 skips between its two parts, and it also overlaps contig_4's first part by ~2.9 kb. The lengths agree: 41,924 + 9,400 − 48,410 = 2,914 bp. The most likely explanation is that, with a 1 kb minimum, Flye could not resolve a repeat on this sequence and split it into two pieces with a duplicated overlap, whereas longer reads spanned it. This was not tested further, for example with an assembly graph viewer.

---

## 5. Assembly evaluation

### QUAST (no reference)

| | 1 kb | 5 kb | 10 kb |
|---|---|---|---|
| Contigs | 3 | 2 | 2 |
| Largest contig / N50 | 3,621,926 | 3,621,898 | 3,621,901 |
| Total length | 3,673,250 | 3,670,308 | 3,670,311 |
| GC (%) | 46.32 | 46.32 | 46.32 |
| Ns per 100 kb | 0 | 0 | 0 |

Contiguity is saturated for all three sets: N50 is the chromosome. QUAST bolds the largest total length as "best" in its report, but a longer total is not better here. The 1 kb assembly is longer partly because of the duplicated ~2.9 kb overlap described above. Without a reference genome, QUAST cannot report misassemblies or accuracy.

### BUSCO (`lactobacillales_odb10`, 402 genes, genome mode)

| Set | Complete | Fragmented | Missing | Total length |
|---|---|---|---|---|
| 1 kb | 84.3% (339) | 10.4% (42) | 5.2% (21) | 3,673,250 |
| 5 kb | 85.8% (345) | 10.4% (42) | 3.7% (15) | 3,670,308 |
| 10 kb | 86.6% (348) | 8.7% (35) | 4.7% (19) | 3,670,311 |

The 5 kb and 10 kb sets are about the same, and the 1 kb set is slightly lower. Differences of a few genes between sets come from a single subsample per cutoff, so they should not be read as a ranking.

BUSCO completeness in the mid-80s with many fragmented genes points to residual sequencing errors in the assembly (consistent with ~Q10 reads), which motivated polishing.

---

## 6. Polishing (Medaka)

The 5 kb assembly was polished with Medaka using the 5 kb 50x reads. Medaka's models are trained for specific chemistries and basecallers, which are unknown for this dataset. Two candidate models were compared:

```bash
medaka_consensus -i results/subsample/len5kb_50x.fastq.gz \
                 -d results/flye/len5kb_50x/assembly.fasta \
                 -o results/medaka/len5kb_50x_${MODEL} -t 8 -m ${MODEL}

busco -i results/medaka/len5kb_50x_${MODEL}/consensus.fasta \
      -l lactobacillales_odb10 -o results/busco/len5kb_50x_${MODEL} -m genome -c 8
```

| Assembly | Complete | Single-copy | Duplicated | Fragmented | Missing |
|---|---|---|---|---|---|
| Flye, unpolished (5 kb) | 85.8% (345) | 85.6% | 0.2% | 10.4% (42) | 3.7% (15) |
| Medaka `r1041_e82_400bps_hac_g632` | 87.1% (350) | 86.8% | 0.2% | 10.2% (41) | 2.7% (11) |
| Medaka `r1041_e82_400bps_fast_g632` | **92.3% (371)** | 91.8% | 0.5% | 6.2% (25) | 1.5% (6) |

The `fast` model was chosen first because of the word `fast` in the submitter's file name, together with the read quality distribution (median Q10.6). It was then compared against one alternative, the `hac` model with otherwise identical settings. The `fast` model gave a clearly better result. This is consistent with the reads having been basecalled in the fast tier, but it does not confirm it. Both models assume the same pore chemistry (R10.4.1), which was **not** independently tested.

Polished consensus (`fast` model, checked with `seqkit stats`): 2 contigs, 3,670,894 bp in total, GC 46.33%. The chromosome (contig_1) grew from 3,621,898 to 3,622,482 bp (+584) and the ~48 kb contig (contig_2) from 48,410 to 48,412 bp (+2). Contig names and order were preserved. Medaka's headers do not carry the circular flag, so circularity of both contigs is taken from Flye's `assembly_info.txt` (before polishing).

---

## 7. Limitations

- **Unknown basecaller and chemistry.** The Medaka model was chosen by inference and compared against only one alternative, so it is not known to be the best available model. The pore type (R10.4.1) is an assumption.
- **One random subsample per cutoff** (seed 42). Small differences between the 5 kb and 10 kb sets are within what sampling alone could produce. Repeating with several seeds would be needed to claim an ordering.
- **No reference genome.** Accuracy is judged only by BUSCO (402 genes), which covers a small part of the genome. Residual errors elsewhere are not measured.
- **Only the 5 kb assembly was polished.** The other two sets were not.
- **The 9.4 kb / 41.9 kb split in the 1 kb assembly** was explained by alignment but not examined further (for example, in an assembly graph viewer).
- **Genome size** was approximate (3.7 Mb), so coverage values are estimates.
- **Organism identification** is taken from the species name on the ENA run page. It was not independently verified, for example by 16S rRNA or average nucleotide identity against a reference genome.

---

## 8. Reproducing this analysis

Tool versions: NanoPlot 1.48.0, seqkit 2.14.0, rasusa 5.1.1, Flye 2.9.7-b1802, QUAST 5.3.0, BUSCO 6.1.0, Medaka 2.2.2. Conda environments are in `envs/`.

```bash
# 1. Download reads (accession SRR41292141) and verify checksum
# 2. QC
NanoPlot --fastq SRR41292141_1.fastq.gz --threads 8 --outdir results/qc/nanoplot_raw

# 3. Length filter + subsample to 50x (repeat for 5000 and 10000)
seqkit seq -m 1000 SRR41292141_1.fastq.gz -o results/subsample/tmp_1kb.fastq.gz
rasusa reads --coverage 50 --genome-size 3.7mb --seed 42 \
      --output results/subsample/len1kb_50x.fastq.gz results/subsample/tmp_1kb.fastq.gz

# 4. Assemble (repeat per set)
flye --nano-raw results/subsample/len1kb_50x.fastq.gz --out-dir results/flye/len1kb_50x --threads 8

# 5. Evaluate
quast.py -t 8 -o results/quast --labels "len1kb_50x,len5kb_50x,len10kb_50x" \
      results/flye/len1kb_50x/assembly.fasta results/flye/len5kb_50x/assembly.fasta \
      results/flye/len10kb_50x/assembly.fasta
busco -i results/flye/len5kb_50x/assembly.fasta -l lactobacillales_odb10 \
      -o results/busco/len5kb_50x -m genome -c 8

# 6. Polish and re-evaluate (see section 6)
```

Length-filter counts (reads and bases kept above a cutoff):

```bash
zcat SRR41292141_1.fastq.gz | awk -v cut=10000 '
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
```

Raw and subsampled FASTQ files are not included in this repository. The accession and commands above reproduce them.

---

## 9. Nextflow Workflow & Reproducibility Verification (`subsample_workflow.nf`)

Ported the length-filtering (`seqkit`) and subsampling (`rasusa`, 50x coverage, 3.7 Mb genome size, seed 42) steps to a parameterized Nextflow DSL2 workflow (`subsample_workflow.nf`) configured with Docker (`docker.config`, `process.stageInMode = 'copy'`) using `quay.io/biocontainers/seqkit:2.8.2--h9ee0642_0` and `ghcr.io/mbhall88/rasusa:2.2.2`.

- **Disk-conscious execution:** Running cutoffs (`1000`, `5000`, `10000`) sequentially via a temporary JSON params file (`-params-file`) and cleaning intermediate `work/` directories (`nextflow clean -f`) between runs kept local `/` usage manageable when staging the ~3 GB raw FASTQ (`SRR41292141_1.fastq.gz`, `md5sum`: `cff8a241fb21caa8fb60ec2c82d74141`).
- **Verification against manual runs:** Running `subsample_workflow.nf` on the raw FASTQ reproduced the manual `len1kb_50x.fastq.gz`, `len5kb_50x.fastq.gz`, and `len10kb_50x.fastq.gz` datasets identically in both read counts/lengths (`seqkit stats -a`) and uncompressed sequence checksums (`zcat ... | md5sum`):

| Cutoff | Reads (`num_seqs`) | Total Bases (`sum_len`) | `min_len` | `avg_len` | Uncompressed `md5sum` (`zcat ... \| md5sum`) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **1 kb (`1000`)** | 22,397 | 185,000,444 | 1,000 | 8,260.1 | `4edd09a093942e3e5fc930bd0f601ee8` |
| **5 kb (`5000`)** | 12,690 | 185,002,063 | 5,000 | 14,578.6 | `f094a823d685b808298ba868f6afe6b4` |
| **10 kb (`10000`)** | 9,230 | 185,006,537 | 10,001 | 20,044 | `e1157e9594eedea7da074de061834e1d` |
