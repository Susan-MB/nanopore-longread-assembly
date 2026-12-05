# Long-read assembly of *Lactiplantibacillus pentosus* GMNL-77 from public Oxford Nanopore data

A small, documented project that goes from raw public Nanopore reads to a polished bacterial genome assembly, and tests how the minimum read length affects the result.

**Main findings**

- A complete circular chromosome (~3.62 Mb) was assembled from every read set tested.
- Minimum read lengths of 5 kb and 10 kb gave the same clean result (chromosome + one circular ~48 kb contig). A 1 kb minimum left the ~48 kb contig fragmented into two pieces.
- Polishing with Medaka raised BUSCO completeness of the 5 kb assembly from 85.8% to 92.3%.
- The basecaller and chemistry are not documented in the public record, so the Medaka model was chosen by inference (see [Limitations](#8-limitations)).
- The length-filtering and subsampling steps were re-implemented as a small Nextflow workflow, and its output is byte-identical (decompressed) to the manual output. A published nf-core pipeline reproduced the manual BUSCO results only after its defaults were overridden (see [section 7](#7-workflow-implementations-nextflow)).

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

## 7. Workflow implementations (Nextflow)

### 7.1 Own workflow for length filtering and subsampling

The manual `seqkit` + `rasusa` steps from section 3 were re-implemented as a small Nextflow workflow (`workflow/main.nf`), with each tool running in its own pinned container: seqkit 2.14.0 (`community.wave.seqera.io/library/seqkit:2.14.0--11e739c316bd874b`) and rasusa 5.1.1 (`community.wave.seqera.io/library/rasusa:5.1.1--2c2a4a061adb5d85`). The length cutoffs, coverage, genome size, random seed and output folder are workflow parameters, and the three cutoffs run in parallel as separate tasks.

```bash
nextflow run workflow/main.nf -c workflow/nextflow.config --reads SRR41292141_1.fastq.gz --outdir results_own_raw
```

Defaults: cutoffs 1000, 5000 and 10000 bp; coverage 50x; genome size 3.7 Mb; rasusa seed 42.

**Verification.** The workflow was run on the raw reads and its outputs were compared with the manual outputs from section 3:

| Set | Reads | Total bases | Min length | Decompressed content vs. manual |
|---|---|---|---|---|
| 1 kb | 22,397 | 185,000,444 | 1,000 | identical (MD5) |
| 5 kb | 12,690 | 185,002,063 | 5,000 | identical (MD5) |
| 10 kb | 9,230 | 185,006,537 | 10,001 | identical (MD5) |

The MD5 sums were computed on the decompressed reads (`zcat | md5sum`), because two gzip files can differ in bytes while holding the same reads. A first attempt used the 5 kb subsample as input by mistake. It ran without errors but produced non-informative output (no reads removed or added), and the per-set `seqkit stats` showed the problem, so the check against the raw-input counts is essential.

This shows that the workflow reproduces the manual steps for this dataset and seed. It does not test other datasets or seeds.

### 7.2 Published pipeline: nf-core/genomeassembler

The assembly, polishing and evaluation steps were also run with `nf-core/genomeassembler` v2.0.1 (Nextflow 26.10.7, Docker profile) on the 5 kb, 50x reads, to check whether a standard pipeline reproduces the manual analysis. Container versions: fastplong 0.4.1, Flye 2.9.5-b1801, Medaka 2.2.2, minimap2 2.30, QUAST 5.3.0, BUSCO 6.1.0.

Several defaults would have changed the analysis, and were overridden in `params.yaml`:

| Parameter | Default | Used here | Reason |
|---|---|---|---|
| `assembler` | hifiasm | flye | hifiasm targets PacBio HiFi reads, the data here are ONT |
| `flye_mode` | `--nano-hq` | `--nano-raw` | reads are ~Q10, as in the manual run |
| `busco_lineage` | `auto_euk` | `lactobacillales_odb10` | the organism is a bacterium |
| `ont_fastplong_args` | (read filtering on) | `-A -Q` | the default quality filter removed ~35% of the reads (12,690 to 8,272) and ~52% of the bases (185 to 89 Mb) |

The Medaka container for v2.2.2 lacks the `r1041_e82_400bps_fast_g632` model file that my conda install of the same Medaka version contains. The model file was therefore bind-mounted into the Medaka task (`local_limits.config`). Without it, the step fails with a missing-model error. The Medaka task's command line (`.command.sh`) confirms `--model r1041_e82_400bps_fast_g632`.

**Three runs compared** (5 kb set, BUSCO `lactobacillales_odb10`, 402 genes):

| | Manual | Pipeline, defaults | Pipeline, matched settings |
|---|---|---|---|
| Input reads | 12,690 (~50x) | 8,272 (~24x) | 12,690 (~50x) |
| Flye | 2.9.7-b1802 | 2.9.5-b1801 | 2.9.5-b1801 |
| Medaka model | `fast_g632` | `sup_v5.2.0` | `fast_g632` (mounted) |
| BUSCO complete, unpolished | 85.8% (345) | 78.9% (317) | 85.8% (345) |
| BUSCO complete, polished | 92.3% (371) | 80.1% (322) | 92.3% (371) |
| Fragmented / missing, polished | 25 / 6 | 49 / 31 | 25 / 6 |
| Contigs | 2 | 2 | **3** |
| Polished total length (bp) | 3,670,894 | 3,670,547 | 3,671,774 |

With matched input and model, the pipeline reproduced the manual BUSCO counts exactly, both before and after polishing. With its defaults, it gave a clearly worse result, which cannot be attributed to a single cause because the input, the Medaka model and the Flye version all differed at once.

In the matched run, QUAST's predicted gene count dropped from 2,659 to 2,624 after polishing, while the number of genes of at least 1,500 bp rose from 414 to 430. This is consistent with polishing repairing frameshifted genes, but it was not tested directly.

**Unexplained difference: the third contig.** The matched pipeline assembly has three contigs, where the manual 5 kb assembly has two. From QUAST's length thresholds, the two smaller contigs are roughly 40.5 kb and 8.8 kb, which together are ~0.9 kb longer than the 48.4 kb plasmid-sized contig of the manual assembly. This resembles the split seen in the manual 1 kb assembly (section 4), but it was not confirmed by alignment. Possible causes, none tested, include the different Flye version (2.9.5 vs. 2.9.7) and different thread settings.

---

## 8. Limitations

- **Unknown basecaller and chemistry.** The Medaka model was chosen by inference and compared against only one alternative, so it is not known to be the best available model. The pore type (R10.4.1) is an assumption.
- **One random subsample per cutoff** (seed 42). Small differences between the 5 kb and 10 kb sets are within what sampling alone could produce. Repeating with several seeds would be needed to claim an ordering.
- **No reference genome.** Accuracy is judged only by BUSCO (402 genes), which covers a small part of the genome. Residual errors elsewhere are not measured.
- **Only the 5 kb assembly was polished.** The other two sets were not.
- **The 9.4 kb / 41.9 kb split in the 1 kb assembly** was explained by alignment but not examined further (for example, in an assembly graph viewer).
- **Genome size** was approximate (3.7 Mb), so coverage values are estimates.
- **The nf-core run is not fully matched to the manual run.** The container's Flye (2.9.5) differs from the version used by hand (2.9.7), and the pipeline assembly has an extra contig that was not investigated. The Medaka model was supplied by mounting a file from a conda install, not from the container.
- **The Nextflow workflow was verified on one dataset and one seed.** It reproduces the manual outputs here; this does not show that it works for other inputs.
- **Organism identification** is taken from the species name on the ENA run page. It was not independently verified, for example by 16S rRNA or average nucleotide identity against a reference genome.

---

## 9. Conclusion

From public Oxford Nanopore reads of *Lactiplantibacillus pentosus* GMNL-77 (~845x raw coverage, median read quality ~Q10.6), a complete circular chromosome of ~3.62 Mb and a ~48 kb circular contig were assembled with Flye. Minimum read lengths of 5 kb and 10 kb gave the same clean result, while a 1 kb minimum left the ~48 kb sequence split into two overlapping contigs, which an alignment against the longer-read assembly supports. Contiguity was saturated for all three sets, so QUAST could not separate them, and BUSCO differed by only a few genes, which is within what a single subsample per cutoff could produce. The 5 kb set was therefore enough for this dataset.

Gene-level completeness was the real weakness of the unpolished assemblies (84-87% BUSCO complete, many fragmented genes). Polishing with Medaka raised it to 92.3% for the 5 kb assembly. The `fast_g632` model, chosen by inference from the submitter's file name, outperformed the one alternative tested (`hac_g632`, 87.1%), but the true basecaller and chemistry remain unknown, so this model may not be the best available one.

The analysis was then reproduced in Nextflow in two ways. A small workflow of my own for filtering and subsampling gave outputs identical to the manual ones, and `nf-core/genomeassembler` reproduced the manual BUSCO results exactly, but only after its defaults were checked and overridden. The most useful lesson is practical: a pipeline run with defaults silently filtered away half the bases, used a different polishing model, and gave a much lower score, and a matched rerun was needed to tell tool differences from setup differences.

Open questions are the origin of the extra contig in the matched pipeline assembly, the effect of the Flye version, the best Medaka model for these reads, and accuracy outside the 402 BUSCO genes, since no reference genome was used. Results come from one dataset, one organism and one random subsample per cutoff, and should be read as a documented worked example, not as general conclusions about read-length cutoffs or pipeline performance.

---

## 10. Reproducing this analysis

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

## 11. Next steps

- Align the third contig of the matched nf-core assembly against the two-contig manual assembly, and test whether Flye 2.9.7 vs. 2.9.5 explains it.
- Extend my own Nextflow workflow to cover assembly, polishing and evaluation, and add a check that stops the run if the input has less coverage than requested.
- Repeat the subsampling with several seeds to quantify run-to-run variation.
- Try a narrower BUSCO lineage if one exists for this species.
- Compare against a reference assembly of the species, if a suitable one is available.

---

## 12. Where the numbers come from

| README section | Source files |
|---|---|
| 2. Read QC | `results/qc/NanoStats.txt` |
| 3. Subsampled sets | `results/qc/subsample_seqkit_stats.txt`, awk script in section 10 |
| 4. Flye assemblies | `results/flye/*/assembly_info.txt` (alignment coordinates are given in section 4; the PAF files were not kept) |
| 5. QUAST and BUSCO | `results/quast/`, `results/busco/` |
| 6. Polishing | `results/busco/*fast_g632.txt`, `results/busco/*hac_g632.txt`, `results/medaka/` |
| 7.1 Nextflow subsampling | `workflow/main.nf`, `results/qc/nextflow_vs_manual_md5.txt` |
| 7.2 nf-core runs | `results/nfcore_default/` (first-run BUSCO and QUAST values transcribed in `RESULTS_TRANSCRIBED.txt`), `results/nfcore_matched/` |

`workflow/samplesheet.csv`, `params.yaml` and `local_limits.config` contain paths from the machine used for the analysis and need to be adapted. The Medaka bind mount in `local_limits.config` points to a model file in a local conda installation.
