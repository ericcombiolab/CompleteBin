# Bin reassembly (step 4)

Step 4 reassembles the bins of a finished CompleteBin run from the read pairs
that map to them, and keeps for each bin the best of three versions: the
original bin and two SPAdes reassemblies, one from a strict and one from a
permissive read set. It follows the bin reassembly module of MetaWRAP
(`reassemble_bins`; Uritskiy et al., *Microbiome* 6:158, 2018) and differs from
it in how reads are recruited and how the versions are scored. Step 4 is off by
default.

- [Running step 4](#running-step-4)
- [Which bins are reassembled](#which-bins-are-reassembled)
- [Read recruitment](#read-recruitment)
- [Assembly](#assembly)
- [Choosing a version](#choosing-a-version)
- [Output](#output)
- [Results on test data](#results-on-test-data)

## Running step 4

```bash
# after steps 1-3, with the same paths
completebin -c assembly.contigs.fasta -b sample.sorted.bam \
  -o results/completebin -temp work/completebin \
  --step-num 4 --cpu-workers 64 \
  --checkm2 /path/to/checkm2_env/bin \
  --checkm2-db /path/to/CheckM2_database/uniref100.KO.1.dmnd

# or as part of a full run
completebin ... --reassemble true
```

Step 4 needs:

- `spades.py` and `samtools` on `PATH`. Both are in
  `completebin-conda-env.yml`; to add them to an existing environment, run
  `conda install -c conda-forge -c bioconda spades samtools`.
- Paired-end reads in the BAM files, with the `NM` tag (bowtie2, BWA and
  minimap2 write it). Keep unmapped reads in the BAM files: with mapped reads
  only, the pairs whose other mate did not map are lost.
- Optionally, and recommended, CheckM2 with its database (see
  [Choosing a version](#choosing-a-version)).

Step 4 reads the bins and `MetaInfo.tsv` from the output directory and does not
need the other intermediate files of steps 1-3, so it also runs with a new
`--temp-dir`. Its options start with `--reassemble` or `--checkm2` and are
listed under [Command-line options](../README.md#command-line-options).

## Which bins are reassembled

Bins with completeness >= 50% and contamination <= 10% in `MetaInfo.tsv`
(CompleteBin's single-copy-gene estimates) are reassembled. Set the limits with
`--reassemble-min-completeness` and `--reassemble-max-contamination`. The other
bins are copied to the output unchanged.

## Read recruitment

Each BAM file is read once, through `samtools collate`, so that the two mates of
a pair arrive together.

- A mate lies on a bin when its primary alignment is on one of the bin's
  contigs. An unmapped mate that the aligner placed at its partner's position
  counts as lying there too.
- A pair goes to every reassembled bin that holds at least one of its mates.
- The pair's edit distance is the sum of the `NM` tags of its mapped mates.
  Pairs within the permissive limit form the permissive read set, and those
  also within the strict limit form the strict read set, so the permissive set
  contains the strict set.

**Limits from the data.** MetaWRAP uses fixed limits: a summed `NM` below 2 for
the strict set and below 5 for the permissive set, that is at most 1 and 4. How
many edits a read pair carries depends on the data, however. CompleteBin
samples up to 200,000 pairs whose two mates map to the same contig of a
reassembled bin. The median of their summed `NM` becomes the strict limit and
the 99th percentile the permissive limit, never below MetaWRAP's 1 and 4. On
the test data below, the limits came out as 11 and 27-28 for the CAMI2
assemblies, whose simulated reads carry many edits, and as 1 and 20-30 for the
freshwater and gut samples. `--reassemble-strict-mismatches` and
`--reassemble-permissive-mismatches` set the limits by hand.

**Pairs with one mate outside the bin.** MetaWRAP keeps a pair only when both
mates lie on the bin. CompleteBin also keeps pairs whose other mate maps to a
contig outside the bin. They were 2-4% of the recruited pairs on the two real
samples and 0.1-0.2% on the CAMI2 assemblies. On the real samples they let
SPAdes extend bins into sequence that binning had missed. Two examples, with
CheckM2 values:

- A freshwater bin reassembled to 1.53 Mbp and 86.3% completeness from pairs
  with both mates on the bin. With the other pairs added (4-5% more pairs), it
  reassembled to 1.62 Mbp and 93.8% completeness. Contamination stayed below
  0.3%.
- The chosen version of a gut bin went from 84.9% to 98.4% completeness
  (contamination 0.7% and 1.2%).

With more reads, SPAdes also failed less often: on the gut sample 1 of 418 runs
failed, against 8 when both mates had to be on the bin. The overall effect is
shown under [Results on test data](#results-on-test-data).

## Assembly

Each read set is assembled with `spades.py --careful`, with the original bin as
`--untrusted-contigs`. Scaffolds shorter than 1,000 bp are dropped. Each SPAdes
run gets `--reassemble-threads` threads (default 8) and a `--reassemble-memory`
limit (default 24 GB), and as many runs go in parallel as `--cpu-workers` and
80% of the available memory allow. On the test data, a single SPAdes run needed
at most 14 GB.

SPAdes fails on bins with very low coverage (a few-fold), usually with "Invalid
kmer coverage histogram". Such a bin keeps its other versions.

## Choosing a version

Each version is scored with completeness - 5 x contamination, MetaWRAP's rule.
Scores are compared at two decimals, the precision CheckM2 reports, and ties go
to the version with the larger N50, as in MetaWRAP. A complete tie keeps the
first of original, strict and permissive.

`--reassemble-selector` sets where completeness and contamination come from:

| Value | Scores from |
|---|---|
| `auto` (default) | CheckM2 when it is found and runs, otherwise CompleteBin's single-copy-gene (SCG) evaluation |
| `checkm2` | CheckM2; step 4 stops when CheckM2 is missing or fails |
| `scg` | CompleteBin's SCG evaluation |

CheckM2 is called as an external program, so it can stay in its own conda
environment: point `--checkm2` at its executable or at the `bin` folder of its
environment, and give its database with `--checkm2-db` unless CheckM2 already
knows it (`CHECKM2DB`). The `selected_by` column of `reassembly_report.tsv`
records which evaluator chose.

**Why CheckM2.** On the two CAMI2 samples of the
[test data](#results-on-test-data), judged against the reference genomes, the
versions chosen by CheckM2 came closer to the best possible choice than those
chosen by the SCG evaluation:

| Versions chosen by | Sample 0: HQ / MQ+ genomes | Sample 0: mean score change | Sample 1: HQ / MQ+ genomes | Sample 1: mean score change |
|---|---:|---:|---:|---:|
| No reassembly | 20 / 30 | | 16 / 37 | |
| CheckM2 | 19 / 34 | +9.05 | 17 / 38 | +8.34 |
| SCG evaluation | 21 / 32 | +6.18 | 16 / 39 | +4.72 |
| Best version by the reference genomes | 22 / 34 | +10.71 | 18 / 38 | +11.66 |

The score change is completeness - 5 x contamination by the reference genomes,
averaged over the 45 and 58 reassembled bins. CheckM2 realised 85% and 72% of
the possible gain, the SCG evaluation 58% and 40%; the genome counts moved by
one or two either way. Most of the gain from reassembly is foreign sequence
removed: with CheckM2 choosing, mean contamination by the reference genomes
fell by 1.7-1.8 points, while mean completeness changed by less than 0.4
points. Single-copy marker genes reveal foreign sequence only when it brings
extra copies of marker genes, so the SCG evaluation misses much of this gain.

**Caveats.**

- When CheckM2 chose the versions, its values for the chosen versions are
  optimistic: of several versions, the one CheckM2 rates highest is kept. Judge
  the effect of reassembly with an independent measure, such as reference
  genomes or another quality tool. On CAMI2 sample 0, for example, the
  reference genomes show 4 more MQ+ genomes after step 4, but one HQ genome
  fewer.
- CheckM2 scores a file slightly differently depending on which other files
  are in the same run. In the tests, 14-33% of the versions got a different
  score when CheckM2 ran on a different set of files (median difference
  0.07-0.31 points, at most 4.7), which changed the choice for 0-2 bins per
  sample.
- The SCG values in `MetaInfo.tsv` and in the report are CompleteBin's own
  estimates. They do not see contamination by closely related strains.

## Output

`<output>/reassembled_bins/` holds the final set of bins:

- every bin under its original file name; bins that were not reassembled, or
  whose original version was kept, are copied unchanged;
- `MetaInfo.tsv` in the usual format, with CompleteBin's SCG values;
- `reassembly_report.tsv`, one row per reassembled bin: the chosen version
  (`chosen`), the evaluator that chose it (`selected_by`), and for each version
  (`original`, `strict`, `permissive`) the read pairs, the SCG completeness,
  contamination, quality and score, the size, N50 and number of contigs, and
  the CheckM2 completeness and contamination when CheckM2 ran.

The work files are in `<temp-dir>/reassembly/`: `assemblies/` with the SPAdes
results, and `recruitment.json` with the read-recruitment settings, limits and
pair counts. The recruited reads are deleted at the end. A rerun with the same
settings reuses the finished assemblies, so an interrupted run continues where
it stopped.

## Results on test data

Step 4 was tested, with CheckM2 choosing, on the bins of a development build of
CompleteBin for four samples: CAMI2 marine short-read samples 0 and 1
assembled with MEGAHIT, and two real metagenomes, a freshwater (ERR4195020) and
a gut sample (SRR13060973).

- The CAMI2 bins were judged against the reference genomes and counted as
  genomes. HQ means completeness >= 90% and purity >= 95%; MQ+ means
  completeness >= 50% and purity >= 90%.
- The real bins could only be judged by CheckM2, which had also chosen the
  versions, so their counts are optimistic. NC means completeness >= 90% and
  contamination <= 5%; MQ+ means completeness >= 50% and contamination <= 10%.
  The counts can shift by a bin between CheckM2 runs (see the caveats under
  [Choosing a version](#choosing-a-version)).

| Sample | Reassembled / all bins | Without step 4 | Step 4 | Step 4 with MetaWRAP's read rule |
|---|---:|---:|---:|---:|
| CAMI2 marine 0, HQ / MQ+ genomes | 45 / 56 | 20 / 30 | 19 / 34 | 19 / 34 |
| CAMI2 marine 1, HQ / MQ+ genomes | 58 / 69 | 16 / 37 | 17 / 38 | 18 / 38 |
| Freshwater, NC / MQ+ bins | 85 / 102 | 28 / 75 | 35 / 78 | 32 / 77 |
| Gut, NC / MQ+ bins | 209 / 239 | 93 / 189 | 106 / 195 | 102 / 194 |

MetaWRAP's read rule keeps only pairs with both mates on the bin. In the last
column the limits were still taken from the data; with MetaWRAP's fixed limits
as well (at most 1 and 4 edits), the freshwater and gut samples gave 31 / 78
and 102 / 195. On the CAMI2 samples the two rules recruit nearly the same pairs
(0.1-0.2% apart), so the differences between them there are within the
variation that small changes in the reads cause in SPAdes.

On the CAMI2 samples, the sum of completeness - 5 x contamination over the
reassembled bins rose from 715 to 1,122 (sample 0) and from -282 to 201
(sample 1).

**Run time.** Step 4 on CAMI2 sample 0 (45 bins, 90 SPAdes runs) took 49 min
with 24 CPU workers: 3 min for read recruitment, 4 min for CheckM2, and most of
the rest for SPAdes. Reruns gave the same read sets and the same assembled
sequences; only the coverage values that SPAdes writes into contig names
differed in a few names, in the fourth decimal.
