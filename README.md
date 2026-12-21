# CompleteBin

CompleteBin recovers metagenome-assembled genomes (MAGs) from a contig FASTA
file and one or more coordinate-sorted BAM files. It combines coverage and
k-mer features with a pretrained sequence model, dynamic contrastive learning,
and Leiden clustering, then polishes, dereplicates, and exports the final bins.

The method is described in *CompleteBin: A transformer-based framework unlocks
microbial dark matter through improved short contig binning*
([bioRxiv, doi:10.1101/2025.04.20.649691](https://doi.org/10.1101/2025.04.20.649691)).


- **Version:** 1.2.3.8
- **Python:** 3.9
- **Platform:** Linux
- **License:** MIT

---

## Installation

CompleteBin is published on **anaconda.org as `csbhzou/completebin`**, so a single
`conda create` brings the code, the runtime stack and the five external programs.

### 1. Create an environment and install the package

```bash
conda create -n completebin \
  -c csbhzou -c conda-forge -c bioconda \
  "completebin=1.2.3.8=py_0"

conda activate completebin      # required: the launcher resolves "python" from PATH
completebin --version           # CompleteBin v1.2.3.8
```

To add it to an environment you already use, replace the first command with:

```bash
conda install -c csbhzou -c conda-forge -c bioconda "completebin=1.2.3.8=py_0"
```

`"completebin=1.2.3.8=py_0"` pins both the version and the build, which is what
makes the install reproducible. Drop the `=py_0` suffix to let conda take the
newest build of 1.2.3.8 instead.

The package requires `python >=3.9,<3.10` (a range, not an exact python pin), so
the three channels above are enough: the `defaults` channel is not needed.

The three channels are required, not optional:

| Channel | Provides |
|---|---|
| `csbhzou` | `completebin` itself |
| `conda-forge` | python 3.9, numpy, scipy, scikit-learn, pysam, hnswlib, tqdm |
| `bioconda` | prodigal, hmmer, fraggenescan, galah, skani |

### 2. Install the pip-side packages once

Five packages have no Python 3.9 conda build, so they are installed by a
companion command instead of by conda, together with `packaging`, which
faiss-cpu 1.8.0 imports without declaring it:

```bash
completebin-pip-deps
```

| Package | Version | Why not conda |
|---|---|---|
| `torch` | `2.8.0` | conda-forge builds pytorch >= 2.8 only for Python >= 3.10 |
| `python-igraph` | `1.0.0` | no cp39 conda build |
| `leidenalg` | `0.12.0` | no cp39 conda build |
| `psutil` | `7.2.2` | no cp39 conda build |
| `faiss-cpu` | `1.8.0` | no cp39 conda build |
| `packaging` | `24.2` | needed by faiss-cpu 1.8.0, installed with it |

For a specific PyTorch build, install torch from the PyTorch index first.
`completebin-pip-deps` then keeps it, because `2.8.0+cu128` satisfies
`torch==2.8.0`:

```bash
pip install torch==2.8.0 --index-url https://download.pytorch.org/whl/cu128   # CUDA 12.8
# or: pip install torch==2.8.0 --index-url https://download.pytorch.org/whl/cpu   # CPU only
completebin-pip-deps
```

Do not pass `--index-url` to `completebin-pip-deps` itself: the other packages
are not on the PyTorch index, so pip stops.

`completebin --help`, `--version` and `--dry-run` work **before** this step; the
dependency check only runs when binning actually starts, and it prints the exact
command to run when something is missing.

### Alternative to steps 1 and 2: build the environment from a clone

`completebin-conda-env.yml` lists every dependency at the validated version,
the pip-side packages included, so a clone of this repository can be set up
without the conda package:

```bash
git clone https://github.com/ericcombiolab/CompleteBin.git
cd CompleteBin
conda env create -f completebin-conda-env.yml   # creates the environment "completebin"
conda activate completebin
pip install --no-deps .
```

The environment also contains `spades` and `samtools` for the optional bin
reassembly.

### 3. Point CompleteBin at the database

The database is **not** part of the conda package (it is 322 MB and changes far
less often than the code). Download it once from Google Drive:
<https://drive.google.com/file/d/1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE/view?usp=sharing>

```bash
# gdown handles Google Drive's "file too large to scan" confirmation page
pip install gdown
gdown 1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE -O completebin-db-v1.2.3.6.tar.gz

sha256sum completebin-db-v1.2.3.6.tar.gz   # 193a0c123b60fccbb48fad133e7994b7f01f85af735b191e2ccb7802794256a4
tar -xzf completebin-db-v1.2.3.6.tar.gz
export CompleteBin_DB=$PWD/CompleteBin-DB-v1.2.3.6
```

Without `gdown`, the direct URL works as well:

```bash
wget -O completebin-db-v1.2.3.6.tar.gz \
  "https://drive.google.com/uc?export=download&confirm=t&id=1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE"
```

Always check the checksum: a Drive download that fetched the confirmation page
instead of the file produces a file of a few kilobytes, and the `sha256sum` step
above catches it.

Add that `export` line to `~/.bashrc` to make it permanent, or pass `--db` per
run. See the *Database* section for the directory layout.

### Verify the installation

```bash
completebin --version
completebin --help | grep "true (DEFAULT)"        # --ensemble-clustering defaults to true
completebin -c contigs.fasta -b sample.sorted.bam \
  -o out -temp tmp --db "$CompleteBin_DB" --dry-run
```

## Database

CompleteBin needs a data directory containing marker sets, HMM models, and the
pretrained weights. **The database is not part of the conda package**: the
pretrained checkpoint alone is 329 MB, and bundling it would add that to every
environment while the database changes far less often than the code. It is
published as a separate tarball on Google Drive.

### Download and unpack

Hosted on Google Drive:
<https://drive.google.com/file/d/1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE/view?usp=sharing>

```bash
# completebin-db-v1.2.3.6.tar.gz, 307 MiB (322 MB)
pip install gdown
gdown 1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE -O completebin-db-v1.2.3.6.tar.gz

# or, without gdown:
# wget -O completebin-db-v1.2.3.6.tar.gz "https://drive.google.com/uc?export=download&confirm=t&id=1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE"

# Verify the archive (SHA-256 shown below)
sha256sum completebin-db-v1.2.3.6.tar.gz

tar -xzf completebin-db-v1.2.3.6.tar.gz
```

`SHA-256: 193a0c123b60fccbb48fad133e7994b7f01f85af735b191e2ccb7802794256a4`

### Expected layout

```text
CompleteBin-DB-v1.2.3.6/
├── CheckPoint/
│   └── pretrain_weight_ep127.pth              # 329 MB, epoch-127 pretrained weights
├── data/
│   ├── markersets.ms                          # marker gene sets per domain
│   └── pfam_file.dat                          # Pfam alignments (Stockholm)
└── HMM/
    ├── 40_marker.hmm                          # 40 single-copy marker HMMs
    ├── bac_arc_hmm_model_extended.hmm         # bacterial/archaeal HMM models
    └── get_40marker.pl                        # marker summary script
```

### Point CompleteBin at the database

Either export the path once:

```bash
export CompleteBin_DB=/path/to/CompleteBin-DB-v1.2.3.6
```

or pass it per command with `--db`. The CLI validates that the directory exists
before starting.

To confirm the pretrained weights are actually loaded, check the start of the
log for this line. If it reports `reinitialised 49` instead of
`loaded 49 tensors`, the weights did not load:

```text
--> pretrain_model: loaded 49 tensors, reinitialised 0 (shape/name mismatch): []
```

---

## Quick start

### Full workflow

```bash
completebin \
  --contigs assembly.contigs.fasta \
  --bams sample.sorted.bam \
  --output results/completebin \
  --temp-dir work/completebin \
  --device cuda:0 \
  --db "$CompleteBin_DB"
```

For multi-sample coverage, pass every BAM after `--bams`:

```bash
completebin \
  --contigs coassembly.contigs.fasta \
  --bams sample1.sorted.bam sample2.sorted.bam sample3.sorted.bam \
  --output results/completebin \
  --temp-dir work/completebin \
  --device cuda:0
```

Validate inputs and print the resolved configuration without binning:

```bash
completebin \
  --contigs assembly.contigs.fasta \
  --bams sample.sorted.bam \
  --output results/completebin \
  --temp-dir work/completebin \
  --dry-run
```

### Split CPU/GPU workflow

The temporary directory is resumable, so preparation and clustering can run on
CPU nodes while training runs on a GPU node. Use the **same** temporary
directory, inputs, output directory, and database for all three commands.

```bash
# Stage 1 - data preparation and coverage features (CPU)
completebin -c assembly.contigs.fasta -b sample.sorted.bam \
  -o results/completebin -temp work/completebin \
  --step-num 1 --device cpu --cpu-workers 64

# Stage 2 - model training and embedding generation (GPU)
completebin -c assembly.contigs.fasta -b sample.sorted.bam \
  -o results/completebin -temp work/completebin \
  --step-num 2 --device cuda:0

# Stage 3 - clustering, polishing, dereplication, export (CPU)
completebin -c assembly.contigs.fasta -b sample.sorted.bam \
  -o results/completebin -temp work/completebin \
  --step-num 3 --device cpu --cpu-workers 64
```

Cached artefacts from a completed stage are reused when the same temporary
directory is given again.

### Bin reassembly (optional step 4)

Step 4 reassembles each bin from the read pairs that map to it, in the spirit of
MetaWRAP's `reassemble_bins`, and keeps whichever of the original bin and the two
reassemblies scores best. It needs `spades.py` and `samtools` on `PATH`
(`conda install -c conda-forge -c bioconda spades samtools`). CheckM2 is optional but
recommended for choosing the versions.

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

For every bin with completeness >= 50% and contamination <= 10% in `MetaInfo.tsv`:

1. Read pairs with at least one mate on the bin's contigs are taken from the BAM files
   (an unmapped mate placed next to its partner counts as on the bin), once with a strict
   and once with a permissive limit on the pair's summed edit distance (the NM tags of
   both mates). By default the limits are the median and the 99th percentile of that
   sum on the bins' read pairs, and at least 1 and 4 (MetaWRAP's limits), so they follow
   the error rate of the data. Unlike MetaWRAP, which needs both mates on the bin, pairs
   whose other mate maps to a contig outside the bin are kept: on real metagenomes they
   let SPAdes extend bins into sequence that was not binned.
2. Each read set is assembled with `spades.py --careful`, with the original bin as
   `--untrusted-contigs`. Scaffolds shorter than 1,000 bp are dropped.
3. The three versions are scored, and the one with the highest completeness − 5 ×
   contamination is kept (MetaWRAP's rule, compared at two decimals); ties go to the
   larger N50. With `--reassemble-selector auto` (the default) the scores come from
   CheckM2 when it is found (`--checkm2`, or `checkm2` on `PATH`) and runs, and from
   CompleteBin's SCG evaluation otherwise. On CAMI2 marine test data, the versions
   CheckM2 chose were clearly closer to the best possible choice (judged against the
   reference genomes) than those chosen by the SCG score.

When CheckM2 chose the versions, its estimates for the reassembled bins are optimistic,
so judge the effect of reassembly with another measure. CheckM2 usually lives in its own
conda environment: point `--checkm2` at its executable or `bin` folder, and give
`--checkm2-db` unless its database location is configured (`CHECKM2DB`).

Results go to `<output>/reassembled_bins/`: every bin under its original name (bins
that were not reassembled are copied), a `MetaInfo.tsv` with CompleteBin's SCG values,
and `reassembly_report.tsv` with the read pairs, SCG and CheckM2 completeness and
contamination, size, N50 and contig count of all three versions, and the score that
chose them. Step 4 uses paired-end reads only, and needs the `NM` tag in the BAM
(bowtie2, BWA and minimap2 write it). A BAM that holds mapped reads only loses the
pairs whose other mate is unmapped, so keep unmapped reads in the BAM if you plan to
reassemble.

---

## Command-line options

`completebin --help` is authoritative. Underscore and hyphen spellings are
interchangeable.

| Option | Default | Description |
|---|---:|---|
| `-c`, `--contigs` | required | Input contig FASTA. Alias: `--contig_path`. |
| `-b`, `--bams` | required | One or more coordinate-sorted BAM files. Alias: `--sorted_bams_paths`. |
| `-o`, `--output` | required | Directory for final MAGs and `MetaInfo.tsv`. Alias: `--output_path`. |
| `-temp`, `--temp-dir` | required | Persistent working directory. Alias: `--temp_file_path`. |
| `-db`, `--db` | `CompleteBin_DB` | Database directory. |
| `--device` | `cpu` | Training device, e.g. `cpu` or `cuda:0`. |
| `--cpu-workers` | automatic | Workers for preprocessing, marker-gene calling, and clustering. Default is one third of the available cores plus one. |
| `--batch-size` | `544` | Training batch size. Reduce when GPU memory is short. |
| `--base-epoch` | `35` | Baseline number of training epochs. |
| `--dropout` | `0.15` | Dropout probability during training. |
| `--min-contig-length` | `850` | Initial minimum contig length in bp. Values below 768 are rejected; the effective threshold may be adjusted from input statistics. |
| `--leiden-mode` | `fast` | `fast` uses adaptive early stopping; `accurate` converges fully. |
| `--leiden-seed` | `42` | Random seed for the Leiden optimiser. Independent of the training seed, which is fixed at 2048. |
| `--ensemble-clustering` | `true` | `true` (default) runs the original chain: round-1 grid, round-2 SCG re-clustering, Galah consensus, contig deduplication, round-3 k-means. `false` switches to the improved single-partition scheme (one partition chosen from the round-1 grid, coarse + fine filtering, k-means on the discarded contigs). |
| `--reuse`, `--reuse-contig` | `false` | Ensemble scheme only. `false` (default) runs contig-level deduplication (`contig_level_dedup`), so every contig is in at most one bin; when copies tie on the SCG score, the smaller bin keeps the shared contigs. `true` restores the 1.2.3.6 behaviour (`post_galah_dedup`): after Galah only redundant low-completeness (<90%) containment duplicates are removed, so one contig can stay in several output bins, including near-identical copies of a high-quality genome. Change it only with a fresh `--temp-dir`, because cached clustering results are tied to the setting. |
| `--multik-tokens` | `10` | Token layout of the contrastive model: `9` is the original 9-token layout; `10` (default) uses three whole-contig tokens (k=4/3/5), six segment tokens (k=4 and k=3 per segment) and the taxon token; `14` additionally adds three segment k=5 tokens and one pure-coverage token. |
| `--cpu-dataloader-workers` | `16` | DataLoader worker processes for CPU training. `0` keeps the previous behaviour of loading batches in the main process. |
| `--step-num` | all stages | Run only stage `1`, `2`, `3`, or `4` (bin reassembly, see above). |
| `--reassemble` | `false` | Run step 4 after clustering in a full run. |
| `--reassemble-min-completeness`, `--reassemble-max-contamination` | `50`, `10` | Bins with at least this completeness and at most this contamination are reassembled. |
| `--reassemble-strict-mismatches`, `--reassemble-permissive-mismatches` | auto | Limits on a read pair's summed edit distance (NM of both mates) for the strict and permissive read sets. Default: the median and 99th percentile on the bins' read pairs, at least 1 and 4. |
| `--reassemble-threads`, `--reassemble-memory` | `8`, `24` | Threads and memory limit (GB) per SPAdes run. Runs go in parallel within `--cpu-workers`, and only as many as fit their memory limits in 80% of the available memory. |
| `--reassemble-selector` | `auto` | Score that chooses among the original and the two reassemblies: `checkm2`, `scg` (CompleteBin's SCG evaluation), or `auto` (CheckM2 when it is found and runs, else SCG). |
| `--checkm2`, `--checkm2-db` | `checkm2` on `PATH`, CheckM2's setting | CheckM2 executable (or the `bin` folder of its environment) and its database file (`uniref100.KO.1.dmnd`). |
| `--auto-disable-pretrain` | `true` | Skip the pretrained encoder automatically when input statistics suggest it would hurt. |
| `--pretrain-model-weight` | `<db>/CheckPoint/pretrain_weight_ep127.pth` | Override the pretrained checkpoint. |
| `--low-gap-extra-batches` | `3` | Extra mini-batches of short contigs pulled in when the training length threshold is lowered. |
| `--dry-run` | off | Validate inputs and print the resolved configuration. |
| `--version` | - | Print the version and exit. |

---

## Outputs

```text
results/completebin/
├── CompleteBin_1.fasta
├── CompleteBin_2.fasta
├── ...
└── MetaInfo.tsv
```

- `CompleteBin_<N>.fasta` - one FASTA per recovered MAG.
- `MetaInfo.tsv` - one row per MAG with five tab-separated columns: MAG name,
  the label `SCG_EVAL(Comp,Cont,Quality)`, completeness, contamination, and the
  quality category. Completeness and contamination are estimated from
  single-copy marker genes.

Quality categories follow the usual MIMAG convention: high quality means
completeness >= 90% with contamination <= 5%, medium quality means completeness
>= 50% with contamination <= 10%.

The temporary directory keeps coverage profiles, training features, embeddings,
marker-gene calls, and clustering intermediates. Keep it while resuming a split
run or investigating an intermediate result, and delete it once the run is
finished.

---

## Python API

The CLI is a thin wrapper around `binning_with_all_steps`:

```python
from CompleteBin.Binning_steps import binning_with_all_steps

binning_with_all_steps(
    contig_file_path="assembly.contigs.fasta",
    sorted_bam_file_list=["sample.sorted.bam"],
    temp_file_folder_path="work/completebin",
    bin_output_folder_path="results/completebin",
    db_folder_path="/path/to/CompleteBin-DB-v1.2.3.6",
    training_device="cuda:0",
)
```

The docstring covers the full parameter set, including the split-workflow
`step_num`, training hyperparameters, and clustering switches.

---

## Environment variables

| Variable | Meaning |
|---|---|
| `CompleteBin_DB` | Default database directory, used when `--db` is omitted. |

---

## What's new in 1.2.3.8

Changes relative to 1.2.3.7 (public commit d53eaf0). Binning results are
unchanged: the clustering and deduplication code is the same as in 1.2.3.7.
Bin reassembly is new and off by default.

- **Optional bin reassembly (step 4).** `--step-num 4`, or `--reassemble true`
  with a full run, reassembles every bin with completeness >= 50% and
  contamination <= 10% from the read pairs with a mate on it (a strict and a
  permissive set, split by the pair's summed edit distance with limits taken
  from the data) using `spades.py --careful`, and keeps the best of the
  original and the two reassemblies. Versions are scored with CheckM2 when it is
  available (`--checkm2`, `--checkm2-db`, `--reassemble-selector`) and with
  CompleteBin's SCG evaluation otherwise. Needs `spades.py` and `samtools`, now
  listed as optional in `completebin-conda-env.yml`. See
  [Bin reassembly](#bin-reassembly-optional-step-4).
- **The `--reuse` setting is checked before cached clustering results are
  reused.** Round-1 and round-2 clustering results in the temporary directory
  now record the `--reuse` setting they were made with
  (`clustering_settings.json` in `first_clustering_bins` and
  `second_clustering_bins`). A rerun on the same `--temp-dir` with the other
  setting stops with an error. Before, it silently reused the old bins: a
  1.2.3.6 temporary directory, whose bins share contigs, rerun with the default
  `--reuse false` would still give bins with shared contigs. Results cached by
  1.2.3.7 or older have no settings file. Their setting is inferred from the
  bins (contigs shared between bins mean `true`, disjoint bins mean `false`) and
  then recorded. The check takes about one second on the largest samples
  tested.
- **Option aliases.** `--reuse-contig` and `--reuse_contig` are accepted as
  aliases of `--reuse`.
- **Logging.** The log states whether contig reuse is on. `--dry-run` prints
  `reuse_contig` and notes when the setting is ignored
  (`--ensemble-clustering false`).
- **Python API defaults.** `clustering_and_dereplication` and
  `process_galah_with_SCGs` now default to `reuse_contig=False`, like the CLI
  and `binning_with_all_steps`. This matters only when these functions are
  called directly.
- **Dependency files.**
  - `completebin-conda-env.yml` now works with the documented
    `conda env create -f completebin-conda-env.yml`. It did not name the
    environment, so conda stopped with "The environment file(s) do not specify
    a name or prefix"; it now creates `completebin`. It uses only conda-forge
    and bioconda, pins perl to 5.44.0 because conda-forge has no perl 5.34.0,
    and pins setuptools to 80.9.0, whose `pkg_resources` scikit-learn 0.23.2
    imports.
  - `packaging` 24.2 is a pinned dependency (`completebin-pip-deps`, the
    environment file and the `full` extra). faiss-cpu 1.8.0 imports it without
    declaring it, so `import faiss` worked only after scikit-learn had imported
    setuptools' `pkg_resources`.
  - `completebin-pip-deps` is also installed by `pip install .` and editable
    installs. Before, only the conda package provided it, although the
    dependency check tells users to run it.
  - The README's command for a specific PyTorch build,
    `completebin-pip-deps --index-url https://download.pytorch.org/whl/cu128`,
    failed because the other pip-side packages are not on the PyTorch index.
    Install torch from that index first, then run `completebin-pip-deps`.
  - The README describes building the environment from a clone with
    `completebin-conda-env.yml`, which the dependency check already suggests.
  - The `full` extra (`pip install .[full]`) includes pandas, like the
    environment file.
  - `requirements.txt` removed. It was left over from older versions, no
    installation step in this README used it, and it listed only minimum
    versions (and not numpy, scipy, scikit-learn or tqdm), so
    `pip install -r requirements.txt` gave an environment that was never
    tested. Install with conda as described in [Installation](#installation);
    `completebin-conda-env.yml` lists the exact version of every dependency.

---

## What's new in 1.2.3.7

- **Multi-k token layout (`--multik-tokens {9,10,14}`, default `10`).** The
  contrastive model now builds its tokens from segment-level composition:
  three whole-contig tokens (k=4/3/5) and six segment tokens (each of the
  three segments carries its own k=4 and k=3 composition), followed by the
  taxon token (`10`). `14` additionally adds three segment k=5 tokens and one
  pure-coverage token; `9` keeps the original 9-token layout of 1.2.3.6. New
  module `CompleteBin/DataProcess/multik_features.py`; the model adds learned
  token pooling and a per-layer residual (`multik_pool`, `multik_alpha`).
- **CPU DataLoader workers (`--cpu-dataloader-workers`, default `16`).** CPU
  training now loads batches with 16 worker processes by default; `0` keeps
  the previous single-process loading.
- **Deduplication switch (`--reuse`, default `false`).** `false` uses
  `contig_level_dedup`, so each contig belongs to at most one bin; `true` runs
  `post_galah_dedup`, which only removes redundant low-completeness containment
  duplicates (contigs may still be shared across bins).
- **Deterministic ordering.** The `os.listdir` calls that feed clustering and
  dereplication output are sorted before use (the round-2 method list is
  sorted before it is shuffled), so the same seed and inputs give the same
  partition.
- **Tie-break in contig deduplication.** When two bins have the same SCG
  score, the bin with the smaller current total length claims its contigs
  first; equal score and length keep the sorted filename order.
- **Distribution.** `conda install -c csbhzou -c conda-forge -c bioconda
  "completebin=1.2.3.7=py_1"` is the supported install path, with 13 conda
  dependencies (`python >=3.9,<3.10` plus 12 exact pins) and the companion
  `completebin-pip-deps` command for the five pip-side packages. `py_1` fixes
  `py_0`'s `python ==3.9.25` pin, which only Anaconda's `defaults` channel
  could satisfy (issue #1). The reference database is unchanged
  (`CompleteBin-DB-v1.2.3.6`).

---
## Citation

> Zou B, Zhang Z, Wang X, Tao R, Gu N, Kristiansen K, Li S, Han M, Zhang L.
> CompleteBin: A transformer-based framework unlocks microbial dark matter
> through improved short contig binning. *bioRxiv* 2025.04.20.649691 (2025).
> https://doi.org/10.1101/2025.04.20.649691

```bibtex
@article{Zou2025CompleteBin,
  author  = {Zou, Bohao and Zhang, Zhenmiao and Wang, Xiaohan and Tao, Rong and
             Gu, Nianzhen and Kristiansen, Karsten and Li, ShuaiCheng and
             Han, Mo and Zhang, Lu},
  title   = {CompleteBin: A transformer-based framework unlocks microbial dark
             matter through improved short contig binning},
  journal = {bioRxiv},
  year    = {2025},
  doi     = {10.1101/2025.04.20.649691},
  url     = {https://doi.org/10.1101/2025.04.20.649691}
}
```

This is a preprint; the citation will be updated when the peer-reviewed
version is published.


---

## License

MIT. See `LICENSE`.
