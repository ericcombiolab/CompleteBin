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
- **License:** MITNC-1.0 (MIT + NO CLAUDE, source-available)

---

## Installation

### Option A: install from conda (recommended)

CompleteBin 1.2.3.8 is published on **anaconda.org as `csbhzou/completebin`**, so
a single `conda create` brings the code, the runtime stack, the bioinformatics
programs and the step-4 reassembly tools (SPAdes and samtools).

```bash
conda create -n completebin \
  -c csbhzou -c conda-forge -c bioconda \
  "completebin=1.2.3.8=py_0"

conda activate completebin      # required: the launcher resolves "python" from PATH
completebin --version           # CompleteBin v1.2.3.8
```

To add it to an environment you already use:

```bash
conda install -c csbhzou -c conda-forge -c bioconda "completebin=1.2.3.8=py_0"
```

`"completebin=1.2.3.8=py_0"` pins both the version and the build; `py_0` is the
first build of 1.2.3.8 and includes the 1.2.3.7 build `py_2` SCG tie-rule and
deduplication fixes and `seed_dataloader_workers=True`. The package requires
`python >=3.9,<3.10`; the three channels above are enough (`defaults` is not
needed):

| Channel | Provides |
|---|---|
| `csbhzou` | `completebin` itself |
| `conda-forge` | python 3.9, numpy, pandas, scipy, scikit-learn, pysam, hnswlib, tqdm, setuptools, perl and their dependencies |
| `bioconda` | prodigal, hmmer, FragGeneScan, galah, skani, spades and samtools |

Six pip-side packages have no Python 3.9 conda build (or are installed on the
pip side), so run the companion command once:

```bash
completebin-pip-deps
```

| Package | Version | Why not conda |
|---|---:|---|
| `torch` | `2.8.0` | conda-forge builds PyTorch >= 2.8 only for Python >= 3.10 |
| `python-igraph` | `1.0.0` | no cp39 conda build |
| `leidenalg` | `0.12.0` | no cp39 conda build |
| `psutil` | `7.2.2` | no cp39 conda build |
| `faiss-cpu` | `1.8.0` | no cp39 conda build |
| `packaging` | `24.2` | imported by faiss-cpu 1.8.0 without declaring it |

For a specific PyTorch build, forward pip arguments:

```bash
completebin-pip-deps --index-url https://download.pytorch.org/whl/cu128   # CUDA 12.8
completebin-pip-deps --index-url https://download.pytorch.org/whl/cpu     # CPU only
```

`completebin --help`, `--version` and `--dry-run` work even before this step;
the dependency check runs when binning starts and prints the missing packages
and the command to install them (`conda install ...` or
`completebin-pip-deps`).

### Option B: install from a clone

The repository also contains `completebin-conda-env.yml`, which pins every
dependency to the version this release was tested with. Conda installs Python
3.9, the scientific Python packages and the bioinformatics programs from
conda-forge and bioconda; pip installs PyTorch and the graph libraries (and
packaging), which have no conda build for Python 3.9.

**Create the environment**

```bash
git clone https://github.com/ericcombiolab/CompleteBin-dev.git
cd CompleteBin-dev
conda env create -f completebin-conda-env.yml   # creates the environment "completebin"
conda activate completebin
```

Add `-n <name>` to `conda env create` for another environment name. The file
uses only the conda-forge and bioconda channels; Anaconda's `defaults` channel
is not needed.

| Installed by | Packages |
|---|---|
| conda | python 3.9, numpy, pandas, scipy, scikit-learn, pysam, hnswlib, tqdm, setuptools, perl; prodigal, hmmer, FragGeneScan, galah, skani; spades and samtools for the optional bin reassembly |
| pip | torch, python-igraph, leidenalg, psutil and faiss-cpu, which have no conda build for Python 3.9 at these versions, and packaging, which faiss-cpu needs |

**Install CompleteBin**

```bash
pip install --no-deps .        # in the clone, with the environment active
completebin --version          # CompleteBin v1.2.3.8
```

`--no-deps` keeps pip from changing the versions that the environment pins.

PyTorch comes from PyPI, whose torch 2.8.0 for Linux is built with CUDA 12.8
and also runs on CPU. To replace it with the smaller CPU-only build:

```bash
pip install --force-reinstall --no-deps torch==2.8.0 \
  --index-url https://download.pytorch.org/whl/cpu
```

`completebin --help`, `--version` and `--dry-run` work even when a dependency
is missing. The dependency check runs when binning starts, and it prints the
command that installs whatever is missing: `conda install ...` for conda
packages, `completebin-pip-deps` for the pip packages.

### 3. Download the database

The database (322 MB) is not part of this repository and changes far less often
than the code. Download it once from Google Drive:
<https://drive.google.com/file/d/1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE/view?usp=sharing>

```bash
wget -O completebin-db-v1.2.3.6.tar.gz \
  "https://drive.usercontent.google.com/download?id=1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE&export=download&confirm=t"
sha256sum completebin-db-v1.2.3.6.tar.gz   # 193a0c123b60fccbb48fad133e7994b7f01f85af735b191e2ccb7802794256a4
tar -xzf completebin-db-v1.2.3.6.tar.gz
export CompleteBin_DB=$PWD/CompleteBin-DB-v1.2.3.6
```

`gdown 1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE -O completebin-db-v1.2.3.6.tar.gz`
works as well (`pip install gdown`). Always check the checksum: a download that
fetched Google Drive's confirmation page instead of the file is a few kilobytes
of HTML, and `sha256sum` catches it.

Add the `export` line to `~/.bashrc` to make it permanent, or pass `--db` per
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
pretrained weights. **The database is not part of this repository**: the
pretrained checkpoint alone is 329 MB, and the database changes far less often
than the code. It is published as a separate tarball on Google Drive.

### Download and unpack

Hosted on Google Drive:
<https://drive.google.com/file/d/1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE/view?usp=sharing>

```bash
# completebin-db-v1.2.3.6.tar.gz, 307 MiB (322 MB)
wget -O completebin-db-v1.2.3.6.tar.gz \
  "https://drive.usercontent.google.com/download?id=1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE&export=download&confirm=t"

# or: pip install gdown; gdown 1kNFsv-DVWcdjOu3WF2mFZBDAWwucsTJE -O completebin-db-v1.2.3.6.tar.gz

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

Step 4 reassembles the bins of a finished run from the read pairs that map to
them, in the spirit of MetaWRAP's `reassemble_bins`, and keeps for each bin the
best of the original and two SPAdes reassemblies. It is off by default.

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

It needs `spades.py` and `samtools` on `PATH`, paired-end reads with the `NM`
tag in the BAM files (keep unmapped reads in them), and preferably CheckM2 to
choose the versions. The bins go to `<output>/reassembled_bins/`.
[docs/reassembly.md](docs/reassembly.md) describes how reads are recruited, how
the version is chosen, the output files, and results on test data.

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
| `--reuse`, `--reuse-contig` | `false` | Ensemble scheme only. `false` (default) runs contig-level deduplication (`contig_level_dedup`), so every contig is in at most one bin; ties follow the shared SCG tie rule (`score -> -cont_eff -> comp -> -size -> N50 -> filename`). `true` runs `post_galah_dedup`, which considers all bins (`completeness <= 100%`, length >= 0 bp), merges bins with skani mutual containment >= 97.8%, keeps the best by the shared tie rule and rewrites `MetaInfo.tsv`; one contig can stay in several output bins. Change it only with a fresh `--temp-dir`, because cached clustering results are tied to the setting. |
| `--multik-tokens` | `10` | Token layout of the contrastive model: `9` is the original 9-token layout; `10` (default) uses three whole-contig tokens (k=4/3/5), six segment tokens (k=4 and k=3 per segment) and the taxon token; `14` additionally adds three segment k=5 tokens and one pure-coverage token. |
| `--cpu-dataloader-workers` | `16` | DataLoader worker processes for CPU training. `0` keeps the previous behaviour of loading batches in the main process. |
| `--step-num` | all stages | Run only stage `1`, `2`, `3`, or `4` (bin reassembly, see [docs/reassembly.md](docs/reassembly.md)). |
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

`binning_with_all_steps` runs steps 1-3 and `reassemble_bins` runs the optional
step 4. The CLI is a thin wrapper around these two functions:

```python
from CompleteBin.Binning_steps import binning_with_all_steps
from CompleteBin.Reassembly import reassemble_bins

if __name__ == "__main__":  # required in a script, see below
    # steps 1-3
    binning_with_all_steps(
        contig_file_path="assembly.contigs.fasta",
        sorted_bam_file_list=["sample.sorted.bam"],
        temp_file_folder_path="work/completebin",
        bin_output_folder_path="results/completebin",
        db_folder_path="/path/to/CompleteBin-DB-v1.2.3.6",
        training_device="cuda:0",
    )

    # step 4 (optional), writes results/completebin/reassembled_bins/
    reassemble_bins(
        bin_folder="results/completebin",
        bam_paths=["sample.sorted.bam"],
        temp_folder="work/completebin",
        db_folder_path="/path/to/CompleteBin-DB-v1.2.3.6",
        checkm2_path="/path/to/checkm2_env/bin",
        checkm2_db="/path/to/CheckM2_database/uniref100.KO.1.dmnd",
    )
```

Keep the `if __name__ == "__main__":` line. CompleteBin starts worker processes
with Python's `spawn` method, which imports the script again in every worker;
without that line the script hangs.

`step_num=1`, `2` or `3` runs a single step, as in the
[split CPU/GPU workflow](#split-cpugpu-workflow). The docstrings of the two
functions cover all parameters, and [docs/reassembly.md](docs/reassembly.md)
lists what step 4 needs.

---

## Environment variables

| Variable | Meaning |
|---|---|
| `CompleteBin_DB` | Default database directory, used when `--db` is omitted. |

---

## Changelog

The changes in each version are listed in [CHANGELOG.md](CHANGELOG.md).
1.2.3.8 adds optional bin reassembly (step 4), checks the `--reuse` setting
before cached clustering results are reused, fixes the dependency files, and
is published on anaconda.org (`completebin=1.2.3.8=py_0`) as well as
installable from a clone with `completebin-conda-env.yml`. It also ports the
1.2.3.7 build `py_2` SCG tie-rule, deterministic Galah input order and
`post_galah_dedup` fixes, and keeps `seed_dataloader_workers=True` to match
`py_2` training randomness; see [CHANGELOG.md](CHANGELOG.md).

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

MIT + NO CLAUDE License (MITNC-1.0, SPDX `LicenseRef-MITNC-1.0`): MIT-style
permissions for everyone except Anthropic, PBC, its affiliates, and systems
acting for them; all rights are reserved against those excluded parties. This
is a source-available custom license, not an OSI-approved open-source license.
See `LICENSE`; the license text follows
[the-shop/mitnc](https://github.com/the-shop/mitnc) with the copyright line
changed to this project.
