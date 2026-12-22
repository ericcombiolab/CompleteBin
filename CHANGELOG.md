# Changelog

Changes in each CompleteBin version, newest first. Installation and usage are
described in the [README](README.md).

## 1.2.3.8

Changes relative to 1.2.3.7 (public commit d53eaf0). This tree also ports the
1.2.3.7 build `py_2` clustering/deduplication fixes (see below); compared with
the earlier 1.2.3.8 development snapshot, those changes alter tie-breaking and
Galah input order, so binning results are expected to follow the `py_2` rule
instead of the old path-based tie-break. On CAMI2 marine sample 1 (MEGAHIT),
step 3 run from scratch gave the same 69 bins with the same quality values as
1.2.3.7 `py_2`; only the bin numbers differed. The non-deduplication 1.2.3.8
changes (optional bin reassembly, cached-setting checks, dependency fixes) are
unchanged. Bin reassembly is new and off by default.

- **Ported from 1.2.3.7 build `py_2`.**
  - SCG tie rule: `score -> effective contamination (cont < 1% treated as 0) ->
    completeness -> total size (shorter first) -> N50 (larger first) -> path`,
    shared by Galah representative selection, `contig_level_dedup` (with natural
    filename fallback) and `post_galah_dedup`. The SHA1 metadata hash and the old
    `(score, path)` fallback are gone; missing `size`/`N50` metadata is an
    error. `getScore` is unchanged. `prefer_longer` keeps its evidence checks
    and tries longer candidates first, then higher N50.
  - `run_galah` writes the candidate list in natural order, overwrites
    `files_path.txt`, checks Galah's exit status and re-runs when `clusters.tsv`
    is missing or empty.
  - `post_galah_dedup` uses all bins (`completeness = 100`,
    `mag_length_threshold = 0`), keeps the best bin by the shared tie rule,
    rewrites `MetaInfo.tsv` to match remaining FASTAs, logs removed bins and
    raises on skani failure; docs use the 97.8% containment threshold.
  - `SelfSupervisedMethodsTrainer`'s `seed_dataloader_workers` default is
    `True` (as in 1.2.3.7 `py_2`), so NumPy/Python RNG is seeded in every
    DataLoader worker and step-2 training randomness matches `py_2`.
  - License: MIT + NO CLAUDE License (MITNC-1.0, `LicenseRef-MITNC-1.0`, see
    `LICENSE`).
- **Conda distribution.** Published as `completebin=1.2.3.8=py_0` on
  anaconda.org `csbhzou/completebin`; the package declares the full conda side
  of `completebin-conda-env.yml` (including `pandas`, `setuptools`, `perl`,
  `spades` and `samtools`), and `completebin-pip-deps` installs the six pip-side
  packages (including `packaging==24.2`).

- **Optional bin reassembly (step 4).** `--step-num 4`, or `--reassemble true`
  with a full run, reassembles every bin with completeness >= 50% and
  contamination <= 10% from the read pairs with a mate on it (a strict and a
  permissive set, split by the pair's summed edit distance with limits taken
  from the data) using `spades.py --careful`, and keeps the best of the
  original and the two reassemblies. Versions are scored with CheckM2 when it is
  available (`--checkm2`, `--checkm2-db`, `--reassemble-selector`) and with
  CompleteBin's SCG evaluation otherwise. Needs `spades.py` and `samtools`, now
  listed as optional in `completebin-conda-env.yml`. See
  [docs/reassembly.md](docs/reassembly.md).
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
- **Python API.**
  - Step 4 is a separate function, `CompleteBin.Reassembly.reassemble_bins`.
    `binning_with_all_steps` covers steps 1-3 and now raises `ValueError` when
    `step_num` is not 1, 2, 3 or `None`. Before, any other value, such as 4,
    ran steps 1-3 again and overwrote the bins.
  - `binning_with_all_steps` creates missing folders at the start, including
    parent folders: the temporary folder always, the output folder when step 3
    is to run. Before, a missing parent folder was an error, and for the output
    folder the error came only at the end of step 3.
  - The README example runs under `if __name__ == "__main__":`. Without that
    line it hung when run as a script, because the worker processes import the
    script again. The docstring now describes all parameters.
  - `clustering_and_dereplication` and `process_galah_with_SCGs` now default to
    `reuse_contig=False`, like the CLI and `binning_with_all_steps`. This
    matters only when these functions are called directly.
- **Installation.** CompleteBin is installed from a clone of this repository
  into an environment built from `completebin-conda-env.yml`, instead of from a
  conda channel; see [Installation](README.md#installation). Two commands of
  the old instructions failed:
  `completebin-pip-deps --index-url https://download.pytorch.org/whl/cu128`,
  because the other pip-side packages are not on the PyTorch index (the README
  now shows how to switch to the CPU-only PyTorch build), and the direct Google
  Drive URL of the database, which returns an HTML page instead of the file.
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
  - The `full` extra (`pip install .[full]`) includes pandas, like the
    environment file.
  - `requirements.txt` removed. It was left over from older versions, no
    installation step in the README used it, and it listed only minimum
    versions (and not numpy, scipy, scikit-learn or tqdm), so
    `pip install -r requirements.txt` gave an environment that was never
    tested. Install with conda as described under
    [Installation](README.md#installation); `completebin-conda-env.yml`
    lists the exact version of every dependency.
- **Documentation.** The version history moved from the README to this
  file, and bin reassembly is described in
  [docs/reassembly.md](docs/reassembly.md).

## 1.2.3.7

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
