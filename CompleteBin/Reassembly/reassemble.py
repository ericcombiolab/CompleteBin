"""CompleteBin step 4: reassemble selected bins and keep the best version of each."""

import json
import os
import shutil
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Dict, List, Optional

import psutil

from CompleteBin.IO import readFasta, readMetaInfo
from CompleteBin.logger import get_logger
from CompleteBin.Reassembly.assemble import assemble_bin, assembly_path
from CompleteBin.Reassembly.checkm2 import find_checkm2, run_checkm2
from CompleteBin.Reassembly.evaluate import evaluate_fastas, quality_state, selection_score
from CompleteBin.Reassembly.recruit import MODES, RULE, estimate_pair_nm_limits, recruit_read_pairs

logger = get_logger()

VERSIONS = ("original",) + MODES
SELECTORS = ("auto", "checkm2", "scg")
_REPORT_FIELDS = ("pairs", "comp", "cont", "state", "score", "size", "n50", "contigs")


def reassemble_bins(
    bin_folder: str,
    bam_paths: List[str],
    temp_folder: str,
    db_folder_path: str,
    output_folder: Optional[str] = None,
    cpu_workers: Optional[int] = None,
    min_completeness: float = 50.0,
    max_contamination: float = 10.0,
    strict_nm: Optional[int] = None,
    permissive_nm: Optional[int] = None,
    min_contig_length: int = 1000,
    threads_per_assembly: int = 8,
    memory_gb_per_assembly: int = 24,
    selector: str = "auto",
    checkm2_path: Optional[str] = None,
    checkm2_db: Optional[str] = None,
    remove_temp_files: bool = True,
) -> str:
    """Reassemble the bins of a finished CompleteBin run and keep the best version of each.

    Args:
        bin_folder: CompleteBin output folder (``CompleteBin_*.fasta`` and ``MetaInfo.tsv``).
        bam_paths: The coordinate-sorted BAM files the bins were made from.
        temp_folder: CompleteBin temporary folder; work files go to ``<temp>/reassembly``.
        db_folder_path: CompleteBin database folder (marker sets and HMMs for scoring).
        output_folder: Where the final bin set goes. Default ``<bin_folder>/reassembled_bins``.
        cpu_workers: CPUs to use. Default: one third of the cores plus one.
        min_completeness, max_contamination: Bins are reassembled when ``MetaInfo.tsv``
            reports completeness >= ``min_completeness`` and contamination <= ``max_contamination``.
            Other bins are copied unchanged.
        strict_nm, permissive_nm: Limits on a read pair's summed edit distance (the NM tags
            of both mates) for the strict and permissive read sets. ``None`` estimates them
            from the reads (``recruit.estimate_pair_nm_limits``: median and 99th percentile,
            at least 1 and 4).
        min_contig_length: Reassembled scaffolds shorter than this are dropped.
        threads_per_assembly, memory_gb_per_assembly: Resources of each SPAdes run; as many
            runs go in parallel as ``cpu_workers`` and the available memory allow. SPAdes
            peaked at 14 GB on CAMI2 marine bins and at 3 GB on real gut and freshwater bins.
        selector: How the original and the reassemblies are scored: ``"checkm2"`` with
            CheckM2, ``"scg"`` with CompleteBin's SCG evaluation, ``"auto"`` with CheckM2 when
            it can be found and run, else SCG. The version with the highest completeness -
            5 x contamination (at two decimals) is kept; ties go to the larger N50.
        checkm2_path: CheckM2 executable, or the ``bin`` folder of its environment.
            Default: ``checkm2`` on PATH.
        checkm2_db: CheckM2 DIAMOND database (``uniref100.KO.1.dmnd``). Default: the
            location CheckM2 was configured with.
        remove_temp_files: Delete the recruited reads and the scoring files at the end.

    The output folder holds every bin under its original file name, a ``MetaInfo.tsv`` in
    the usual format (SCG values), and ``reassembly_report.tsv`` with the SCG and, when it
    ran, CheckM2 scores of all versions. Returns the output folder.
    """
    if selector not in SELECTORS:
        raise ValueError(f"selector must be one of {SELECTORS}, not {selector!r}")
    t_start = time.time()
    output_folder = output_folder or os.path.join(bin_folder, "reassembled_bins")
    cpu_workers = cpu_workers or psutil.cpu_count() // 3 + 1
    threads = max(1, min(threads_per_assembly, cpu_workers))
    for tool in ("spades.py", "samtools"):
        if shutil.which(tool) is None:
            raise RuntimeError(f"{tool} is not on PATH. Install it with: "
                               f"conda install -c conda-forge -c bioconda spades samtools")
    checkm2_exe = None
    if selector != "scg":
        checkm2_exe = find_checkm2(checkm2_path)
        if checkm2_exe is None:
            where = checkm2_path or "checkm2 on PATH"
            if selector == "checkm2":
                raise RuntimeError(f"CheckM2 not found ({where}). Give its executable with "
                                   f"--checkm2, or choose versions by SCG (--reassemble-selector scg).")
            logger.info(f"--> Reassembly: CheckM2 not found ({where}); versions will be chosen "
                        f"by CompleteBin's SCG score.")

    meta, _, _, _ = readMetaInfo(os.path.join(bin_folder, "MetaInfo.tsv"), 2, 3)
    selected = [f for f, (comp, cont, _) in meta.items()
                if comp >= min_completeness and cont <= max_contamination]
    bin_names = [os.path.splitext(f)[0] for f in selected]
    contig2bins: Dict[str, List[str]] = {}
    for f, b in zip(selected, bin_names):
        for header in readFasta(os.path.join(bin_folder, f)):
            # readFasta keys are whole header lines (">name ..."); BAM references are bare names.
            contig = header.lstrip(">").split()[0]
            contig2bins.setdefault(contig, []).append(b)
    logger.info(f"--> Reassembly: {len(selected)} of {len(meta)} bins selected "
                f"(completeness >= {min_completeness}, contamination <= {max_contamination}).")
    if not selected:
        logger.info("--> Reassembly: nothing to reassemble.")

    if selected and (strict_nm is None or permissive_nm is None):
        est_strict, est_permissive, summary = estimate_pair_nm_limits(bam_paths, list(contig2bins))
        logger.info(f"--> Reassembly: summed NM of {summary.get('sampled', 0)} sampled read pairs: "
                    f"median {summary.get('median')}, 90th percentile {summary.get('q90')}, "
                    f"99th percentile {summary.get('q99')}.")
        strict_nm = est_strict if strict_nm is None else strict_nm
        # When only one limit is given, keep the estimated other one consistent with it.
        permissive_nm = max(est_permissive, strict_nm) if permissive_nm is None else permissive_nm
        strict_nm = min(strict_nm, permissive_nm)
    if selected and permissive_nm < strict_nm:
        raise ValueError(f"permissive_nm ({permissive_nm}) must be >= strict_nm ({strict_nm})")

    work = os.path.join(temp_folder, "reassembly")
    reads_folder = os.path.join(work, "reads")
    asm_folder = os.path.join(work, "assemblies")
    os.makedirs(work, exist_ok=True)
    counts: Dict[str, Dict[str, int]] = {}
    results: Dict[tuple, Optional[str]] = {}
    if selected:
        logger.info(f"--> Reassembly: read sets keep pairs with a mate on the bin and a summed NM "
                    f"<= {strict_nm} (strict) or <= {permissive_nm} (permissive).")
        counts = _recruit_or_reuse(work, reads_folder, asm_folder, bam_paths, contig2bins, bin_names,
                                   strict_nm, permissive_nm, min_contig_length, threads)
        results = _assemble_all(bin_folder, reads_folder, asm_folder, bin_names, counts, cpu_workers,
                                threads, memory_gb_per_assembly, min_contig_length)

    candidates = {}
    for f, b in zip(selected, bin_names):
        candidates[f"{b}.original"] = os.path.join(bin_folder, f)
        for mode in MODES:
            if results.get((b, mode)):
                candidates[f"{b}.{mode}"] = results[(b, mode)]
    scores = evaluate_fastas(candidates, os.path.join(work, "evaluation"), db_folder_path,
                             cpu_workers) if candidates else {}
    cm2 = {}
    if candidates and checkm2_exe:
        cm2 = _checkm2_scores(candidates, os.path.join(work, "checkm2"), cpu_workers, selector,
                              checkm2_exe, checkm2_db)
    selected_by = "CheckM2" if cm2 else "SCG"
    n50s = {k: s["n50"] for k, s in scores.items()}
    chosen = {b: choose_version(b, cm2 or scores, n50s) for b in bin_names}

    _write_outputs(output_folder, bin_folder, meta, chosen, candidates, scores, cm2, counts, selected_by)
    if remove_temp_files:
        shutil.rmtree(reads_folder, ignore_errors=True)
        shutil.rmtree(os.path.join(work, "evaluation"), ignore_errors=True)
        if cm2 or not checkm2_exe:
            # When CheckM2 failed, keep its folder: the warning points to the log in it.
            shutil.rmtree(os.path.join(work, "checkm2"), ignore_errors=True)

    n_by_version = {v: sum(1 for c in chosen.values() if c == v) for v in VERSIONS}
    logger.info(f"--> Reassembly: versions chosen by the {selected_by} score: kept "
                f"{n_by_version['strict']} strict, {n_by_version['permissive']} permissive and "
                f"{n_by_version['original']} original versions.")
    for name, values in (("SCG", scores), ("CheckM2", cm2)):
        if values:
            before = _tier_counts(values, [f"{b}.original" for b in bin_names])
            after = _tier_counts(values, [f"{b}.{chosen[b]}" for b in bin_names])
            note = ("; optimistic, because CheckM2 also chose the versions"
                    if name == selected_by == "CheckM2" else "")
            logger.info(f"--> Reassembly: reassembled bins by {name}: HQ {before[0]} -> {after[0]}, "
                        f"MQ {before[1]} -> {after[1]}{note}.")
    logger.info(f"--> Reassembly finished in {time.time() - t_start:.0f} s; bins in {output_folder}.")
    return output_folder


def choose_version(bin_name: str, values: Dict[str, dict], n50s: Dict[str, int]) -> str:
    """Return the version of ``bin_name`` with the highest completeness - 5 x contamination.

    Values are compared at two decimals, the precision CheckM2 reports, so versions the
    evaluator cannot tell apart tie. Ties go to the larger N50, as in MetaWRAP; a full tie
    keeps the first of original, strict, permissive. Missing versions are skipped.
    """
    best, best_rank = "original", None
    for v in VERSIONS:
        key = f"{bin_name}.{v}"
        if key not in values:
            continue
        comp, cont = round(values[key]["comp"], 2), round(values[key]["cont"], 2)
        rank = (round(selection_score(comp, cont), 2), n50s.get(key, 0))
        if best_rank is None or rank > best_rank:
            best, best_rank = v, rank
    return best


def _checkm2_scores(candidates, work_folder, threads, selector, executable, database):
    """CheckM2 scores of every candidate, or {} (choose by SCG) when it fails in auto mode."""
    t = time.time()
    try:
        cm2 = run_checkm2(candidates, work_folder, threads, executable, database)
    except RuntimeError as e:
        if selector == "checkm2":
            raise
        logger.warning(f"--> Reassembly: {e}; choosing versions by CompleteBin's SCG score instead.")
        return {}
    logger.info(f"--> Reassembly: CheckM2 ({executable}) scored {len(cm2)} versions in "
                f"{time.time() - t:.0f} s.")
    return cm2


def _recruit_or_reuse(work, reads_folder, asm_folder, bam_paths, contig2bins, bin_names,
                      strict_nm, permissive_nm, min_contig_length, threads):
    """Recruit reads unless an earlier run with the same settings already did."""
    settings = {"rule": RULE, "bins": bin_names, "bams": [os.path.abspath(p) for p in bam_paths],
                "strict_nm": strict_nm, "permissive_nm": permissive_nm,
                "min_contig_length": min_contig_length}
    record = os.path.join(work, "recruitment.json")
    saved = None
    if os.path.exists(record):
        with open(record) as fh:
            saved = json.load(fh)
    if saved is None or saved.get("settings") != settings:
        # Assemblies from other settings are stale.
        shutil.rmtree(asm_folder, ignore_errors=True)
        shutil.rmtree(reads_folder, ignore_errors=True)
    else:
        counts = saved["counts"]
        pending = [(b, m) for b in bin_names for m in MODES if counts[b][m] > 0
                   and not os.path.exists(assembly_path(asm_folder, b, m))
                   and not os.path.exists(assembly_path(asm_folder, b, m) + ".failed")]
        if not pending or os.path.isdir(reads_folder):
            logger.info("--> Reassembly: reusing reads recruited by an earlier run.")
            return counts
    shutil.rmtree(reads_folder, ignore_errors=True)
    if os.path.exists(record):
        # Invalidate the old record first, so an interrupted recruitment is never mistaken for a finished one.
        os.remove(record)
    t = time.time()
    counts = recruit_read_pairs(bam_paths, contig2bins, reads_folder, strict_nm, permissive_nm, threads)
    with open(record, "w") as fh:
        json.dump({"settings": settings, "counts": counts}, fh)
    logger.info(f"--> Reassembly: read recruitment took {time.time() - t:.0f} s.")
    return counts


def _assemble_all(bin_folder, reads_folder, asm_folder, bin_names, counts, cpu_workers,
                  threads, memory_gb, min_contig_length):
    os.makedirs(asm_folder, exist_ok=True)
    jobs = [(b, m, counts[b][m]) for b in bin_names for m in MODES if counts[b][m] > 0]
    jobs.sort(key=lambda j: -j[2])  # biggest read sets first, so the longest runs do not start last
    avail_gb = psutil.virtual_memory().available / 2 ** 30
    n_parallel = max(1, min(cpu_workers // threads, int(avail_gb * 0.8 // memory_gb), len(jobs)))
    reused = sum(1 for b, m, _ in jobs if os.path.exists(assembly_path(asm_folder, b, m))
                 or os.path.exists(assembly_path(asm_folder, b, m) + ".failed"))
    logger.info(f"--> Reassembly: {len(jobs)} SPAdes runs ({reused} finished by an earlier run), "
                f"{n_parallel} at a time, {threads} threads and {memory_gb} GB each.")
    results = {}
    t = time.time()
    with ThreadPoolExecutor(max_workers=n_parallel) as pool:
        futures = {
            pool.submit(assemble_bin, b, m, reads_folder, os.path.join(bin_folder, f"{b}.fasta"),
                        asm_folder, threads, memory_gb, min_contig_length): (b, m)
            for b, m, _ in jobs
        }
        for i, fut in enumerate(as_completed(futures), 1):
            results[futures[fut]] = fut.result()
            if i % 10 == 0 or i == len(futures):
                logger.info(f"--> Reassembly: {i}/{len(futures)} SPAdes runs done "
                            f"({time.time() - t:.0f} s).")
    n_failed = sum(1 for r in results.values() if r is None)
    if n_failed:
        logger.warning(f"--> Reassembly: {n_failed} SPAdes runs gave no usable assembly; "
                       f"those bins keep their other versions.")
    return results


def _write_outputs(output_folder, bin_folder, meta, chosen, candidates, scores, cm2, counts, selected_by):
    os.makedirs(output_folder, exist_ok=True)
    with open(os.path.join(output_folder, "MetaInfo.tsv"), "w") as wh:
        for f, (comp, cont, state) in meta.items():
            b = os.path.splitext(f)[0]
            src = os.path.join(bin_folder, f)
            if b in chosen:
                key = f"{b}.{chosen[b]}"
                src = candidates[key]
                comp, cont, state = scores[key]["comp"], scores[key]["cont"], scores[key]["state"]
            shutil.copy(src, os.path.join(output_folder, f))
            wh.write(f"{f}\tSCG_EVAL(Comp,Cont,Quality)\t{comp}\t{cont}\t{state}\n")
    header = (["bin", "chosen", "selected_by"]
              + [f"{v}_{field}" for v in VERSIONS for field in _REPORT_FIELDS]
              + [f"{v}_checkm2_{field}" for v in VERSIONS for field in ("comp", "cont")])
    with open(os.path.join(output_folder, "reassembly_report.tsv"), "w") as wh:
        wh.write("\t".join(header) + "\n")
        for b, best in chosen.items():
            row = [b, best, selected_by]
            for v in VERSIONS:
                s = scores.get(f"{b}.{v}", {})
                pairs = counts.get(b, {}).get(v, "") if v != "original" else ""
                row.append(str(pairs))
                for field in _REPORT_FIELDS[1:]:
                    val = s.get(field, "")
                    row.append(f"{val:.2f}" if isinstance(val, float) else str(val))
            for v in VERSIONS:
                c = cm2.get(f"{b}.{v}", {})
                row += [f"{c['comp']:.2f}", f"{c['cont']:.2f}"] if c else ["", ""]
            wh.write("\t".join(row) + "\n")


def _tier_counts(values, keys):
    states = [quality_state(values[k]["comp"], values[k]["cont"]) for k in keys if k in values]
    return states.count("HighQuality"), states.count("MediumQuality")
