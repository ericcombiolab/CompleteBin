"""Recruit read pairs for bin reassembly from the BAM files CompleteBin was run with.

A read pair goes to every bin on which at least one of its mates lies: the mate's primary
alignment is on one of the bin's contigs, or the mate is unmapped and placed at its
partner's position (aligners place a pair's unmapped mate there). The pair's edit distance
is the sum of the NM tags of its mapped mates, including a mate that maps outside the bin.
Pairs with a summed NM <= ``permissive_nm`` go to the permissive read set; pairs also within
``strict_nm`` go to the strict set too, so the permissive set always contains the strict one.

The summed NM and the two sets follow MetaWRAP
(bin/metawrap-scripts/filter_reads_for_bin_reassembly.py: summed NM < 2 strict and < 5
permissive), with two differences:
- MetaWRAP needs both mates on the bin. Pairs whose other mate maps outside the bin are kept
  here: on real assemblies they let SPAdes extend a bin into sequence that was not binned
  (up to +14 CheckM2 completeness points on test bins), and with them fewer SPAdes runs
  failed for lack of coverage. On CAMI2 they were only 0.1-0.2% of the recruited pairs.
- ``estimate_pair_nm_limits`` takes the limits from the data (median and 99th percentile of
  the summed NM of sampled pairs on the selected bins) and never goes below MetaWRAP's
  (<= 1 and <= 4). Fixed limits suit only data with few edits per pair; simulated CAMI2
  pairs carry about 10, and real reads often 0.
"""

import os
import random
import subprocess
from typing import Dict, List, Tuple

import pysam

from CompleteBin.logger import get_logger

logger = get_logger()

MODES = ("strict", "permissive")
RULE = "pair-sum-nm-anchored"


def estimate_pair_nm_limits(
    bam_paths: List[str],
    contigs: List[str],
    n_sample: int = 200_000,
    per_contig: int = 500,
    strict_quantile: float = 0.50,
    permissive_quantile: float = 0.99,
    floors: Tuple[int, int] = (1, 4),
    seed: int = 2048,
) -> Tuple[int, int, Dict[str, float]]:
    """Return (strict_nm, permissive_nm, summary) from the summed NM of sampled read pairs.

    Contigs are visited in a seeded random order. On each, up to ``per_contig`` pairs
    whose two primary alignments both lie on that contig are taken (pairs spanning two
    contigs are not sampled), until ``n_sample`` pairs have been collected.
    """
    order = list(contigs)
    random.Random(seed).shuffle(order)
    sums: List[int] = []
    for bam in bam_paths:
        with pysam.AlignmentFile(bam) as fh:
            refs = set(fh.references)
            for contig in order:
                if contig not in refs:
                    continue
                first: Dict[str, int] = {}
                taken = 0
                for read in fh.fetch(contig):
                    if (read.is_unmapped or read.is_secondary or read.is_supplementary
                            or not read.is_paired or read.mate_is_unmapped
                            or read.next_reference_name != contig or not read.has_tag("NM")):
                        continue
                    nm = read.get_tag("NM")
                    other = first.pop(read.query_name, None)
                    if other is None:
                        first[read.query_name] = nm
                        continue
                    sums.append(other + nm)
                    taken += 1
                    if taken >= per_contig or len(sums) >= n_sample:
                        break
                if len(sums) >= n_sample:
                    break
        if len(sums) >= n_sample:
            break
    if not sums:
        logger.warning("--> Reassembly: no read pairs with NM tags on the bins; using the floor limits.")
        return floors[0], floors[1], {}
    sums.sort()

    def quantile(q: float) -> int:
        return sums[min(len(sums) - 1, int(q * len(sums)))]

    strict = max(floors[0], quantile(strict_quantile))
    permissive = max(floors[1], quantile(permissive_quantile), strict)
    summary = {"sampled": len(sums), "median": quantile(0.5),
               "q90": quantile(0.90), "q99": quantile(0.99)}
    return strict, permissive, summary


def _fastq_record(read) -> str:
    seq = read.get_forward_sequence()
    quals = read.get_forward_qualities()
    qual = pysam.qualities_to_qualitystring(quals) if quals is not None else "I" * len(seq)
    return f"@{read.query_name}\n{seq}\n+\n{qual}\n"


def reads_path(folder: str, bin_name: str, mode: str, mate: int) -> str:
    return os.path.join(folder, f"{bin_name}.{mode}_{mate}.fastq")


def recruit_read_pairs(
    bam_paths: List[str],
    contig2bins: Dict[str, List[str]],
    out_folder: str,
    strict_nm: int,
    permissive_nm: int,
    threads: int = 4,
) -> Dict[str, Dict[str, int]]:
    """Write ``<out_folder>/<bin>.<mode>_{1,2}.fastq`` and return pair counts.

    Each BAM is streamed through ``samtools collate`` so that mates arrive
    together, which keeps memory flat and the two FASTQ files of a set in the
    same order. Pairs with a missing mate (e.g. BAMs holding mapped reads only)
    are skipped. Every bin needs four open files; when that exceeds the open-file
    limit, the bins are split into groups and the BAMs are read once per group.
    """
    os.makedirs(out_folder, exist_ok=True)
    bins = sorted({b for bs in contig2bins.values() for b in bs})
    counts = {b: {m: 0 for m in MODES} for b in bins}
    per_pass = _bins_per_pass(len(bins))
    for start in range(0, len(bins), per_pass):
        group = set(bins[start:start + per_pass])
        sub = {c: [b for b in bs if b in group] for c, bs in contig2bins.items()}
        sub = {c: bs for c, bs in sub.items() if bs}
        handles = {}
        try:
            for b in sorted(group):
                for mode in MODES:
                    handles[(b, mode)] = (
                        open(reads_path(out_folder, b, mode, 1), "w", buffering=1 << 20),
                        open(reads_path(out_folder, b, mode, 2), "w", buffering=1 << 20),
                    )
            for bam in bam_paths:
                n_pairs, n_used = _recruit_from_bam(
                    bam, sub, handles, counts, strict_nm, permissive_nm, threads, out_folder)
                logger.info(f"--> Reassembly: {os.path.basename(bam)}: {n_pairs} read pairs scanned, "
                            f"{n_used} recruited to one of {len(group)} bins.")
        finally:
            for h1, h2 in handles.values():
                h1.close()
                h2.close()
    return counts


def _bins_per_pass(n_bins: int) -> int:
    """Raise the soft open-file limit as far as allowed and return how many bins fit in one pass."""
    import resource

    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    if soft == resource.RLIM_INFINITY:
        return max(1, n_bins)
    need = 4 * n_bins + 64
    if soft < need:
        new_soft = need if hard == resource.RLIM_INFINITY else min(need, hard)
        try:
            resource.setrlimit(resource.RLIMIT_NOFILE, (new_soft, hard))
            soft = new_soft
        except (ValueError, OSError):
            pass
    return max(1, min(n_bins, (soft - 64) // 4))


def _recruit_from_bam(bam, contig2bins, handles, counts, strict_nm, permissive_nm, threads, tmp_folder):
    prefix = os.path.join(tmp_folder, "collate_tmp")
    cmd = ["samtools", "collate", "-u", "-O", "-@", str(max(1, threads)), bam, prefix]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE)
    n_pairs = n_used = 0
    try:
        with pysam.AlignmentFile(proc.stdout, "rb") as fh:
            name, group = None, []
            for read in fh:
                if read.is_secondary or read.is_supplementary:
                    continue
                if read.query_name != name:
                    if group:
                        n_pairs += 1
                        n_used += _route_pair(group, contig2bins, handles, counts, strict_nm, permissive_nm)
                    name, group = read.query_name, [read]
                else:
                    group.append(read)
            if group:
                n_pairs += 1
                n_used += _route_pair(group, contig2bins, handles, counts, strict_nm, permissive_nm)
    finally:
        rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"samtools collate failed on {bam} (exit {rc})")
    return n_pairs, n_used


def pair_bins_and_nm(r1, r2, contig2bins):
    """Return (bins holding at least one mate, summed NM of the mapped mates), or (None, None)."""
    if r1.is_unmapped and r2.is_unmapped:
        return None, None
    bins, nm = set(), 0
    for read in (r1, r2):
        if not read.is_unmapped:
            if not read.has_tag("NM"):
                return None, None
            nm += read.get_tag("NM")
        # An unmapped mate placed at its partner's position lies on the partner's contig.
        if read.reference_id >= 0:
            bins.update(contig2bins.get(read.reference_name, ()))
    if not bins:
        return None, None
    return bins, nm


def _route_pair(group, contig2bins, handles, counts, strict_nm, permissive_nm) -> int:
    r1 = r2 = None
    for read in group:
        if read.is_read1:
            r1 = read
        elif read.is_read2:
            r2 = read
    if r1 is None or r2 is None:
        return 0
    bins, nm = pair_bins_and_nm(r1, r2, contig2bins)
    if not bins or nm > permissive_nm:
        return 0
    rec1, rec2 = _fastq_record(r1), _fastq_record(r2)
    modes = MODES if nm <= strict_nm else ("permissive",)
    for b in bins:
        for mode in modes:
            h1, h2 = handles[(b, mode)]
            h1.write(rec1)
            h2.write(rec2)
            counts[b][mode] += 1
    return 1
