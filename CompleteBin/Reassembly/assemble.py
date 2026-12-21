"""Assemble one bin's recruited read pairs with SPAdes."""

import os
import shutil
import subprocess
from typing import Optional

from CompleteBin.IO import readFasta, writeFasta
from CompleteBin.logger import get_logger
from CompleteBin.Reassembly.recruit import reads_path

logger = get_logger()


def assembly_path(folder: str, bin_name: str, mode: str) -> str:
    return os.path.join(folder, f"{bin_name}.{mode}.fasta")


def assemble_bin(
    bin_name: str,
    mode: str,
    reads_folder: str,
    original_bin_fasta: str,
    out_folder: str,
    threads: int,
    memory_gb: int,
    min_contig_length: int = 1000,
    keep_work: bool = False,
) -> Optional[str]:
    """Run ``spades.py --careful`` on one read set and return the filtered FASTA, or None.

    As in MetaWRAP, the original bin is passed as ``--untrusted-contigs``. Scaffolds
    shorter than ``min_contig_length`` are dropped, and the rest are renamed
    ``<bin>__<mode>__<SPAdes name>`` so names stay unique across bins and modes.
    A finished assembly, or a recorded failure (``*.failed``), is reused on reruns;
    delete the ``.failed`` file to retry.
    """
    out_fasta = assembly_path(out_folder, bin_name, mode)
    failed = out_fasta + ".failed"
    if os.path.exists(out_fasta):
        return out_fasta
    if os.path.exists(failed):
        return None
    r1 = reads_path(reads_folder, bin_name, mode, 1)
    r2 = reads_path(reads_folder, bin_name, mode, 2)
    if not os.path.exists(r1) or os.path.getsize(r1) == 0:
        _mark_failed(failed, "no read pairs recruited")
        return None
    work = os.path.join(out_folder, f"{bin_name}.{mode}.spades")
    shutil.rmtree(work, ignore_errors=True)
    cmd = ["spades.py", "--careful", "-t", str(threads), "-m", str(memory_gb),
           "--untrusted-contigs", original_bin_fasta, "-1", r1, "-2", r2, "-o", work]
    with open(os.path.join(out_folder, f"{bin_name}.{mode}.spades.stdout"), "w") as log:
        rc = subprocess.call(cmd, stdout=log, stderr=subprocess.STDOUT)
    scaffolds = os.path.join(work, "scaffolds.fasta")
    if os.path.exists(os.path.join(work, "spades.log")):
        shutil.copy(os.path.join(work, "spades.log"),
                    os.path.join(out_folder, f"{bin_name}.{mode}.spades.log"))
    if rc != 0 or not os.path.exists(scaffolds):
        _mark_failed(failed, f"spades.py exit {rc}")
        logger.warning(f"--> Reassembly: SPAdes failed for {bin_name} ({mode}), exit {rc}; "
                       f"see {bin_name}.{mode}.spades.log in {out_folder}.")
        if not keep_work:
            shutil.rmtree(work, ignore_errors=True)
        return None
    # readFasta keys are whole header lines (">NODE_1_length_..."), so drop the ">".
    kept = {f"{bin_name}__{mode}__{name.lstrip('>').split()[0]}": seq
            for name, seq in readFasta(scaffolds).items() if len(seq) >= min_contig_length}
    if not keep_work:
        shutil.rmtree(work, ignore_errors=True)
    if not kept:
        _mark_failed(failed, f"no scaffold >= {min_contig_length} bp")
        return None
    writeFasta(kept, out_fasta + ".tmp")
    os.replace(out_fasta + ".tmp", out_fasta)
    return out_fasta


def _mark_failed(path: str, reason: str) -> None:
    with open(path, "w") as fh:
        fh.write(reason + "\n")
