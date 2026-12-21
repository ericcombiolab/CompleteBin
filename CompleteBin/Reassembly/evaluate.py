"""Score bin versions with CompleteBin's own single-copy-gene (SCG) evaluation."""

import os
import shutil
from typing import Dict, List

from CompleteBin.CallGenes.gene_utils import callMarkerGenesByHMM
from CompleteBin.Cluster.sec_cluster_utils import determine_domain
from CompleteBin.IO import readFasta, readMarkerSets, readPickle
from CompleteBin.logger import get_logger

logger = get_logger()


def selection_score(comp: float, cont: float) -> float:
    """Completeness - 5 x contamination, the rule MetaWRAP uses to choose among bin versions."""
    return comp - 5.0 * cont


def quality_state(comp: float, cont: float) -> str:
    """Same tiers as ``IO.readMetaInfo``."""
    if comp >= 90.0 and cont <= 5.0:
        return "HighQuality"
    if comp >= 50.0 and cont <= 10.0:
        return "MediumQuality"
    return "LowQuality"


def n50(lengths: List[int]) -> int:
    total, acc = sum(lengths), 0
    for length in sorted(lengths, reverse=True):
        acc += length
        if acc * 2 >= total:
            return length
    return 0


def evaluate_fastas(
    candidates: Dict[str, str],
    work_folder: str,
    db_folder_path: str,
    cpu_workers: int,
) -> Dict[str, dict]:
    """Return ``key -> {comp, cont, state, score, size, n50, contigs}`` for each FASTA.

    All candidates go through one prodigal + hmmsearch pass (one prodigal run per
    FASTA, as for any bin), and completeness/contamination come from
    ``determine_domain`` with the database marker sets. ``score`` is
    ``selection_score`` (completeness - 5 x contamination).
    """
    shutil.rmtree(work_folder, ignore_errors=True)
    fasta_dir = os.path.join(work_folder, "fasta")
    os.makedirs(fasta_dir)
    key2contigs, key2lengths = {}, {}
    for key, path in candidates.items():
        seqs = readFasta(path)
        key2contigs[key] = list(seqs)
        key2lengths[key] = [len(s) for s in seqs.values()]
        os.symlink(os.path.abspath(path), os.path.join(fasta_dir, f"{key}.fasta"))
    markerset = readMarkerSets(os.path.join(db_folder_path, "data", "markersets.ms"))
    bac_acc = {g for gene_set in markerset["d__Bacteria"] for g in gene_set}
    arc_acc = {g for gene_set in markerset["d__Archaea"] for g in gene_set}
    callMarkerGenesByHMM(
        fasta_dir,
        os.path.join(work_folder, "genes"),
        cpu_workers,
        hmm_model_path=os.path.join(db_folder_path, "HMM", "bac_arc_hmm_model_extended.hmm"),
        bin_suffix="fasta",
        bac_acc_set=bac_acc,
        arc_acc_set=arc_acc,
        pfma_file_path=os.path.join(db_folder_path, "data", "pfam_file.dat"),
        output_folder=work_folder,
    )
    _, bac_c2g = readPickle(os.path.join(work_folder, "bac_gene_info.pkl"))
    _, arc_c2g = readPickle(os.path.join(work_folder, "arc_gene_info.pkl"))
    res = {}
    for key, contigs in key2contigs.items():
        _, _, _, comp, cont = determine_domain(markerset, contigs, bac_c2g, arc_c2g)
        state = quality_state(comp, cont)
        lengths = key2lengths[key]
        res[key] = {"comp": comp, "cont": cont, "state": state,
                    "score": selection_score(comp, cont),
                    "size": sum(lengths), "n50": n50(lengths), "contigs": len(lengths)}
    return res
