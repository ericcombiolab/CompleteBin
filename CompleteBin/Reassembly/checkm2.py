"""Score bin versions with CheckM2, which runs as an external program.

CheckM2 has its own dependency stack and usually lives in a separate conda
environment, so CompleteBin calls its executable instead of importing it.
"""

import csv
import os
import shutil
import subprocess
from typing import Dict, Optional


def find_checkm2(path: Optional[str] = None) -> Optional[str]:
    """Return the CheckM2 executable, or None when it cannot be found.

    ``path`` may be the executable itself or the ``bin`` folder of a CheckM2 conda
    environment; without it, ``checkm2`` is looked up on PATH.
    """
    if not path:
        return shutil.which("checkm2")
    path = os.path.expanduser(path)
    if os.path.isdir(path):
        path = os.path.join(path, "checkm2")
    if os.path.isfile(path) and os.access(path, os.X_OK):
        return os.path.abspath(path)
    return None


def run_checkm2(
    candidates: Dict[str, str],
    work_folder: str,
    threads: int,
    executable: str,
    database: Optional[str] = None,
) -> Dict[str, Dict[str, float]]:
    """Run ``checkm2 predict`` on the candidate FASTAs and return ``key -> {comp, cont}``.

    The executable's folder goes first on PATH, so the prodigal and diamond installed
    next to it are found without activating its environment, and PYTHONPATH and
    PYTHONHOME are cleared so CompleteBin's settings do not leak into CheckM2's
    interpreter. ``database`` is the CheckM2 DIAMOND database (``uniref100.KO.1.dmnd``);
    None uses the location CheckM2 was configured with (``CHECKM2DB``).
    Raises RuntimeError when CheckM2 fails or leaves a version unscored.
    """
    shutil.rmtree(work_folder, ignore_errors=True)
    in_dir = os.path.join(work_folder, "input")
    out_dir = os.path.join(work_folder, "output")
    os.makedirs(in_dir)
    for key, path in candidates.items():
        os.symlink(os.path.abspath(path), os.path.join(in_dir, f"{key}.fasta"))
    cmd = [executable, "predict", "--threads", str(max(1, threads)), "--input", in_dir,
           "-x", "fasta", "--output-directory", out_dir, "--force"]
    if database:
        cmd += ["--database_path", database]
    env = dict(os.environ)
    for var in ("PYTHONPATH", "PYTHONHOME"):
        env.pop(var, None)
    dirs = []
    for p in (executable, os.path.realpath(executable)):
        d = os.path.dirname(os.path.abspath(p))
        if d not in dirs:
            dirs.append(d)
    env["PATH"] = os.pathsep.join(dirs + [env.get("PATH", "")])
    log_path = os.path.join(work_folder, "checkm2.log")
    with open(log_path, "w") as log:
        rc = subprocess.call(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
    report = os.path.join(out_dir, "quality_report.tsv")
    if rc != 0 or not os.path.exists(report):
        raise RuntimeError(f"CheckM2 failed (exit {rc}); see {log_path}")
    scores = {}
    with open(report) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            scores[row["Name"]] = {"comp": float(row["Completeness"]),
                                   "cont": float(row["Contamination"])}
    missing = [k for k in candidates if k not in scores]
    if missing:
        raise RuntimeError(f"CheckM2 reported no result for {len(missing)} of {len(candidates)} "
                           f"versions (e.g. {missing[0]}); see {log_path}")
    return scores
