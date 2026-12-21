"""Install the runtime packages that conda cannot provide for this interpreter.

Why this exists
---------------
CompleteBin's validated environment is deliberately hybrid: conda supplies the
interpreter, NumPy/SciPy/scikit-learn, pysam, hnswlib, tqdm and the five
bioinformatics programs, while PyTorch and the graph libraries were installed
with pip. Some of those pip versions have no conda build for Python 3.9
(``pytorch 2.8.0``, ``python-igraph 1.0.0``, ``leidenalg 0.12.0``,
``psutil 7.2.2``, ``faiss-cpu 1.8.0``), so a pure-conda solve is impossible.
Conda therefore provides only what it can. The pip section of
completebin-conda-env.yml installs the rest, and so does this command, for an
environment that lacks them. ``packaging`` is installed here too: faiss-cpu 1.8.0
imports it but does not declare it, so without it ``import faiss`` works only
after something else (scikit-learn importing setuptools' ``pkg_resources``) has
put setuptools' vendored copy on ``sys.path``.

Both sides are pinned with ``==`` so the installed combination is exactly the
one this release was validated against.

Usage
-----
    completebin-pip-deps

Any extra arguments are forwarded to ``pip install``. Do not pass
``--index-url`` to choose a PyTorch build: the other packages are only on PyPI.
Install torch from the PyTorch index first instead; this command then keeps it,
because a build such as ``2.8.0+cpu`` satisfies ``torch==2.8.0``.
"""
import subprocess
import sys

# Keep in sync with completebin-conda-env.yml and the "full" extra in setup.py.
PIP_REQUIREMENTS = [
    "torch==2.8.0",
    "python-igraph==1.0.0",
    "leidenalg==0.12.0",
    "psutil==7.2.2",
    "faiss-cpu==1.8.0",
    "packaging==24.2",
]


def main(argv=None) -> int:
    """Install the pip-provided runtime packages; return pip's exit code."""
    argv = list(sys.argv[1:] if argv is None else argv)
    command = [sys.executable, "-m", "pip", "install", "--no-input"]
    command += PIP_REQUIREMENTS
    command += argv

    print("CompleteBin: conda provides part of the runtime stack;")
    print("these packages are installed with pip at the pinned versions:")
    for spec in PIP_REQUIREMENTS:
        print(f"  {spec}")
    print()
    print("$ " + " ".join(command), flush=True)

    try:
        return subprocess.call(command)
    except KeyboardInterrupt:
        return 130


if __name__ == "__main__":
    sys.exit(main())
