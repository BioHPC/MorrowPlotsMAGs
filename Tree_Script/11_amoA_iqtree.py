#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import os
import shlex
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from Bio import Phylo, SeqIO

REV = workdir()
SOURCE = (
    REV
    / "results/fixed252_cgt70_conlt10"
    / configured_path("functional_genes_20261013T154353493912Z")
    / configured_path("aoa_phylogeny_20261015T145236652857Z")
)
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = SOURCE / f"iqtree_{TAG}"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def main():
    threads = int(os.environ.get("THREADS", "8"))
    if threads < 1:
        raise ValueError("THREADS must be positive")
    executable = shutil.which("iqtree2") or shutil.which("iqtree")
    if not executable:
        raise FileNotFoundError("IQ-TREE is unavailable in this environment")
    alignment = SOURCE / "amoA.aligned.faa"
    metadata = SOURCE / "tip_metadata.tsv"
    manifest = SOURCE / "output_sha256.tsv"
    with manifest.open() as handle:
        checksums = {
            row["file"]: row["sha256"] for row in csv.DictReader(handle, delimiter="\t")
        }
    for path in (alignment, metadata):
        digest = sha(path)
        if digest != checksums[path.name]:
            raise ValueError(f"Input checksum mismatch: {path}")
    records = list(SeqIO.parse(alignment, "fasta"))
    names = [record.id for record in records]
    if len(names) != 33 or len(set(names)) != 33:
        raise ValueError("Expected 33 unique alignment IDs")
    if len({len(record.seq) for record in records}) != 1:
        raise ValueError("Alignment rows have different lengths")
    OUT.mkdir(parents=True, exist_ok=False)
    local_alignment = OUT / "amoA.aligned.faa"
    shutil.copy2(alignment, local_alignment)
    shutil.copy2(metadata, OUT / "tip_metadata.tsv")
    shutil.copy2(
        SOURCE / "identical_sequence_groups.tsv", OUT / "identical_sequence_groups.tsv"
    )
    temp = REV / "tmp"
    temp.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update(TMPDIR=str(temp), TMP=str(temp), TEMP=str(temp))
    version = subprocess.run(
        [executable, "--version"], capture_output=True, text=True, env=env, check=True
    )
    (OUT / "iqtree_version.txt").write_text(version.stdout + version.stderr)
    prefix = OUT / "amoA"
    command = [
        executable,
        "-s",
        str(local_alignment),
        "-st",
        "AA",
        "-m",
        "MFP",
        "-B",
        "1000",
        "-alrt",
        "1000",
        "-bnni",
        "-T",
        str(threads),
        "-seed",
        "20261015",
        "--prefix",
        str(prefix),
    ]
    (OUT / "command.txt").write_text(shlex.join(command) + "\n")
    with (OUT / "iqtree_console.log").open("w") as console:
        with subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
            env=env,
        ) as process:
            for line in process.stdout:
                console.write(line)
                console.flush()
            status = process.wait()
    if status != 0:
        raise RuntimeError(f"IQ-TREE exit status: {status}")
    tree_path = OUT / "amoA.treefile"
    report_path = OUT / "amoA.iqtree"
    for path in (tree_path, report_path):
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"Missing or empty output: {path}")
    tree = Phylo.read(tree_path, "newick")
    tips = [tip.name for tip in tree.get_terminals()]
    if len(tips) != 33 or set(tips) != set(names):
        raise ValueError("Tree tips do not match the 33 input sequences")
    (OUT / "README.txt").write_text(
        "Archaeal AmoA protein tree: 25 MAG candidates and eight references.\nInput: untrimmed MAFFT L-INS-i alignment, 232 columns.\nIQ-TREE: ModelFinder, 1000 ultrafast bootstrap replicates, 1000 SH-aLRT replicates, bootstrap NNI optimization, random seed 20261015.\nInterpret as an unrooted gene tree; no biological outgroup was specified.\nSupport labels are SH-aLRT / ultrafast bootstrap.\nIdentical sequences may be removed internally by IQ-TREE and restored in the final tree. Their relative branching order is not informative.\nPartial candidates and the short fragment are documented separately and are not included in this tree.\nThis focused reference tree is not a species tree or an exhaustive test against all related protein families.\n"
    )
    with (OUT / "output_sha256.tsv").open("w") as handle:
        handle.write("file\tsha256\n")
        for path in sorted(OUT.iterdir()):
            if path.is_file() and path.name != "output_sha256.tsv":
                handle.write(f"{path.name}\t{sha(path)}\n")
    print("OUTPUT_DIRECTORY=%s" % (OUT,))


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
