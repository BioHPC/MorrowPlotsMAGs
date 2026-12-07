#!/usr/bin/env python3
"""Place aligned amoA queries on the Alves reference topology."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
from datetime import datetime, timezone
from Bio import Phylo, SeqIO


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def alignment(path):
    records = list(SeqIO.parse(path, "fasta"))
    data = {r.id: str(r.seq) for r in records}
    if not data or len(data) != len(records):
        raise ValueError(f"Empty alignment or duplicate IDs: {path}")
    if {len(s) for s in data.values()} != {594}:
        raise ValueError(f"Expected 594 columns: {path}")
    return data


def topology(path):
    tree = Phylo.read(path, "newick")
    names = [t.name for t in tree.get_terminals()]
    tips = frozenset(names)
    if len(tips) != len(names):
        raise ValueError("Duplicate reference tree tips")
    splits = set()
    for node in tree.find_clades():
        side = frozenset((t.name for t in node.get_terminals()))
        other = tips - side
        if min(len(side), len(other)) > 1:
            splits.add(frozenset((side, other)))
    return (tips, splits)


def main():
    rev = workdir()
    base = rev / "results/fixed252_cgt70_conlt10/aoa_lineage_assignment"
    source = base / configured_path("alignment_20261122T193246955962Z")
    db = rev / "databases/alves_2018_amoA"
    ref = db / "reference_alignment.fna"
    tree = db / "reference_tree.newick"
    query = source / "queries.aligned.fna"
    qc = source / "query_alignment_qc.tsv"
    labels = db / "reference_lineages.tsv"
    threads = int(os.environ.get("THREADS", "1"))
    if threads < 1:
        raise ValueError("THREADS must be positive")
    for exe in ("raxml-ng", "epa-ng"):
        if not shutil.which(exe):
            raise RuntimeError(f"Missing executable: {exe}")
    inputs = [ref, tree, query, qc, labels, Path(__file__).resolve()]
    for path in inputs:
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(path)
    refs, queries = (alignment(ref), alignment(query))
    original_topology = topology(tree)
    if set(refs) != original_topology[0]:
        raise ValueError("Reference alignment/tree IDs differ")
    with qc.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != len(queries) or {r["query_id"] for r in rows} != set(queries):
        raise ValueError("Query alignment and QC table differ")
    if len(refs) != 1190 or len(queries) != 37:
        raise ValueError("Expected 1190 references and 37 queries")
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out = base / f"placement_{tag}"
    out.mkdir(parents=True)
    print(f"OUTPUT_DIRECTORY={out}", flush=True)
    with (out / "input_sha256.tsv").open("w") as f:
        f.write("sha256\tpath\n")
        for path in inputs:
            f.write(f"{sha(path)}\t{path}\n")
    shutil.copy2(qc, out / qc.name)
    shutil.copy2(labels, out / labels.name)
    (rev / "tmp").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="aoa_placement_", dir=rev / "tmp") as tmp:
        env = os.environ.copy()
        env.update(TMPDIR=tmp, TMP=tmp, TEMP=tmp, OMP_NUM_THREADS=str(threads))

        def run(command, filename):
            print("COMMAND=" + shlex.join(command), flush=True)
            with (out / filename).open("w") as log:
                result = subprocess.run(
                    command, stdout=log, stderr=subprocess.STDOUT, env=env
                )
            if result.returncode:
                print((out / filename).read_text(errors="replace")[-10000:], flush=True)
                raise RuntimeError(f"Exit {result.returncode}; see {out / filename}")

        run(["raxml-ng", "--version"], "raxml_version.txt")
        run(["epa-ng", "--version"], "epa_version.txt")
        prefix = out / "reference_fit"
        print("REFERENCE_MODEL_FIT_BEGIN", flush=True)
        run(
            [
                "raxml-ng",
                "--evaluate",
                "--msa",
                str(ref),
                "--tree",
                str(tree),
                "--model",
                "GTR+G4+F",
                "--threads",
                str(threads),
                "--seed",
                "20261122",
                "--prefix",
                str(prefix),
            ],
            "raxml_console.log",
        )
        fitted = Path(str(prefix) + ".raxml.bestTree")
        model = Path(str(prefix) + ".raxml.bestModel")
        for path in (fitted, model):
            if not path.is_file() or not path.stat().st_size:
                raise RuntimeError(f"Missing RAxML output: {path}")
        if topology(fitted) != original_topology:
            raise ValueError("Reference topology changed unexpectedly")
        print("REFERENCE_TOPOLOGY_PRESERVED=YES", flush=True)
        print("FITTED_MODEL=" + model.read_text().strip(), flush=True)
        epa = out / "epa"
        epa.mkdir()
        print("EPA_PLACEMENT_BEGIN", flush=True)
        run(
            [
                "epa-ng",
                "--ref-msa",
                str(ref),
                "--tree",
                str(fitted),
                "--query",
                str(query),
                "--model",
                str(model),
                "--threads",
                str(threads),
                "--outdir",
                str(epa),
                "--no-heur",
                "--no-pre-mask",
                "--filter-min-lwr",
                "0",
                "--filter-max",
                "10000",
            ],
            "epa_console.log",
        )
        print("EPA_PLACEMENT_END", flush=True)
    jplace = out / "epa/epa_result.jplace"
    data = json.loads(jplace.read_text())
    fields = data["fields"]
    weight_index = fields.index("like_weight_ratio")
    seen = set()
    with (out / "placement_qc.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(
            ["query_id", "reported_placements", "sum_LWR", "maximum_edge_LWR"]
        )
        for item in data["placements"]:
            names = item.get("n", []) or [pair[0] for pair in item.get("nm", [])]
            weights = [p[weight_index] for p in item["p"]]
            if not weights or any((not math.isfinite(w) or w < 0 for w in weights)):
                raise ValueError("Invalid placement weights")
            total = sum(weights)
            if abs(total - 1) > 0.001:
                raise ValueError(f"Placement weights do not sum to 1: {total}")
            for name in names:
                if name in seen:
                    raise ValueError(f"Duplicate query in jplace: {name}")
                seen.add(name)
                writer.writerow(
                    [name, len(weights), f"{total:.8f}", f"{max(weights):.8f}"]
                )
    if seen != set(queries):
        raise ValueError(
            f"Placement IDs differ; missing={set(queries) - seen}; extra={seen - set(queries)}"
        )
    with (out / "output_sha256.tsv").open("w") as f:
        f.write("sha256\tpath\n")
        for path in sorted(out.rglob("*")):
            if path.is_file() and path.name != "output_sha256.tsv":
                f.write(f"{sha(path)}\t{path.relative_to(out)}\n")
    print(f"PLACED_QUERIES={len(seen)}", flush=True)
    print(f"JPLACE_FILE={jplace}", flush=True)
    print(f"PLACEMENT_QC={out / 'placement_qc.tsv'}", flush=True)
    print("STATUS=PLACEMENT_SUCCESS", flush=True)


if __name__ == "__main__":
    print("STATUS=STARTED", flush=True)
    try:
        main()
    except Exception:
        print("STATUS=FAILED", flush=True)
        raise
