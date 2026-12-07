#!/usr/bin/env python3
"""Join separately inferred domain trees for a combined display."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

REV = workdir()
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = REV / "results/fixed252_cgt70_conlt10" / f"itol_combined252_{TAG}"
MANIFEST = REV / configured_path(
    "results/checkm_fixed252_20260928T212446Z/bin_manifest.tsv"
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_tree(path):
    text = path.read_text().strip()
    token_pattern = "[(),:;]|[^(),:;\\s]+"
    tokens = re.findall(token_pattern, text)
    pos = 0
    leaves = []

    def subtree():
        nonlocal pos
        if pos >= len(tokens):
            raise ValueError(f"Incomplete Newick: {path}")
        if tokens[pos] == "(":
            pos += 1
            subtree()
            while pos < len(tokens) and tokens[pos] == ",":
                pos += 1
                subtree()
            if pos >= len(tokens) or tokens[pos] != ")":
                raise ValueError(f"Invalid parentheses: {path}")
            pos += 1
            if pos < len(tokens) and tokens[pos] not in "(),:;":
                pos += 1
        else:
            label = tokens[pos]
            if not re.fullmatch("[A-Za-z0-9_.-]+", label):
                raise ValueError(f"Unexpected tip identifier: {label}")
            leaves.append(label)
            pos += 1
        if pos < len(tokens) and tokens[pos] == ":":
            pos += 1
            if pos >= len(tokens):
                raise ValueError(f"Missing branch length: {path}")
            float(tokens[pos])
            pos += 1

    subtree()
    if tokens[pos:] != [";"]:
        raise ValueError(f"Expected exactly one complete tree: {path}")
    if len(leaves) != len(set(leaves)):
        raise ValueError(f"Duplicate tips: {path}")
    if not text.startswith("("):
        raise ValueError(f"Expected a multi-tip tree: {path}")
    closing = text.rfind(")")
    suffix = text[closing + 1 : -1].strip()
    if suffix and (
        not re.fullmatch(":[+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?", suffix)
    ):
        raise ValueError(f"Unexpected outermost node label: {suffix}")
    return (text[: closing + 1], leaves)


def main():
    selected = None
    for path in sorted((REV / "logs").glob("44_build_itol_all252_*.log"), reverse=True):
        lines = path.read_text().splitlines()
        messages = [line.split("\t")[-1].strip() for line in lines]
        if "STATUS=SUCCESS" not in messages:
            continue
        if "FINAL_EXIT_STATUS=0" not in messages:
            continue
        directories = [
            item.split("=", 1)[1]
            for item in messages
            if item.startswith("OUTPUT_DIRECTORY=")
        ]
        if directories:
            selected = (path, Path(directories[-1]))
            break
    if selected is None:
        raise RuntimeError(
            "No successful domain-tree export found. Run THREADS=8 python Tree_Script/02_build_domain_trees.py first."
        )
    source_log, tree_dir = selected
    with MANIFEST.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    expected = {row["bin_id"] for row in rows}
    if len(rows) != 252 or len(expected) != 252:
        raise ValueError("Manifest must contain 252 unique bins")
    bodies = []
    all_tips = []
    domain_tips = []
    inputs = [MANIFEST, source_log]
    for domain in ("bac120", "ar53"):
        path = tree_dir / domain / f"all252_{domain}.unrooted.tree"
        body, tips = read_tree(path)
        inputs.append(path)
        bodies.append(body)
        all_tips.extend(tips)
        domain_tips.extend(((tip, domain) for tip in tips))
    missing = expected - set(all_tips)
    extra = set(all_tips) - expected
    if missing or extra or len(all_tips) != len(set(all_tips)):
        raise ValueError(
            "Tree tips do not match the 252-bin manifest exactly; no combined tree was written."
        )
    OUT.mkdir(parents=True, exist_ok=False)
    destination = OUT / "bac_ar53_combined.noprefix.newick"
    destination.write_text(f"({bodies[0]}:0,{bodies[1]}:0);\n")
    _, joined_tips = read_tree(destination)
    if joined_tips != all_tips:
        raise ValueError("Combined-tree validation failed")
    with (OUT / "tree_membership.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["bin_id", "marker_set"])
        writer.writerows(domain_tips)
    (OUT / "tree_method.txt").write_text(
        "Bacterial and archaeal trees were inferred separately and joined by zero-length branches at a common node for visualization.\nThe connecting node is not an inferred evolutionary root.\nTip identifiers, within-domain topology, internal branch lengths and support values were preserved.\n"
    )
    with (OUT / "input_checksums.tsv").open("w") as stream:
        stream.write("sha256\tpath\n")
        for path in inputs:
            stream.write(f"{sha(path)}\t{path}\n")
    with (OUT / "output_checksums.tsv").open("w") as stream:
        stream.write("sha256\tfile\n")
        for path in sorted(OUT.iterdir()):
            if path.is_file() and path.name != "output_checksums.tsv":
                stream.write(f"{sha(path)}\t{path.name}\n")
    print(f"OUTPUT_DIRECTORY={OUT}")


if __name__ == "__main__":
    status = 1
    main()
    status = 0
    sys.exit(status)
