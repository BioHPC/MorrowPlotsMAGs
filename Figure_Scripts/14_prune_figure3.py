#!/usr/bin/env python3
"""Keep ANI99 representatives and reference tips, and subset matching iTOL datasets."""

import argparse
import copy
import csv
import math
from itertools import combinations
from pathlib import Path
from Bio import Phylo


def normalize(name):
    for group in ("CCC", "COA", "CS"):
        name = name.replace("sod_grass_" + group + "_Control", "SG_" + group)
    return name


def prune_tree(original, keep):
    tree = copy.deepcopy(original)

    def prune(clade):
        if not clade.clades:
            return clade if clade.name in keep else None
        clade.clades = [p for child in clade.clades if (p := prune(child)) is not None]
        if not clade.clades:
            return None
        if len(clade.clades) == 1:
            child = clade.clades[0]
            child.branch_length = (child.branch_length or 0) + (
                clade.branch_length or 0
            )
            if child.clades:
                child.confidence = None
                child.name = None
            return child
        return clade

    tree.root = prune(tree.root)
    if tree.root is None:
        raise ValueError("No retained tips")
    for a, b in combinations(sorted(keep), 2):
        if not math.isclose(
            original.distance(a, b), tree.distance(a, b), abs_tol=1e-12
        ):
            raise ValueError("Pruning changed a retained pairwise distance")
    return tree


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", type=Path, required=True)
    parser.add_argument(
        "--mapping",
        type=Path,
        required=True,
        help="original_mag_to_ani99_representative.tsv",
    )
    parser.add_argument(
        "--dataset",
        action="append",
        type=Path,
        default=[],
        help="Tab-separated iTOL dataset; repeat for each annotation",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with args.mapping.open() as stream:
        reps = {
            normalize(r["original_mag"])
            for r in csv.DictReader(stream, delimiter="\t")
            if r["is_representative"] == "YES"
        }
    original = Phylo.read(args.tree, "newick")
    tips = [t.name for t in original.get_terminals()]
    if len(tips) != len(set(tips)):
        raise ValueError("Duplicate tree labels")
    keep = {t for t in tips if t.startswith("REF_") or t in reps}
    tree = prune_tree(original, keep)
    args.out.mkdir(parents=True, exist_ok=False)
    Phylo.write(
        tree,
        args.out / "Figure3_ANI99.treefile",
        "newick",
        format_branch_length="%.12f",
        format_confidence="%.6g",
    )
    for dataset in args.dataset:
        lines = dataset.read_text().splitlines()
        start = lines.index("DATA")
        data = {}
        for line in lines[start + 1 :]:
            if not line or line.startswith("#"):
                continue
            tip = line.split("\t")[0]
            if tip in data:
                raise ValueError(f"Duplicate annotation: {tip}")
            data[tip] = line
        if not keep <= data.keys():
            raise ValueError(
                f"Missing annotation tips in {dataset}: {sorted(keep - data.keys())}"
            )
        selected = [data[t.name] for t in tree.get_terminals()]
        (args.out / dataset.name).write_text(
            "\n".join(lines[: start + 1] + selected) + "\n"
        )
    print(args.out.resolve())


if __name__ == "__main__":
    main()
