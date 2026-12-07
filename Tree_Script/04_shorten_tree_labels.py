#!/usr/bin/env python3
"""Shorten historical sod-grass tip IDs and record the identifier mapping."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
import csv
import hashlib
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

REV = workdir()
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
PREFIXES = {
    "sod_grass_CCC_Control": "SG_CCC",
    "sod_grass_CS_Control": "SG_CS",
    "sod_grass_COA_Control": "SG_COA",
    "sg_CCC_Control": "SG_CCC",
    "sg_CS_Control": "SG_CS",
    "sg_COA_Control": "SG_COA",
}
TIP = re.compile("(?<=[(,])(\\s*)([A-Za-z0-9_.-]+)(?=\\s*:)")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rename(label):
    for old, new in PREFIXES.items():
        if label == old or label.startswith((old + ".", old + "_")):
            return new + label[len(old) :]
    return label


def main():
    source = None
    for path in sorted((REV / "logs").glob("45_join_domain_trees_*.log"), reverse=True):
        messages = [
            line.split("\t")[-1].strip() for line in path.read_text().splitlines()
        ]
        if not {"STATUS=SUCCESS", "FINAL_EXIT_STATUS=0"} <= set(messages):
            continue
        trees = [
            line.split("=", 1)[1] for line in messages if line.startswith("ITOL_TREE=")
        ]
        if trees:
            source = Path(trees[-1])
            break
    if source is None:
        raise RuntimeError("No successful domain-tree joining output found")
    original = source.read_text()
    old_ids = [match.group(2) for match in TIP.finditer(original)]
    new_ids = [rename(label) for label in old_ids]
    if len(old_ids) != 252 or len(set(old_ids)) != 252:
        raise ValueError("Expected exactly 252 unique input tips")
    if len(set(new_ids)) != 252:
        raise ValueError("Renaming would create duplicate tip IDs")
    if any(("sod_grass" in label for label in new_ids)):
        raise ValueError("An unrecognized sod-grass prefix remains")
    updated = TIP.sub(lambda match: match.group(1) + rename(match.group(2)), original)
    mask = lambda text: TIP.sub(lambda match: match.group(1) + "TIP", text)
    if mask(original) != mask(updated):
        raise ValueError("Tree structure changed unexpectedly")
    out = source.parent / f"short_labels_{TAG}"
    out.mkdir(exist_ok=False)
    tree = out / "bac_ar53_combined.noprefix.newick"
    tree.write_text(updated)
    mapping = out / "tip_id_mapping.tsv"
    with mapping.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["original_bin_id", "tree_tip_id"])
        writer.writerows(zip(old_ids, new_ids))
    with (out / "output_checksums.tsv").open("w") as stream:
        stream.write("sha256\tfile\n")
        for path in (tree, mapping):
            stream.write(f"{sha(path)}\t{path.name}\n")


if __name__ == "__main__":
    status = 1
    main()
    status = 0
    sys.exit(status)
