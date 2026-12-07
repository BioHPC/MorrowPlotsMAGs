#!/usr/bin/env python3
from _study import workdir
import hashlib
import sys
from datetime import datetime, timezone

REV = workdir()
ROOT = REV / "results/fixed252_cgt70_conlt10"
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    targets = sorted(
        (
            path
            for path in ROOT.rglob("phylum_labels_and_ranges.txt")
            if path.parent.name.startswith("phylum_label_colors_")
        )
    )
    if not targets:
        raise FileNotFoundError("No existing phylum_labels_and_ranges.txt files found")
    prepared = []
    for target in targets:
        entries = {}
        in_data = False
        text = target.read_text()
        if "TREE_COLORS" not in text or "SEPARATOR TAB" not in text:
            raise ValueError(f"Unexpected iTOL format: {target}")
        for line in text.splitlines():
            if line.strip() == "DATA":
                in_data = True
                continue
            if not in_data or not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                raise ValueError(f"Malformed annotation: {target}: {line}")
            if fields[1] != "range":
                continue
            if len(fields) != 4:
                raise ValueError(f"Malformed range: {target}: {line}")
            tip, _, color, phylum = fields
            if tip in entries:
                raise ValueError(f"Duplicate tip: {tip}")
            entries[tip] = (color, phylum)
        if len(entries) != 252:
            raise ValueError(f"{target}: expected 252 tips, found {len(entries)}")
        prepared.append((target, entries))
    for target, entries in prepared:
        labels = target.parent / "phylum_labels_only.txt"
        header = "TREE_COLORS\nSEPARATOR TAB\nDATA\n"
        ranges_text = [header]
        labels_text = [header]
        for tip, (color, phylum) in entries.items():
            ranges_text.append(f"{tip}\trange\t{color}\t{phylum}\n")
            black_label = f"{tip}\tlabel\t#000000\tnormal\t1\n"
            ranges_text.append(black_label)
            labels_text.append(black_label)
        for path, content in (
            (target, "".join(ranges_text)),
            (labels, "".join(labels_text)),
        ):
            temporary = path.with_name(path.name + ".tmp")
            temporary.write_text(content)
            temporary.replace(path)
        checksums = target.parent / "sha256.tsv"
        checksums.write_text(
            "sha256\tfile\n"
            + "".join((f"{sha(path)}\t{path.name}\n" for path in (target, labels)))
        )


status = 0
try:
    main()
except Exception:
    status = 1
    raise
sys.exit(status)
