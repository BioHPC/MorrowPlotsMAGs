#!/usr/bin/env python3
"""Select the 36 Figure 3 MAGs and 6 references from the existing ar53 MSA."""

import argparse, csv, gzip, hashlib, json, re
from pathlib import Path


def canonical(value):
    for group in ["CCC", "COA", "CS"]:
        value = value.replace("sod_grass_" + group + "_Control", "SG_" + group)
    return value


def fasta(handle):
    name, chunks = (None, [])
    for line in handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                yield (name, "".join(chunks).upper())
            name, chunks = (line[1:].split()[0], [])
        else:
            if name is None:
                raise ValueError("Sequence before FASTA header")
            chunks.append(line)
    if name is not None:
        yield (name, "".join(chunks).upper())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--msa", type=Path, required=True)
    ap.add_argument("--taxa", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    with args.taxa.open() as f:
        taxa = list(csv.DictReader(f, delimiter="\t"))
    assert len(taxa) == 42 and len({r["tree_id"] for r in taxa}) == 42
    targets = {r["tree_id"] for r in taxa}
    refs = {
        re.search("GC[AF]_\\d+\\.\\d+", r["tree_id"]).group(): r["tree_id"]
        for r in taxa
        if r["kind"] == "reference"
    }
    selected = {}
    original = {}
    opener = gzip.open if args.msa.suffix == ".gz" else open
    with opener(args.msa, "rt") as f:
        for old, seq in fasta(f):
            ref = re.search("GC[AF]_\\d+\\.\\d+", old)
            new = refs.get(ref.group()) if ref else canonical(old)
            if new not in targets:
                continue
            if new in selected:
                raise ValueError("Duplicate sequence for " + new)
            selected[new] = seq
            original[new] = old
    missing = targets - set(selected)
    if missing:
        raise ValueError("Sequences missing from MSA: " + ", ".join(sorted(missing)))
    lengths = {len(s) for s in selected.values()}
    if len(lengths) != 1:
        raise ValueError("The input sequences are not aligned")
    n = lengths.pop()
    keep = [i for i in range(n) if any((s[i] not in "-.?" for s in selected.values()))]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as f:
        for row in taxa:
            tip = row["tree_id"]
            seq = "".join((selected[tip][i] for i in keep)).replace(".", "-")
            if not seq.strip("-?X"):
                raise ValueError("No informative sequence for " + tip)
            f.write(">" + tip + "\n")
            for start in range(0, len(seq), 80):
                f.write(seq[start : start + 80] + "\n")
    record = {
        "input_msa": str(args.msa.resolve()),
        "taxa": 42,
        "input_columns": n,
        "retained_columns": len(keep),
        "source_sequence_ids": original,
        "alignment_sha256": hashlib.sha256(args.out.read_bytes()).hexdigest(),
    }
    args.out.with_suffix(".provenance.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )
    print("TAXA=42\nALIGNMENT_COLUMNS=" + str(len(keep)))
    print("ALIGNMENT=" + str(args.out.resolve()))


if __name__ == "__main__":
    main()
