#!/usr/bin/env python3
"""Collect refined bins under unique IDs and write the CheckM input manifest."""

import argparse
import csv
import hashlib
import shutil
from pathlib import Path
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sources",
        type=Path,
        required=True,
        help="TSV with group and bin_directory columns",
    )
    parser.add_argument("--project", type=Path, default=workdir().parent)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--expected-bins", type=int, default=252)
    args = parser.parse_args()
    entries = []
    with args.sources.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            directory = Path(row["bin_directory"])
            if not directory.is_absolute():
                directory = args.project / directory
            files = sorted(directory.glob("*.fa"))
            if not files:
                raise ValueError(f"No bins in {directory}")
            entries.extend(((row["group"], p) for p in files))
    ids = [p.stem for _, p in entries]
    if len(entries) != args.expected_bins or len(ids) != len(set(ids)):
        raise ValueError("Unexpected bin count or duplicated bin IDs")
    args.out.mkdir(parents=True, exist_ok=False)
    bins = args.out / "input_mags"
    bins.mkdir()
    with (args.out / "bin_manifest.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["group", "bin_id", "source_path", "sha256"])
        for group, source in entries:
            destination = bins / source.name
            shutil.copyfile(source, destination)
            digest = hashlib.sha256(destination.read_bytes()).hexdigest()
            writer.writerow([group, source.stem, str(source.resolve()), digest])
    print(args.out.resolve())


if __name__ == "__main__":
    main()
