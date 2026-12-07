#!/usr/bin/env python3
"""Create one validated MaxBin2 abundance file per co-assembly sample."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
import argparse
import csv
import hashlib
import math
import os
import re
from contextlib import ExitStack
from datetime import datetime, timezone
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("PROJECT_ROOT", str(workdir().parent)))
REVISION_ROOT = Path(os.environ.get("REVISION_ROOT", str(PROJECT_ROOT / "Revision")))
DEPTH_FILES = {
    "CCC_Control": "coverage/CCC_Control.metabat_depth.tsv",
    "CCC_IF": "coverage/CCC_IF.metabat_depth.tsv",
    "CCC_OF": "coverage/CCC_OF.metabat_depth.tsv",
    "COA_Control": "coverage/COA_Control.metabat_depth.tsv",
    "COA_IF": "coverage/COA_IF.metabat_depth.tsv",
    "COA_OF": "coverage/COA_OF.metabat_depth.tsv",
    "CS_Control": "coverage/CS_Control.metabat_depth.tsv",
    "CS_IF": "coverage/CS_IF.metabat_depth.tsv",
    "CS_OF": "coverage/CS_OF.metabat_depth.tsv",
    "SG_CCC": "coverage/sod_grass_CCC_Control.metabat_depth.tsv",
    "SG_COA": "coverage/sod_grass_COA_Control.metabat_depth.tsv",
    "SG_CS": "coverage/sod_grass_CS_Control.metabat_depth.tsv",
}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fasta_ids(path):
    identifiers = set()
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.startswith(">"):
                continue
            fields = line[1:].split()
            if not fields:
                raise ValueError(f"Empty FASTA header at line {line_number}")
            identifier = fields[0]
            if identifier in identifiers:
                raise ValueError(f"Duplicate FASTA identifier: {identifier}")
            identifiers.add(identifier)
    if not identifiers:
        raise ValueError(f"No FASTA records found: {path}")
    return identifiers


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--group", required=True, choices=DEPTH_FILES)
    args = parser.parse_args()
    started = datetime.now(timezone.utc)
    stamp = started.strftime("%Y%m%dT%H%M%SZ")
    metadata_dir = REVISION_ROOT / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    group_dir = PROJECT_ROOT / args.group
    assembly = group_dir / "asm/final.contigs.fa"
    depth_table = group_dir / DEPTH_FILES[args.group]
    output_dir = group_dir / "bins/maxbin2_fixed"
    abundance_dir = output_dir / "abundance_inputs"
    abundance_list = output_dir / "abundance_files.list"
    manifest = output_dir / "abundance_manifest.tsv"
    print("OUTPUT_DIRECTORY=%s" % (output_dir,))
    created = []
    try:
        for required in (assembly, depth_table):
            if not required.is_file() or required.stat().st_size == 0:
                raise FileNotFoundError(f"Missing or empty input: {required}")
        if abundance_list.exists() or manifest.exists():
            raise FileExistsError(
                f"Prepared inputs already exist in {output_dir}; refusing to overwrite"
            )
        output_dir.mkdir(parents=True, exist_ok=True)
        abundance_dir.mkdir(parents=True, exist_ok=True)
        assembly_ids = fasta_ids(assembly)
        with depth_table.open(encoding="utf-8", newline="") as source:
            reader = csv.reader(source, delimiter="\t")
            header = next(reader)
            if header[:3] != ["contigName", "contigLen", "totalAvgDepth"]:
                raise ValueError("Unexpected first three JGI depth columns")
            if len(header) < 7 or (len(header) - 3) % 2:
                raise ValueError(f"Unexpected JGI column count: {len(header)}")
            samples = []
            for column in range(3, len(header), 2):
                sample = header[column]
                if header[column + 1] != f"{sample}-var":
                    raise ValueError(f"Unpaired depth/variance column: {sample}")
                filename = re.sub("[^A-Za-z0-9._-]", "_", sample)
                samples.append(
                    (column, sample, abundance_dir / f"{filename}.abundance.tsv")
                )
            if len(samples) < 2:
                raise ValueError("At least two sample abundance columns are required")
            if any((path.exists() for _, _, path in samples)):
                raise FileExistsError(
                    "An abundance output already exists; refusing to overwrite"
                )
            seen = set()
            counts = [0] * len(samples)
            zero_counts = [0] * len(samples)
            with ExitStack() as stack:
                handles = []
                for _, _, path in samples:
                    handles.append(
                        stack.enter_context(path.open("x", encoding="utf-8"))
                    )
                    created.append(path)
                for line_number, row in enumerate(reader, 2):
                    if len(row) != len(header):
                        raise ValueError(
                            f"Line {line_number}: incorrect number of tab fields"
                        )
                    fields = row[0].split()
                    if not fields:
                        raise ValueError(
                            f"Line {line_number}: missing contig identifier"
                        )
                    contig = fields[0]
                    if contig not in assembly_ids:
                        raise ValueError(
                            f"Line {line_number}: contig absent from FASTA: {contig}"
                        )
                    if contig in seen:
                        raise ValueError(
                            f"Line {line_number}: duplicate contig: {contig}"
                        )
                    seen.add(contig)
                    for index, (column, _, _) in enumerate(samples):
                        text = row[column].strip()
                        value = float(text)
                        if not math.isfinite(value) or value < 0:
                            raise ValueError(
                                f"Line {line_number}: invalid depth: {text}"
                            )
                        handles[index].write(f"{contig}\t{text}\n")
                        counts[index] += 1
                        zero_counts[index] += value == 0
        if seen != assembly_ids:
            raise ValueError(
                f"FASTA/depth identifier mismatch: FASTA={len(assembly_ids)}, depth={len(seen)}"
            )
        with abundance_list.open("x", encoding="utf-8") as handle:
            created.append(abundance_list)
            for _, _, path in samples:
                handle.write(f"{path.resolve()}\n")
        with manifest.open("x", encoding="utf-8") as handle:
            created.append(manifest)
            handle.write(
                "sample\tsource_column_1based\trows\tzero_values\tsha256\tpath\n"
            )
            for index, (column, sample, path) in enumerate(samples):
                file_sha = sha256(path)
                handle.write(
                    f"{sample}\t{column + 1}\t{counts[index]}\t{zero_counts[index]}\t{file_sha}\t{path.resolve()}\n"
                )
        metadata = (
            metadata_dir / f"07_prepare_maxbin2_fixed_inputs_{args.group}_{stamp}.tsv"
        )
        with metadata.open("x", encoding="utf-8") as handle:
            handle.write("metric\tvalue\n")
            handle.write(f"group\t{args.group}\n")
            handle.write(f"assembly\t{assembly}\n")
            handle.write(f"assembly_sha256\t{sha256(assembly)}\n")
            handle.write(f"depth_table\t{depth_table}\n")
            handle.write(f"depth_table_sha256\t{sha256(depth_table)}\n")
            handle.write(f"contigs\t{len(seen)}\n")
            handle.write(f"samples\t{len(samples)}\n")
            handle.write(f"abundance_list\t{abundance_list}\n")
            handle.write(f"manifest\t{manifest}\n")
        return 0
    except Exception:
        for path in reversed(created):
            if path.exists():
                path.unlink()
        raise


if __name__ == "__main__":
    raise SystemExit(main())
