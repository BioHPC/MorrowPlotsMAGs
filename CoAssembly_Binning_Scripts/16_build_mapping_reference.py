#!/usr/bin/env python3
"""Build an ANI99 reference and trace each contig to its source MAG."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
import argparse
import csv
import hashlib
import os
import re
import shutil
import tempfile
from pathlib import Path


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_row(writer, contig_id, mag, source_id, original_header, bp):
    if bp == 0:
        raise ValueError(f"Empty contig in {mag}: {source_id}")
    writer.writerow((contig_id, mag, source_id, original_header, bp))


def append_genome(fasta, mag, reference, contig_writer):
    seen_source_ids = set()
    contigs = 0
    bases = 0
    current_id = None
    current_source_id = None
    current_header = None
    current_bp = 0
    with fasta.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                if current_id is not None:
                    write_row(
                        contig_writer,
                        current_id,
                        mag,
                        current_source_id,
                        current_header,
                        current_bp,
                    )
                current_header = stripped[1:]
                parts = current_header.split()
                if not parts:
                    raise ValueError(f"Empty FASTA header at {fasta}:{line_number}")
                current_source_id = parts[0]
                if current_source_id in seen_source_ids:
                    raise ValueError(
                        f"Repeated source contig in {fasta}: {current_source_id}"
                    )
                seen_source_ids.add(current_source_id)
                contigs += 1
                current_id = f"{mag}__c{contigs:06d}"
                current_bp = 0
                reference.write(f">{current_id}\n")
            else:
                if current_id is None:
                    raise ValueError(
                        f"Sequence before first header at {fasta}:{line_number}"
                    )
                if any((character.isspace() for character in stripped)):
                    raise ValueError(
                        f"Whitespace within sequence at {fasta}:{line_number}"
                    )
                reference.write(stripped + "\n")
                current_bp += len(stripped)
                bases += len(stripped)
    if current_id is None:
        raise ValueError(f"No FASTA records: {fasta}")
    write_row(
        contig_writer, current_id, mag, current_source_id, current_header, current_bp
    )
    return (contigs, bases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--revision-root", type=Path, default=workdir())
    parser.add_argument("--expected", type=int, required=True)
    args = parser.parse_args()
    revision = args.revision_root.resolve(strict=True)
    catalogue = revision / "deliverables/fixed252_cgt70_conlt10/ani99"
    table = catalogue / "representatives.tsv"
    input_dir = catalogue / "representative_mags"
    output_dir = revision / "results/fixed252_cgt70_conlt10/mapping_reference_ani99"
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        if output_dir.exists():
            raise FileExistsError(f"Output directory already exists: {output_dir}")
        if not table.is_file() or not input_dir.is_dir():
            raise FileNotFoundError("Representative table or FASTA directory is absent")
        with table.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            required = {"cluster_id", "representative_mag", "source_group", "sha256"}
            if not required.issubset(reader.fieldnames or []):
                raise ValueError(f"Required columns missing from {table}")
            rows = list(reader)
        if len(rows) != args.expected:
            raise ValueError(
                f"Expected {args.expected} representative rows; got {len(rows)}"
            )
        by_mag = {}
        for row in rows:
            mag = row["representative_mag"]
            if not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_.-]*", mag):
                raise ValueError(f"Unsafe MAG ID: {mag!r}")
            if mag in by_mag:
                raise ValueError(f"Duplicate representative: {mag}")
            by_mag[mag] = row
        observed = {path.name for path in input_dir.iterdir() if path.is_file()}
        expected_files = {mag + ".fa" for mag in by_mag}
        if observed != expected_files:
            raise ValueError(
                f"FASTA mismatch: missing={sorted(expected_files - observed)} unexpected={sorted(observed - expected_files)}"
            )
        temporary = Path(
            tempfile.mkdtemp(prefix=".mapping_reference_ani99_", dir=output_dir.parent)
        )
        reference_path = temporary / "catalogue_ani99.fa"
        contig_path = temporary / "contig_to_mag.tsv"
        genome_path = temporary / "representative_genomes.tsv"
        total_contigs = 0
        total_bp = 0
        with reference_path.open("w") as reference, contig_path.open(
            "w", newline=""
        ) as contig_file, genome_path.open("w", newline="") as genome_file:
            contig_writer = csv.writer(contig_file, delimiter="\t", lineterminator="\n")
            genome_writer = csv.writer(genome_file, delimiter="\t", lineterminator="\n")
            contig_writer.writerow(
                (
                    "reference_contig_id",
                    "representative_mag",
                    "source_contig_id",
                    "original_header",
                    "length_bp",
                )
            )
            genome_writer.writerow(
                (
                    "representative_mag",
                    "cluster_id",
                    "source_group",
                    "contig_count",
                    "fasta_bp",
                    "checkm_genome_size_bp",
                    "source_sha256",
                    "source_fasta",
                )
            )
            for mag in sorted(by_mag):
                row = by_mag[mag]
                source = input_dir / f"{mag}.fa"
                source_sha = sha256(source)
                if source_sha != row["sha256"]:
                    raise ValueError(f"Representative FASTA changed: {source}")
                contigs, bp = append_genome(source, mag, reference, contig_writer)
                genome_writer.writerow(
                    (
                        mag,
                        row["cluster_id"],
                        row["source_group"],
                        contigs,
                        bp,
                        row.get("genome_size_bp", ""),
                        source_sha,
                        str(source),
                    )
                )
                total_contigs += contigs
                total_bp += bp
        if total_contigs == 0 or total_bp == 0:
            raise ValueError("Reference contains no sequence")
        checks = temporary / "sha256.tsv"
        with checks.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("sha256", "file"))
            for item in (reference_path, contig_path, genome_path):
                writer.writerow((sha256(item), item.name))
        os.replace(temporary, output_dir)
        temporary = None
    finally:
        if temporary is not None and temporary.exists():
            shutil.rmtree(temporary)


if __name__ == "__main__":
    main()
