#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import re
import subprocess
import sys
from datetime import datetime, timezone
from Bio import SeqIO

REV = workdir()
CHECKM = REV / configured_path("results/checkm_fixed252_20260928T212446Z")
QA = CHECKM / "qa_summary.tsv"
MANIFEST = CHECKM / "bin_manifest.tsv"
PRODIGAL = REV / "envs/morrow_functional/bin/prodigal"
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = REV / f"results/fixed252_cgt70_conlt10/functional_genes_{TAG}"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_table(path, required):
    with path.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Unexpected columns in {path}: {reader.fieldnames}")
        return list(reader)


def indexed(rows, key):
    result = {}
    for row in rows:
        name = row[key]
        if name in result:
            raise ValueError(f"Duplicate identifier: {name}")
        result[name] = row
    return result


def writer(stream, columns):
    obj = csv.writer(stream, delimiter="\t", lineterminator="\n")
    obj.writerow(columns)
    return obj


def main():
    quality = indexed(
        read_table(
            QA, {"Bin Id", "Completeness", "Contamination", "Translation table"}
        ),
        "Bin Id",
    )
    manifest = indexed(read_table(MANIFEST, {"bin_id", "group", "sha256"}), "bin_id")
    if len(quality) != 252 or set(quality) != set(manifest):
        raise ValueError("CheckM and manifest must contain the same 252 bin IDs")
    eligible = sorted(
        (
            name
            for name, row in quality.items()
            if float(row["Completeness"]) > 70 and float(row["Contamination"]) < 10
        )
    )
    if len(eligible) != 152:
        raise ValueError(f"Expected 152 eligible MAGs; found {len(eligible)}")
    inputs = []
    for name in eligible:
        if not re.fullmatch("[A-Za-z0-9_.-]+", name):
            raise ValueError(f"Unsupported characters in MAG ID: {name}")
        fasta = CHECKM / "input_mags" / f"{name}.fa"
        if not fasta.is_file():
            raise FileNotFoundError(f"Missing frozen MAG: {fasta}")
        if sha(fasta) != manifest[name]["sha256"]:
            raise ValueError(f"MAG checksum mismatch: {fasta}")
        code = int(quality[name]["Translation table"])
        if code not in (4, 11):
            raise ValueError(f"{name}: translation table {code} requires inspection")
        inputs.append((name, fasta, code))
    if not PRODIGAL.is_file():
        raise FileNotFoundError(PRODIGAL)
    OUT.mkdir(parents=True, exist_ok=False)
    (OUT / "normalized_mags").mkdir()
    (OUT / "per_mag").mkdir()
    total_genes = 0
    with (OUT / "mag_gene_summary.tsv").open("w") as summary_stream, (
        OUT / "contig_id_mapping.tsv"
    ).open("w") as contig_stream, (OUT / "gene_to_mag.tsv").open("w") as gene_stream, (
        OUT / "all_152.proteins.faa"
    ).open(
        "w"
    ) as all_aa, (
        OUT / "all_152.cds.fna"
    ).open(
        "w"
    ) as all_nt:
        summary = writer(
            summary_stream,
            [
                "mag_id",
                "source_group",
                "completeness",
                "contamination",
                "translation_table",
                "contigs",
                "genes",
                "source_fasta",
                "source_sha256",
                "protein_fasta",
                "cds_fasta",
                "gff",
            ],
        )
        contig_map = writer(
            contig_stream,
            [
                "mag_id",
                "new_contig_id",
                "original_contig_id",
                "original_header",
                "length_bp",
            ],
        )
        gene_map = writer(
            gene_stream, ["gene_id", "mag_id", "contig_id", "start", "end", "strand"]
        )
        for number, (name, fasta, code) in enumerate(inputs, 1):
            normalized = OUT / "normalized_mags" / f"{name}.fa"
            seen = set()
            contigs = 0
            with normalized.open("w") as stream:
                for contigs, record in enumerate(SeqIO.parse(fasta, "fasta"), 1):
                    if record.id in seen or len(record.seq) == 0:
                        raise ValueError(f"Duplicate ID or empty contig: {fasta}")
                    seen.add(record.id)
                    new_id = f"{name}__c{contigs:06d}"
                    contig_map.writerow(
                        [name, new_id, record.id, record.description, len(record.seq)]
                    )
                    stream.write(f">{new_id}\n{record.seq}\n")
            if contigs == 0:
                raise ValueError(f"Empty MAG: {fasta}")
            directory = OUT / "per_mag" / name
            directory.mkdir()
            faa = directory / f"{name}.faa"
            fna = directory / f"{name}.fna"
            gff = directory / f"{name}.gff"
            command = [
                str(PRODIGAL),
                "-i",
                str(normalized),
                "-a",
                str(faa),
                "-d",
                str(fna),
                "-o",
                str(gff),
                "-f",
                "gff",
                "-p",
                "single",
                "-g",
                str(code),
            ]
            with (directory / "prodigal.log").open("w") as stream:
                subprocess.run(
                    command, stdout=stream, stderr=subprocess.STDOUT, check=True
                )
            proteins = list(SeqIO.parse(faa, "fasta"))
            cds = list(SeqIO.parse(fna, "fasta"))
            protein_ids = [r.id for r in proteins]
            cds_ids = [r.id for r in cds]
            if not proteins or protein_ids != cds_ids:
                raise ValueError(f"Protein/CDS IDs do not match for {name}")
            if len(set(protein_ids)) != len(protein_ids):
                raise ValueError(f"Duplicate protein IDs in {name}")
            with gff.open() as stream:
                gff_genes = sum(
                    (
                        1
                        for line in stream
                        if not line.startswith("#")
                        and len(line.rstrip().split("\t")) == 9
                        and (line.split("\t")[2] == "CDS")
                    )
                )
            if gff_genes != len(proteins):
                raise ValueError(f"GFF/CDS counts differ for {name}")
            for record in proteins:
                fields = record.description.split(" # ")
                if len(fields) < 4:
                    raise ValueError(f"Unexpected Prodigal header: {record.id}")
                if not record.id.startswith(name + "__c"):
                    raise ValueError(f"Unexpected gene ID: {record.id}")
                gene_map.writerow(
                    [
                        record.id,
                        name,
                        record.id.rsplit("_", 1)[0],
                        fields[1],
                        fields[2],
                        fields[3],
                    ]
                )
            SeqIO.write(proteins, all_aa, "fasta")
            SeqIO.write(cds, all_nt, "fasta")
            summary.writerow(
                [
                    name,
                    manifest[name]["group"],
                    quality[name]["Completeness"],
                    quality[name]["Contamination"],
                    code,
                    contigs,
                    len(proteins),
                    fasta,
                    manifest[name]["sha256"],
                    faa,
                    fna,
                    gff,
                ]
            )
            summary_stream.flush()
            total_genes += len(proteins)
    checksum_path = OUT / "output_sha256.tsv"
    with checksum_path.open("w") as stream:
        table = writer(stream, ["relative_path", "sha256"])
        for path in sorted(OUT.rglob("*")):
            if path.is_file() and path != checksum_path:
                table.writerow([path.relative_to(OUT), sha(path)])
    print(f"OUTPUT_DIRECTORY={OUT}")


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
