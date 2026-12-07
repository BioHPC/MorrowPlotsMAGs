#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import sys
from datetime import datetime, timezone
from Bio import SeqIO

REV = workdir()
BASE = REV / "results/fixed252_cgt70_conlt10"
GENES = BASE / configured_path("functional_genes_20261013T154353493912Z")
AUDIT = GENES / configured_path("annotation_audit_20261015T135104166222Z")
COMPARISON = AUDIT / "amoA_pmoA_gene_comparison.tsv"
HITS = AUDIT / "amoA_pmoA_all_reported_hits.tsv"
PROTEINS = GENES / "all_152.proteins.faa"
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = GENES / f"amo_candidates_{TAG}"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_table(path, fields, rows):
    with path.open("w") as stream:
        w = csv.DictWriter(
            stream, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def main():
    comparisons = read_table(COMPARISON)
    candidates = {r["gene_id"]: r for r in comparisons}
    if not candidates or len(candidates) != len(comparisons):
        raise ValueError("Empty or duplicated candidate list")
    hit_rows = read_table(HITS)
    records = {}
    for record in SeqIO.parse(PROTEINS, "fasta"):
        if record.id in candidates:
            if record.id in records:
                raise ValueError(f"Duplicate protein ID: {record.id}")
            records[record.id] = record
    missing = set(candidates) - set(records)
    if missing:
        raise ValueError(f"Candidate proteins missing from FASTA: {missing}")
    OUT.mkdir(exist_ok=False)
    SeqIO.write(
        [records[g] for g in sorted(records)],
        OUT / "candidate_proteins_original.faa",
        "fasta",
    )
    with (OUT / "candidate_proteins_search.faa").open("w") as stream:
        for gene in sorted(records):
            sequence = str(records[gene].seq).removesuffix("*")
            stream.write(f">{gene}\n{sequence}\n")
    details = {}
    for gene, record in records.items():
        parts = record.description.split(" # ")
        attributes = {}
        if len(parts) >= 5:
            for item in parts[4].split(";"):
                key, separator, value = item.partition("=")
                if separator:
                    attributes[key.strip()] = value.strip()
        sequence = str(record.seq).removesuffix("*")
        details[gene] = {
            **candidates[gene],
            "protein_length_aa": len(sequence),
            "prodigal_partial": attributes.get("partial", "UNKNOWN"),
            "internal_stop_count": sequence.count("*"),
        }
    fields = list(comparisons[0]) + [
        "protein_length_aa",
        "prodigal_partial",
        "internal_stop_count",
    ]
    write_table(
        OUT / "candidate_gene_details.tsv",
        fields,
        [details[g] for g in sorted(details)],
    )
    scored = []
    for row in hit_rows:
        gene = row["gene_id"]
        if gene not in details:
            raise ValueError(f"Hit missing from candidate list: {gene}")
        threshold = float(row["threshold"])
        if threshold <= 0:
            raise ValueError(f"Invalid threshold for {gene}")
        scored.append(
            {
                **row,
                "protein_length_aa": details[gene]["protein_length_aa"],
                "prodigal_partial": details[gene]["prodigal_partial"],
                "score_divided_by_threshold": float(row["score"]) / threshold,
            }
        )
    scored.sort(key=lambda r: (r["KO"], -r["score_divided_by_threshold"], r["gene_id"]))
    write_table(
        OUT / "candidate_hits_with_lengths.tsv",
        list(hit_rows[0])
        + ["protein_length_aa", "prodigal_partial", "score_divided_by_threshold"],
        scored,
    )
    print(
        "gene_id\tmag_id\tlength_aa\tpartial\tscore\tthreshold\tscore_fraction\tevalue",
        flush=True,
    )
    for row in scored:
        if row["KO"] == "K28504":
            print(
                "\t".join(
                    map(
                        str,
                        [
                            row["gene_id"],
                            row["mag_id"],
                            row["protein_length_aa"],
                            row["prodigal_partial"],
                            row["score"],
                            row["threshold"],
                            round(row["score_divided_by_threshold"], 3),
                            row["evalue"],
                        ],
                    )
                ),
                flush=True,
            )
    taxonomy_files = sorted(
        {
            path.resolve()
            for pattern in (
                "**/gtdbtk.bac120.summary.tsv",
                "**/gtdbtk.ar53.summary.tsv",
            )
            for path in BASE.glob(pattern)
        }
    )
    with (OUT / "gtdb_summary_locations.txt").open("w") as stream:
        for path in taxonomy_files:
            stream.write(str(path) + "\n")
    with (OUT / "output_sha256.tsv").open("w") as stream:
        stream.write("filename\tsha256\n")
        for path in sorted(OUT.iterdir()):
            if path.is_file() and path.name != "output_sha256.tsv":
                stream.write(f"{path.name}\t{sha(path)}\n")
    print(f"OUTPUT_DIRECTORY={OUT}")


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
