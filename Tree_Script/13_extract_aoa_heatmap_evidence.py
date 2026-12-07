#!/usr/bin/env python3
"""Extract existing annotation evidence for the 36-MAG AOA panel."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import math
import re
from collections import defaultdict
from datetime import datetime, timezone
from Bio import SeqIO

revision = workdir()
genes = revision / configured_path(
    "results/fixed252_cgt70_conlt10/functional_genes_20261013T154353493912Z"
)
prepared = genes / configured_path("aoa_heatmap_inputs_20261030T231554505451Z")
manifest_path = prepared / "selected_MAGs.tsv"
accepted_path = genes / configured_path(
    "annotation_audit_20261015T135104166222Z/kofam_accepted_assignments.tsv"
)
proteins_path = genes / "all_152.proteins.faa"
tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
out = prepared / f"gene_evidence_{tag}"
ko_to_column = {
    "K10945": "amoB_candidate",
    "K10946": "amoC_candidate",
    "K03320": "amt",
    "K01915": "glnA",
    "K04751": "PII",
    "K04752": "PII",
}
columns = ["amoB_candidate", "amoC_candidate", "amt", "glnA", "PII"]


def read_table(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


print("STATUS=STARTED", flush=True)
for path in [manifest_path, accepted_path, proteins_path]:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty input: {path}")
manifest = read_table(manifest_path)
mags = {row["mag_id"]: row for row in manifest}
if len(manifest) != 36 or len(mags) != 36:
    raise ValueError("Expected 36 unique selected MAGs")
hits = defaultdict(set)
gene_columns = defaultdict(set)
gene_mags = {}
hit_rows = []
seen_assignments = set()
definitions = defaultdict(set)
with accepted_path.open(newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    required = {"gene_id", "mag_id", "KO", "threshold", "score", "evalue", "definition"}
    if not required.issubset(reader.fieldnames or []):
        raise ValueError(f"Unexpected accepted-KOfam columns: {reader.fieldnames}")
    for row in reader:
        ko = row["KO"]
        if ko not in ko_to_column:
            continue
        definitions[ko].add(row["definition"])
        mag = row["mag_id"]
        if mag not in mags:
            continue
        threshold = float(row["threshold"])
        score = float(row["score"])
        if not all(map(math.isfinite, [threshold, score])):
            raise ValueError(f"Non-finite score/threshold: {row}")
        if score + 0.11 < threshold:
            raise ValueError(f"Accepted row appears below threshold: {row}")
        gene = row["gene_id"]
        key = (gene, ko)
        if key in seen_assignments:
            raise ValueError(f"Duplicate gene-KO assignment: {key}")
        seen_assignments.add(key)
        if gene in gene_mags and gene_mags[gene] != mag:
            raise ValueError(f"Gene assigned to multiple MAGs: {gene}")
        gene_mags[gene] = mag
        column = ko_to_column[ko]
        hits[mag, column].add(gene)
        gene_columns[gene].add(column)
        hit_rows.append(
            {
                **row,
                "display_mag_id": mags[mag]["display_mag_id"],
                "panel_column": column,
            }
        )
for mag, row in mags.items():
    for column, expected_field in [
        ("amoB_candidate", "amoB_shared_profile_hits"),
        ("amoC_candidate", "amoC_shared_profile_hits"),
    ]:
        observed = len(hits[mag, column])
        expected = int(row[expected_field])
        if observed != expected:
            raise ValueError(f"{mag}: {column}: expected {expected}, found {observed}")
out.mkdir(parents=True, exist_ok=False)
wanted = set(gene_columns)
found = set()
protein_rows = []
with (out / "amoB_candidates.faa").open("w") as b_handle, (
    out / "amoC_candidates.faa"
).open("w") as c_handle, (out / "panel_supported_proteins.faa").open("w") as all_handle:
    for record in SeqIO.parse(str(proteins_path), "fasta"):
        gene = record.id
        if gene not in wanted:
            continue
        if gene in found:
            raise ValueError(f"Duplicate protein FASTA ID: {gene}")
        found.add(gene)
        sequence = str(record.seq)
        partial = re.search(
            "(?:^|[;\\s])partial=([01]{2})(?:[;\\s]|$)", record.description
        )
        partial_code = partial.group(1) if partial else "NOT_RECORDED"
        internal_stops = sequence.rstrip("*").count("*")
        protein_rows.append(
            {
                "gene_id": gene,
                "mag_id": gene_mags[gene],
                "display_mag_id": mags[gene_mags[gene]]["display_mag_id"],
                "panel_columns": ";".join(sorted(gene_columns[gene])),
                "length_aa": len(sequence.rstrip("*")),
                "prodigal_partial": partial_code,
                "internal_stops": internal_stops,
            }
        )
        SeqIO.write(record, all_handle, "fasta")
        if "amoB_candidate" in gene_columns[gene]:
            SeqIO.write(record, b_handle, "fasta")
        if "amoC_candidate" in gene_columns[gene]:
            SeqIO.write(record, c_handle, "fasta")
missing = wanted - found
if missing:
    raise ValueError(f"Proteins missing from FASTA: {sorted(missing)}")
matrix = []
for row in manifest:
    mag = row["mag_id"]
    result = {
        "mag_id": mag,
        "display_mag_id": row["display_mag_id"],
        "classification": row["classification"],
        "completeness": row["completeness"],
        "contamination": row["contamination"],
        "amoA_evidence": row["amoA_evidence"],
        "amoA_long_candidates": row["amoA_long_candidates"],
        "amoA_partial_candidates": row["amoA_partial_candidates"],
        "amoA_short_fragments": row["amoA_short_fragments"],
    }
    for column in columns:
        result[column + "_count"] = len(hits[mag, column])
        result[column + "_gene_ids"] = ";".join(sorted(hits[mag, column]))
    matrix.append(result)
write_table(out / "MAG_gene_evidence_matrix.tsv", list(matrix[0]), matrix)
write_table(
    out / "accepted_panel_gene_hits.tsv",
    [
        "gene_id",
        "mag_id",
        "display_mag_id",
        "panel_column",
        "KO",
        "threshold",
        "score",
        "evalue",
        "definition",
    ],
    hit_rows,
)
write_table(
    out / "panel_protein_details.tsv",
    [
        "gene_id",
        "mag_id",
        "display_mag_id",
        "panel_columns",
        "length_aa",
        "prodigal_partial",
        "internal_stops",
    ],
    protein_rows,
)
write_table(
    out / "panel_KO_definitions.tsv",
    ["KO", "panel_column", "observed_definitions"],
    [
        {
            "KO": ko,
            "panel_column": column,
            "observed_definitions": " | ".join(sorted(definitions[ko]))
            or "NO_ACCEPTED_ROWS_IN_ALL152_TABLE",
        }
        for ko, column in ko_to_column.items()
    ],
)
(out / "README.txt").write_text(
    "Working gene-evidence matrix for 36 eligible Nitrososphaeraceae MAGs.\nAmoA evidence is inherited from the existing reference-search analysis.\nAmoB/C entries are accepted shared monooxygenase-profile candidates.\nReference-sequence validation of AmoB/C remains pending.\namt: K03320; glnA: K01915; PII: union of K04751 and K04752.\nThese specified KOs do not constitute an exhaustive search of all homologs.\nCounts represent distinct genes, not gene-KO assignment rows.\nZero means no accepted hit under this screen, not biological absence.\nProdigal partial codes are recorded independently of functional validation.\nReference genomes are not included in this matrix yet.\n"
)
write_table(
    out / "input_checksums.tsv",
    ["path", "sha256"],
    [
        {"path": str(path), "sha256": sha(path)}
        for path in [manifest_path, accepted_path, proteins_path]
    ],
)
output_paths = sorted((path for path in out.iterdir() if path.is_file()))
write_table(
    out / "output_checksums.tsv",
    ["file", "sha256"],
    [{"file": path.name, "sha256": sha(path)} for path in output_paths],
)
print("PANEL_SUMMARY_BEGIN")
print("column\tMAGs_with_hits\tdistinct_genes")
for column in columns:
    n_mags = sum((bool(hits[mag, column]) for mag in mags))
    n_genes = len(set().union(*(hits[mag, column] for mag in mags)))
    print(f"{column}\t{n_mags}\t{n_genes}")
print("PANEL_SUMMARY_END")
print("AMOA_NOT_DETECTED_WITH_B_OR_C_BEGIN")
for row in manifest:
    mag = row["mag_id"]
    b = len(hits[mag, "amoB_candidate"])
    c = len(hits[mag, "amoC_candidate"])
    if row["amoA_evidence"] == "NOT_DETECTED" and (b or c):
        print(f"{row['display_mag_id']}\tamoB={b}\tamoC={c}")
print("AMOA_NOT_DETECTED_WITH_B_OR_C_END")
print("AMOBC_PROTEIN_DETAILS_BEGIN")
for row in sorted(protein_rows, key=lambda x: x["gene_id"]):
    if any(
        (name in row["panel_columns"] for name in ["amoB_candidate", "amoC_candidate"])
    ):
        print(
            f"{row['gene_id']}\t{row['panel_columns']}\tLENGTH={row['length_aa']}\tPARTIAL={row['prodigal_partial']}\tINTERNAL_STOPS={row['internal_stops']}"
        )
print("AMOBC_PROTEIN_DETAILS_END")
print("MAGS=" + str(len(matrix)))
print("EXTRACTED_PROTEINS=" + str(len(found)))
print("OUTPUT_DIRECTORY=" + str(out))
print("STATUS=SUCCESS")
