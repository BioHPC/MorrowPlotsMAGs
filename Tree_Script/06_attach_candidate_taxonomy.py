#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import re
import sys
from collections import Counter
from datetime import datetime, timezone

REV = workdir()
BASE = REV / "results/fixed252_cgt70_conlt10"
GENES = BASE / configured_path("functional_genes_20261013T154353493912Z")
CAND = GENES / configured_path("amo_candidates_20261015T140342018366Z")
GTDB = BASE / configured_path("gtdbtk_all252_20261005T141920889465946Z/classify")
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = GENES / f"candidate_taxonomy_{TAG}"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def canonical(name):
    name = re.sub("\\.(?:fa|fna|fasta)$", "", name)
    for crop in ("CCC", "COA", "CS"):
        name = re.sub(f"^(?:sod_grass|sg)_{crop}_Control(?=[._]|$)", f"SG_{crop}", name)
    return name


def write(path, fields, rows):
    with path.open("w") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def screening_reason(classification):
    text = classification.lower()
    reasons = []
    if "nitrososphaer" in text or "nitrosopumil" in text:
        reasons.append("AOA-related taxonomic lineage")
    if "nitrospir" in text:
        reasons.append("Nitrospira-related lineage; function unresolved")
    if "nitrosomon" in text or "nitrosococc" in text:
        reasons.append("AOB-related taxonomic lineage")
    return "; ".join(reasons)


def main():
    taxonomy = {}
    for filename in ("gtdbtk.bac120.summary.tsv", "gtdbtk.ar53.summary.tsv"):
        for row in read(GTDB / filename):
            key = canonical(row["user_genome"])
            if key in taxonomy:
                raise ValueError(f"GTDB identifier collision: {key}")
            taxonomy[key] = row
    if len(taxonomy) != 252:
        raise ValueError(f"Expected 252 GTDB records; found {len(taxonomy)}")
    mags = read(GENES / "mag_gene_summary.tsv")
    candidates = read(CAND / "candidate_gene_details.tsv")
    hits = read(CAND / "candidate_hits_with_lengths.tsv")
    eligible = {}
    for row in mags:
        key = canonical(row["mag_id"])
        if key in eligible:
            raise ValueError(f"MAG identifier collision: {key}")
        if key not in taxonomy:
            raise ValueError(f"No GTDB match for {row['mag_id']}")
        eligible[key] = row
    if len(eligible) != 152:
        raise ValueError("Expected 152 annotated MAGs")

    def add_taxonomy(row):
        key = canonical(row["mag_id"])
        if key not in taxonomy:
            raise ValueError(f"No GTDB match for {row['mag_id']}")
        tax = taxonomy[key]
        return {
            **row,
            "display_mag_id": key,
            "gtdb_user_genome": tax["user_genome"],
            "classification": tax["classification"],
        }

    annotated_candidates = [add_taxonomy(row) for row in candidates]
    annotated_hits = [add_taxonomy(row) for row in hits]
    candidate_counts = Counter((canonical(row["mag_id"]) for row in candidates))
    k28504_genes = {}
    for row in hits:
        if row["KO"] == "K28504":
            k28504_genes.setdefault(canonical(row["mag_id"]), set()).add(row["gene_id"])
    mag_rows = []
    for key, row in sorted(eligible.items()):
        classification = taxonomy[key]["classification"]
        mag_rows.append(
            {
                "mag_id": row["mag_id"],
                "display_mag_id": key,
                "classification": classification,
                "completeness": row["completeness"],
                "contamination": row["contamination"],
                "predicted_genes": row["genes"],
                "candidate_genes": candidate_counts[key],
                "K28504_reported_genes": len(k28504_genes.get(key, set())),
                "taxonomy_screen": screening_reason(classification),
            }
        )
    screen_rows = []
    for key, tax in sorted(taxonomy.items()):
        reason = screening_reason(tax["classification"])
        if reason:
            screen_rows.append(
                {
                    "gtdb_user_genome": tax["user_genome"],
                    "display_mag_id": key,
                    "classification": tax["classification"],
                    "included_in_152_annotation": "YES" if key in eligible else "NO",
                    "candidate_genes": (
                        candidate_counts[key] if key in eligible else "NOT_SEARCHED"
                    ),
                    "screening_reason": reason,
                }
            )
    OUT.mkdir(exist_ok=False)
    extra = ["display_mag_id", "gtdb_user_genome", "classification"]
    write(
        OUT / "candidate_genes_with_taxonomy.tsv",
        list(candidates[0]) + extra,
        annotated_candidates,
    )
    write(
        OUT / "candidate_hits_with_taxonomy.tsv", list(hits[0]) + extra, annotated_hits
    )
    write(OUT / "all_152_MAGs_annotation_and_taxonomy.tsv", list(mag_rows[0]), mag_rows)
    screen_fields = [
        "gtdb_user_genome",
        "display_mag_id",
        "classification",
        "included_in_152_annotation",
        "candidate_genes",
        "screening_reason",
    ]
    write(OUT / "taxonomy_screen_all252.tsv", screen_fields, screen_rows)
    print("mag_id\tlength_aa\tscore\tpartial\tclassification", flush=True)
    for row in annotated_hits:
        if row["KO"] == "K28504":
            print(
                "\t".join(
                    [
                        row["display_mag_id"],
                        row["protein_length_aa"],
                        row["score"],
                        row["prodigal_partial"],
                        row["classification"],
                    ]
                ),
                flush=True,
            )
    with (OUT / "output_sha256.tsv").open("w") as stream:
        stream.write("filename\tsha256\n")
        for path in sorted(OUT.glob("*.tsv")):
            if path.name != "output_sha256.tsv":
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
