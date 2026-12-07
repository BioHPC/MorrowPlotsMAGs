#!/usr/bin/env python3
"""Prepare the quality-filtered AOA-lineage MAG tree and reference inventory."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
from collections import Counter, defaultdict
from datetime import datetime, timezone
from Bio import Phylo

revision = workdir()
base = revision / "results/fixed252_cgt70_conlt10"
genes = base / configured_path("functional_genes_20261013T154353493912Z")
taxonomy_file = genes / configured_path(
    "candidate_taxonomy_20261015T141315038371Z/all_152_MAGs_annotation_and_taxonomy.tsv"
)
evidence_file = genes / configured_path(
    "aoa_validation_20261015T144444879237Z/aoa_MAG_evidence.tsv"
)
accepted_file = genes / configured_path(
    "annotation_audit_20261015T135104166222Z/kofam_accepted_assignments.tsv"
)
gtdb = base / configured_path("gtdbtk_all252_20261005T141920889465946Z")
gtdb_summary = gtdb / "classify/gtdbtk.ar53.summary.tsv"
placement_tree_file = gtdb / "classify/gtdbtk.ar53.classify.tree"
mag_tree_file = base / configured_path(
    "itol_all252_20261006T140429019665Z/ar53/all252_ar53.unrooted.tree"
)
tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
out = genes / f"aoa_heatmap_inputs_{tag}"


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


def unique_index(rows, key):
    result = {}
    for row in rows:
        value = row[key]
        if value in result:
            raise ValueError(f"Duplicate {key}: {value}")
        result[value] = row
    return result


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


print("STATUS=STARTED", flush=True)
inputs = [
    taxonomy_file,
    evidence_file,
    accepted_file,
    gtdb_summary,
    placement_tree_file,
    mag_tree_file,
]
for path in inputs:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty input: {path}")
taxonomy = read_table(taxonomy_file)
unique_index(taxonomy, "mag_id")
selected = [
    row
    for row in taxonomy
    if "f__Nitrososphaeraceae" in row["classification"].split(";")
    and float(row["completeness"]) > 70
    and (float(row["contamination"]) < 10)
]
selected.sort(key=lambda row: row["display_mag_id"])
if len(selected) != 36:
    raise ValueError(
        f"Expected 36 eligible Nitrososphaeraceae MAGs; found {len(selected)}"
    )
selected_ids = {row["mag_id"] for row in selected}
display_ids = [row["display_mag_id"] for row in selected]
if len(set(display_ids)) != len(display_ids):
    raise ValueError("Display MAG IDs are not unique")
evidence = unique_index(read_table(evidence_file), "mag_id")
missing_evidence = selected_ids - evidence.keys()
if missing_evidence:
    raise ValueError(f"Missing evidence rows: {sorted(missing_evidence)}")
tree = Phylo.read(str(mag_tree_file), "newick")
tips = [tip.name for tip in tree.get_terminals()]
if len(set(tips)) != len(tips):
    raise ValueError("Duplicate tree tip names")
missing_tips = selected_ids - set(tips)
if missing_tips:
    raise ValueError(f"MAGs absent from tree: {sorted(missing_tips)}")
for tip in list(tree.get_terminals()):
    if tip.name not in selected_ids:
        tree.prune(tip)
if {tip.name for tip in tree.get_terminals()} != selected_ids:
    raise ValueError("Pruned tree does not match the selected MAG set")
placement = Phylo.read(str(placement_tree_file), "newick")
placement_tips = {tip.name for tip in placement.get_terminals()}
ref_mags = defaultdict(set)
ref_taxonomy = defaultdict(set)
ref_sources = defaultdict(set)
summary = unique_index(read_table(gtdb_summary), "user_genome")
missing_summary = selected_ids - summary.keys()
if missing_summary:
    raise ValueError(f"Missing GTDB rows: {sorted(missing_summary)}")
for mag in sorted(selected_ids):
    row = summary[mag]
    for accession_field, taxonomy_field, source in [
        ("closest_genome_reference", "closest_genome_taxonomy", "closest_genome"),
        (
            "closest_placement_reference",
            "closest_placement_taxonomy",
            "closest_placement",
        ),
    ]:
        accession = row.get(accession_field, "").strip()
        if accession in {"", "N/A", "NA", "-"}:
            continue
        ref_mags[accession].add(mag)
        ref_sources[accession].add(source)
        classification = row.get(taxonomy_field, "").strip()
        if classification not in {"", "N/A", "NA", "-"}:
            ref_taxonomy[accession].add(classification)
reference_rows = []
for accession in sorted(ref_mags):
    matches = [
        tip
        for tip in (accession, "RS_" + accession, "GB_" + accession)
        if tip in placement_tips
    ]
    reference_rows.append(
        {
            "accession": accession,
            "tree_tip": ";".join(matches),
            "in_placement_tree": "YES" if matches else "NO",
            "associated_MAGs": len(ref_mags[accession]),
            "reference_source": ";".join(sorted(ref_sources[accession])),
            "classification": " | ".join(sorted(ref_taxonomy[accession])),
            "mag_ids": ";".join(sorted(ref_mags[accession])),
        }
    )
out.mkdir(parents=True, exist_ok=False)
manifest = []
status_counts = Counter()
for row in selected:
    mag = row["mag_id"]
    ev = evidence[mag]
    long_count = int(ev["amoA_long_candidates"])
    partial_count = int(ev["amoA_partial_candidates"])
    fragment_count = int(ev["amoA_short_fragments"])
    if long_count:
        status = "LONG_CANDIDATE"
    elif partial_count:
        status = "PARTIAL_CANDIDATE"
    elif fragment_count:
        status = "SHORT_FRAGMENT_ONLY"
    else:
        status = "NOT_DETECTED"
    status_counts[status] += 1
    manifest.append(
        {
            "mag_id": mag,
            "display_mag_id": row["display_mag_id"],
            "classification": row["classification"],
            "completeness": row["completeness"],
            "contamination": row["contamination"],
            "amoA_evidence": status,
            "amoA_long_candidates": long_count,
            "amoA_partial_candidates": partial_count,
            "amoA_short_fragments": fragment_count,
            "amoB_shared_profile_hits": ev["K10945_accepted_genes"],
            "amoC_shared_profile_hits": ev["K10946_accepted_genes"],
        }
    )
write_table(out / "selected_MAGs.tsv", list(manifest[0]), manifest)
write_table(
    out / "reference_candidates.tsv",
    [
        "accession",
        "tree_tip",
        "in_placement_tree",
        "associated_MAGs",
        "reference_source",
        "classification",
        "mag_ids",
    ],
    reference_rows,
)
Phylo.write(
    tree,
    str(out / "aoa_36_MAGs.original_ids.newick"),
    "newick",
    format_branch_length="%1.10g",
)
display_map = {row["mag_id"]: row["display_mag_id"] for row in selected}
for tip in tree.get_terminals():
    tip.name = display_map[tip.name]
Phylo.write(
    tree,
    str(out / "aoa_36_MAGs.display_ids.newick"),
    "newick",
    format_branch_length="%1.10g",
)
write_table(
    out / "input_checksums.tsv",
    ["path", "sha256"],
    [{"path": str(path), "sha256": sha(path)} for path in inputs],
)
(out / "README.txt").write_text(
    "Working subset: 36 quality-eligible Nitrososphaeraceae MAGs.\nTree pruned from the existing archaeal MAG tree; not rerooted.\nReference candidates are inventoried but not yet added to this tree.\nK10945/K10946 counts are shared monooxygenase-profile evidence;\nthey are not yet independently validated archaeal amoB/amoC calls.\nAmoA status retains the existing reference-search evidence classes.\n"
)
print("SELECTED_MAGS=" + str(len(manifest)))
print("TREE_TIPS=" + str(len(tree.get_terminals())))
for status, count in sorted(status_counts.items()):
    print(f"AMOA_STATUS={status}\tMAGS={count}")
print("\nREFERENCE_CANDIDATES_BEGIN")
for row in reference_rows:
    print(
        f"{row['accession']}\tTREE={row['in_placement_tree']}\tMAGS={row['associated_MAGs']}\t{row['classification']}"
    )
print("REFERENCE_CANDIDATES_END")
print("\nACCEPTED_KOFAM_FORMAT_BEGIN")
with accepted_file.open() as handle:
    for index, line in enumerate(handle):
        print(line.rstrip())
        if index == 3:
            break
print("ACCEPTED_KOFAM_FORMAT_END")
print("OUTPUT_DIRECTORY=" + str(out))
print("STATUS=SUCCESS")
