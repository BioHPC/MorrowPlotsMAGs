#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import sys
from datetime import datetime, timezone

REV = workdir()
GENES = (
    REV
    / "results/fixed252_cgt70_conlt10"
    / configured_path("functional_genes_20261013T154353493912Z")
)
SEARCH = GENES / configured_path("amo_reference_search_20261015T142552351125Z")
PANEL = GENES / configured_path("nitrification_panel_20261015T141904934697Z")
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = GENES / f"aoa_validation_{TAG}"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def fasta_records(path):
    name, sequence = (None, [])
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield (name, "".join(sequence))
                name = line[1:].split()[0]
                sequence = []
            else:
                sequence.append(line.strip())
    if name is not None:
        yield (name, "".join(sequence))


def main():
    hits_path = SEARCH / "reference_hits_with_taxonomy.tsv"
    counts_path = PANEL / "panel_counts_all152.tsv"
    proteins_path = SEARCH / "reference_hit_proteins.faa"
    for path in (hits_path, counts_path, proteins_path):
        if not path.is_file():
            raise FileNotFoundError(path)
    hits = read_table(hits_path)
    panel = read_table(counts_path)
    panel_by_mag = {}
    for row in panel:
        if row["mag_id"] in panel_by_mag:
            raise ValueError(f"Duplicate MAG: {row['mag_id']}")
        panel_by_mag[row["mag_id"]] = row
    by_gene = {}
    for row in hits:
        if row["reference_group"] != "archaeal_AmoA":
            continue
        by_gene.setdefault(row["gene_id"], []).append(row)
    sequences = {}
    for gene, sequence in fasta_records(proteins_path):
        if gene in sequences:
            raise ValueError(f"Duplicate protein ID: {gene}")
        sequences[gene] = sequence.rstrip("*")
    long_lengths = {216, 231}
    fragment_lengths = {93, 120, 136, 164}
    evidence = []
    mag_categories = {}
    categories = {"long_candidate": [], "partial_candidate": [], "short_fragment": []}
    for gene in sorted(by_gene):
        matches = by_gene[gene]
        if {r["reference_id"] for r in matches} != {"AOA_Nmar", "AOA_Ngar"}:
            raise ValueError(f"Unexpected reference matches: {gene}")
        if len(matches) != 2:
            raise ValueError(f"Unexpected hit count: {gene}")
        first = matches[0]
        mag = first["mag_id"]
        if mag not in panel_by_mag:
            raise ValueError(f"MAG missing from panel: {mag}")
        if "f__Nitrososphaeraceae" not in first["classification"]:
            raise ValueError(f"Unexpected candidate taxonomy: {gene}")
        if gene not in sequences:
            raise ValueError(f"Protein missing: {gene}")
        sequence = sequences[gene]
        if "*" in sequence:
            raise ValueError(f"Internal stop: {gene}")
        length = len(sequence)
        if any((int(r["candidate_length"]) != length for r in matches)):
            raise ValueError(f"Length mismatch: {gene}")
        if length in long_lengths:
            category = "long_candidate"
        elif length in fragment_lengths:
            category = "partial_candidate"
        elif length == 37:
            category = "short_fragment"
        else:
            raise ValueError(f"Unexpected candidate length: {gene} {length}")
        best = max(matches, key=lambda r: float(r["bitscore"]))
        counts = panel_by_mag[mag]
        categories[category].append(gene)
        mag_categories.setdefault(mag, []).append(category)
        evidence.append(
            {
                "gene_id": gene,
                "mag_id": mag,
                "display_mag_id": first["display_mag_id"],
                "classification": first["classification"],
                "length_aa": length,
                "sequence_category": category,
                "phylogeny_input": "YES" if category == "long_candidate" else "NO",
                "best_seed_reference": best["reference_id"],
                "identity_percent": best["identity_percent"],
                "reference_span_percent": best["reference_span_percent"],
                "candidate_span_percent": best["candidate_span_percent"],
                "evalue": best["evalue"],
                "bitscore": best["bitscore"],
                "MAG_K28504_accepted_genes": counts["K28504_accepted_genes"],
                "MAG_K10945_accepted_genes": counts["K10945_accepted_genes"],
                "MAG_K10946_accepted_genes": counts["K10946_accepted_genes"],
            }
        )
    expected = {"long_candidate": 25, "partial_candidate": 4, "short_fragment": 1}
    for category, number in expected.items():
        if len(categories[category]) != number:
            raise ValueError(f"Unexpected {category} count")
    if len(mag_categories) != 28:
        raise ValueError("Expected 28 MAGs with reference hits")
    OUT.mkdir(parents=True, exist_ok=False)
    write_table(OUT / "amoA_gene_evidence.tsv", list(evidence[0]), evidence)
    mag_rows = []
    for mag, row in sorted(panel_by_mag.items()):
        if "f__Nitrososphaeraceae" not in row["classification"]:
            continue
        found = mag_categories.get(mag, [])
        mag_rows.append(
            {
                "mag_id": mag,
                "display_mag_id": row["display_mag_id"],
                "classification": row["classification"],
                "completeness": row["completeness"],
                "contamination": row["contamination"],
                "amoA_long_candidates": found.count("long_candidate"),
                "amoA_partial_candidates": found.count("partial_candidate"),
                "amoA_short_fragments": found.count("short_fragment"),
                "amoA_reference_screen": "HIT_DETECTED" if found else "NOT_DETECTED",
                "K28504_accepted_genes": row["K28504_accepted_genes"],
                "K10945_accepted_genes": row["K10945_accepted_genes"],
                "K10946_accepted_genes": row["K10946_accepted_genes"],
            }
        )
    if not mag_rows:
        raise ValueError("No Nitrososphaeraceae MAGs found")
    write_table(OUT / "aoa_MAG_evidence.tsv", list(mag_rows[0]), mag_rows)
    for category, genes in categories.items():
        with (OUT / f"amoA_{category}s.faa").open("w") as handle:
            for gene in genes:
                handle.write(f">{gene}\n{sequences[gene]}\n")
    (OUT / "README.txt").write_text(
        "Scope: Nitrososphaeraceae among the 152 quality-eligible MAGs.\nReference matches support candidate identification; phylogenetic validation is pending.\nLong candidates: the 25 observed proteins of 216 or 231 aa.\nPartial candidates: four observed proteins of 93–164 aa.\nShort fragment: one 37-aa protein; excluded from tree input.\nLength categories are dataset-specific, not universal thresholds.\nLong does not guarantee that gene prediction is complete.\nK10945 and K10946 are shared methane/ammonia monooxygenase subunit annotations, not independently validated AmoB/AmoC calls.\nKOfam counts are per MAG, not per AmoA candidate.\nNOT_DETECTED means no hit in the six-reference protein search under the recorded settings; it does not establish gene absence.\nMAG counts include related genomes before dereplication.\nOriginal sequence identifiers are retained; display_mag_id contains shortened SG names.\n"
    )
    with (OUT / "output_sha256.tsv").open("w") as handle:
        handle.write("file\tsha256\n")
        for path in sorted(OUT.iterdir()):
            if path.name != "output_sha256.tsv":
                handle.write(f"{path.name}\t{sha(path)}\n")
    print("OUTPUT_DIRECTORY=%s" % (OUT,))


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
