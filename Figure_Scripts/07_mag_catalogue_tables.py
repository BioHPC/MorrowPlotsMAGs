#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import json
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

REV = workdir()
CHECKM = REV / configured_path("results/checkm_fixed252_20260928T212446Z")
DREP = REV / "deliverables/fixed252_cgt70_conlt10/ani99"
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = DREP.parent / f"mag_catalogue_tables_{TAG}"
INPUTS = {}


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def record(path):
    path = Path(path)
    value = sha(path)
    INPUTS[str(path)] = value
    return value


def rows(path):
    record(path)
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def clean_id(value):
    value = value.strip()
    for suffix in (".fasta", ".fna", ".fa"):
        if value.endswith(suffix):
            value = value[: -len(suffix)]
            break
    for crop in ("CCC", "COA", "CS"):
        for old in (f"sod_grass_{crop}_Control", f"sg_{crop}_Control"):
            if value == old or value.startswith((old + ".", old + "_")):
                value = f"SG_{crop}" + value[len(old) :]
    return value


def keyed(data, field):
    result = {}
    for row in data:
        key = clean_id(row[field])
        if not key or key in result:
            raise ValueError(f"Empty or duplicate ID in {field}: {key!r}")
        result[key] = row
    return result


def find_taxonomy():
    candidates = sorted((REV / "logs").glob("44_build_itol_all252_*.log"), reverse=True)
    for path in candidates:
        text = path.read_text()
        messages = [line.split("\t")[-1].strip() for line in text.splitlines()]
        if "STATUS=SUCCESS" not in messages:
            continue
        if "FINAL_EXIT_STATUS=0" not in messages:
            continue
        directories = [
            line.split("=", 1)[1]
            for line in messages
            if line.startswith("OUTPUT_DIRECTORY=")
        ]
        if not directories:
            continue
        table = Path(directories[-1]) / "tree_membership.tsv"
        if not table.is_file():
            continue
        record(path)
        return table
    raise FileNotFoundError(
        "Cannot locate tree_membership.tsv from a successful 44_build_itol_all252 run."
    )


def fasta_stats(path):
    lengths = []
    current = None
    with path.open() as stream:
        for line in stream:
            if line.startswith(">"):
                if current is not None:
                    lengths.append(current)
                current = 0
            elif line.strip():
                if current is None:
                    raise ValueError(f"Sequence before FASTA header: {path}")
                current += len("".join(line.split()))
    if current is not None:
        lengths.append(current)
    if not lengths or min(lengths) <= 0:
        raise ValueError(f"Empty FASTA or sequence: {path}")
    lengths.sort(reverse=True)
    total = sum(lengths)
    cumulative = 0
    for rank, length in enumerate(lengths, 1):
        cumulative += length
        if cumulative * 2 >= total:
            return (total, rank)


def write_table(path, fields, data):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(data)


def main():
    manifest = keyed(rows(CHECKM / "bin_manifest.tsv"), "bin_id")
    quality = keyed(rows(CHECKM / "qa_summary.tsv"), "Bin Id")
    taxonomy = keyed(rows(find_taxonomy()), "mag_id")
    mapping = keyed(
        rows(DREP / "original_mag_to_ani99_representative.tsv"), "original_mag"
    )
    membership = keyed(rows(DREP / "cluster_membership.tsv"), "member_mag")
    ids = set(manifest)
    if len(ids) != 252:
        raise ValueError(f"Expected 252 bins; found {len(ids)}")
    for label, data in (
        ("CheckM", quality),
        ("GTDB", taxonomy),
        ("ANI99 mapping", mapping),
    ):
        if set(data) != ids:
            raise ValueError(
                f"{label} ID mismatch: missing={sorted(ids - set(data))}; extra={sorted(set(data) - ids)}"
            )
    eligible = {
        key
        for key in ids
        if float(quality[key]["Completeness"]) > 70
        and float(quality[key]["Contamination"]) < 10
    }
    if len(eligible) != 152 or set(membership) != eligible:
        raise ValueError("Expected exactly 152 eligible cluster members")
    clusters = defaultdict(list)
    for key in sorted(eligible):
        row = mapping[key]
        member = membership[key]
        rep = clean_id(row["representative_mag"])
        if rep not in eligible:
            raise ValueError(f"Invalid representative for {key}: {rep}")
        if row["cluster_id"] != member["cluster_id"] or rep != clean_id(
            member["representative_mag"]
        ):
            raise ValueError(f"Mapping/membership disagreement: {key}")
        clusters[row["cluster_id"]].append(key)
    representative_ids = set()
    for cluster, members in clusters.items():
        reps = {clean_id(mapping[k]["representative_mag"]) for k in members}
        if len(reps) != 1:
            raise ValueError(f"Multiple representatives: {cluster}")
        rep = next(iter(reps))
        if rep not in members:
            raise ValueError(f"Representative outside cluster: {cluster}")
        representative_ids.add(rep)
    if len(clusters) != 126 or len(representative_ids) != 126:
        raise ValueError("Expected 126 ANI99 clusters and representatives")
    fields = [
        "Bin label",
        "Bin group",
        "Domain",
        "Taxonomy",
        "Completeness",
        "Contamination",
        "rrna_23S",
        "rrna_16S",
        "rrna_5S",
        "trna_count",
        "Quality",
        "Genome Size (bp)",
        "Contigs",
        "Length_bp",
        "L50",
        "N50",
        "GC %",
        "Original bin ID",
        "Quality eligible (>70%, <10%)",
        "Exclusion reason",
        "ANI99 cluster",
        "ANI99 representative",
        "Is ANI99 representative",
        "ANI99 cluster size",
        "Cluster source-group count",
        "Cluster source groups",
        "Cluster member IDs",
        "dRep selection score",
        "FASTA SHA256",
    ]
    output_rows = []
    for number, key in enumerate(sorted(ids), 1):
        source = manifest[key]
        q = quality[key]
        m = mapping[key]
        passed = key in eligible
        if m["quality_eligible"] != ("YES" if passed else "NO"):
            raise ValueError(f"Eligibility mismatch: {key}")
        for field, qfield in (
            ("completeness", "Completeness"),
            ("contamination", "Contamination"),
        ):
            if abs(float(m[field]) - float(q[qfield])) > 1e-06:
                raise ValueError(f"CheckM/mapping mismatch: {key} {field}")
        original_id = source["bin_id"]
        fasta = CHECKM / "input_mags" / f"{original_id}.fa"
        if not fasta.is_file():
            fasta = Path(source["source_path"])
        digest = record(fasta)
        if digest != source["sha256"]:
            raise ValueError(f"FASTA checksum mismatch: {key}")
        length, l50 = fasta_stats(fasta)
        if length != int(q["Genome size (bp)"]):
            raise ValueError(f"FASTA/CheckM genome size mismatch: {key}")
        classification = taxonomy[key]["classification"].strip()
        ranks = dict(
            (
                token.split("__", 1)
                for token in classification.split(";")
                if "__" in token
            )
        )
        cluster = m["cluster_id"] if passed else ""
        members = clusters[cluster] if passed else []
        groups = sorted({manifest[k]["group"] for k in members})
        rep = clean_id(m["representative_mag"]) if passed else "NA"
        row = {
            "Bin label": key,
            "Bin group": source["group"],
            "Domain": ranks.get("d") or "Unclassified",
            "Taxonomy": ";".join(
                (
                    token
                    for token in classification.split(";")
                    if token and (not token.startswith("d__"))
                )
            )
            or "Unclassified",
            "Completeness": q["Completeness"],
            "Contamination": q["Contamination"],
            "rrna_23S": "NA",
            "rrna_16S": "NA",
            "rrna_5S": "NA",
            "trna_count": "NA",
            "Quality": "NA",
            "Genome Size (bp)": q["Genome size (bp)"],
            "Contigs": q["# contigs"],
            "Length_bp": length,
            "L50": l50,
            "N50": q["N50 (contigs)"],
            "GC %": q["GC"],
            "Original bin ID": original_id,
            "Quality eligible (>70%, <10%)": "YES" if passed else "NO",
            "Exclusion reason": m["exclusion_reason"] if not passed else "",
            "ANI99 cluster": cluster or "NA",
            "ANI99 representative": rep,
            "Is ANI99 representative": "YES" if key in representative_ids else "NO",
            "ANI99 cluster size": len(members) if passed else "NA",
            "Cluster source-group count": len(groups) if passed else "NA",
            "Cluster source groups": ";".join(groups) if passed else "NA",
            "Cluster member IDs": ";".join(members) if passed else "NA",
            "dRep selection score": (
                membership[key]["selection_score"] if passed else "NA"
            ),
            "FASTA SHA256": digest,
        }
        output_rows.append(row)
    catalogue = [row for row in output_rows if row["Is ANI99 representative"] == "YES"]
    OUT.mkdir(parents=True, exist_ok=False)
    write_table(OUT / "Supplementary_Table_All_252_Bins.tsv", fields, output_rows)
    write_table(OUT / "Supplementary_Table_ANI99_MAG_Catalogue.tsv", fields, catalogue)
    provenance = {
        "input_sha256": INPUTS,
        "all_bins": len(output_rows),
        "eligible_bins": len(eligible),
        "representatives": len(catalogue),
        "quality_filter": "Completeness >70%; contamination <10%",
        "notes": [
            "RNA counts and Quality are NA pending updated RNA assessment.",
            "NA does not mean a gene is absent.",
            "Eligibility is separate from a MIMAG quality classification.",
            "Taxonomy comes from the all252 GTDB-derived tree membership table.",
            "Length_bp and L50 are calculated from checksum-verified FASTAs.",
            "L50 counts FASTA records; N50 and Contigs are CheckM values.",
            "Excluded bins have no ANI99 cluster assignment.",
            "Bin label uses shortened SG names; Original bin ID preserves provenance.",
        ],
    }
    metadata = REV / "metadata" / f"49_catalogue_tables_{TAG}.json"
    metadata.parent.mkdir(parents=True, exist_ok=True)
    metadata.write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"OUTPUT_DIRECTORY={OUT}")


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
