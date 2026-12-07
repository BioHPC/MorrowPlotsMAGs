#!/usr/bin/env python3
"""Export validated 99% and 95% dRep results for the corrected MAG set."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

REVISION = workdir()
DEFAULT_INPUT = REVISION / configured_path(
    "inputs/drep_checkm_fixed252_20260928T212446Z_cgt70_conlt10"
)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_table(path, separator, fields):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter=separator)
        missing = set(fields) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"Missing {sorted(missing)} in {path}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"No data rows in {path}")
    return (rows, reader.fieldnames)


def keyed(rows, key, path):
    result = {}
    for row in rows:
        value = row[key]
        if not value or value in result:
            raise ValueError(f"Missing or repeated {key}={value!r} in {path}")
        result[value] = row
    return result


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def summary_from_file(path, ani):
    rows, _ = read_table(path, "\t", ("metric", "value"))
    values = keyed(rows, "metric", path)
    values = {key: row["value"] for key, row in values.items()}
    expected = {
        "secondary_ani": f"0.{ani}",
        "input_genomes": "152",
        "clustered_genomes": "152",
        "scored_genomes": "152",
        "quality_min_completeness_exclusive": "70",
        "quality_max_contamination_exclusive": "10",
    }
    for key, value in expected.items():
        if values.get(key) != value:
            raise ValueError(f"{path}: {key}={values.get(key)!r}, expected {value!r}")
    result = Path(values["result_directory"]).resolve(strict=True)
    if result.parent != REVISION / "results" or not result.name.startswith(
        f"drep_fixed252_cgt70_conlt10_ani{ani}_"
    ):
        raise ValueError(f"Unexpected dRep result path: {result}")
    return (result, values)


def discover_summary(ani, supplied):
    if supplied:
        return supplied.resolve(strict=True)
    paths = sorted(
        (REVISION / "metadata").glob(f"24_run_drep_draft70_ani{ani}_*_summary.tsv")
    )
    if len(paths) != 1:
        raise ValueError(
            f"Expected one validated ani{ani} run summary, found {len(paths)}: "
            + ", ".join(map(str, paths))
            + f". Specify --ani{ani}-summary if needed."
        )
    return paths[0]


def export_one(ani, summary_path, input_rows, build, destination, log):
    result, run_stats = summary_from_file(summary_path, ani)
    checksum_path = summary_path.with_name(
        summary_path.name.replace("_summary.tsv", "_sha256.tsv")
    )
    prior_checks, _ = read_table(checksum_path, "\t", ("sha256", "path"))
    for item in prior_checks:
        path = Path(item["path"])
        if not path.is_file() or sha256(path) != item["sha256"]:
            raise ValueError(f"dRep output changed since the validated run: {path}")
    tables = result / "data_tables"
    cpath = tables / "Cdb.csv"
    spath = tables / "Sdb.csv"
    wpath = tables / "Wdb.csv"
    crows, _ = read_table(cpath, ",", ("genome", "secondary_cluster"))
    srows, sfields = read_table(spath, ",", ("genome", "score"))
    wrows, _ = read_table(wpath, ",", ("genome", "cluster", "score"))
    clusters_by_genome = keyed(crows, "genome", cpath)
    scores_by_genome = keyed(srows, "genome", spath)
    winners_by_genome = keyed(wrows, "genome", wpath)
    winners_by_cluster = keyed(wrows, "cluster", wpath)
    expected = {
        mag + ".fa" for mag, row in input_rows.items() if row["eligible"] == "YES"
    }
    if (
        len(expected) != 152
        or set(clusters_by_genome) != expected
        or set(scores_by_genome) != expected
    ):
        raise ValueError(f"ani{ani}: Cdb or Sdb does not match the 152 eligible MAGs")
    if set(winners_by_genome) - expected:
        raise ValueError(f"ani{ani}: Wdb contains an ineligible MAG")
    cluster_ids = {row["secondary_cluster"] for row in crows}
    if cluster_ids != set(winners_by_cluster):
        raise ValueError(f"ani{ani}: secondary clusters differ from Wdb clusters")
    if len(wrows) != int(run_stats["representative_genomes"]):
        raise ValueError(f"ani{ani}: Wdb count differs from run summary")
    members = defaultdict(list)
    for genome, row in clusters_by_genome.items():
        members[row["secondary_cluster"]].append(genome)
    for cluster, winner in winners_by_cluster.items():
        genome = winner["genome"]
        if genome not in members[cluster]:
            raise ValueError(f"ani{ani}: winner {genome} is not in cluster {cluster}")
        high = max((float(scores_by_genome[g]["score"]) for g in members[cluster]))
        score = float(scores_by_genome[genome]["score"])
        if not (
            math.isfinite(score)
            and math.isclose(score, high, rel_tol=1e-08, abs_tol=1e-06)
        ):
            raise ValueError(
                f"ani{ani}: winner does not have the highest score: {genome}"
            )
        if not math.isclose(
            float(winner["score"]), score, rel_tol=1e-08, abs_tol=1e-06
        ):
            raise ValueError(f"ani{ani}: Wdb and Sdb winner scores disagree: {genome}")
    folder = build / f"ani{ani}"
    fasta_folder = folder / "representative_mags"
    fasta_folder.mkdir(parents=True)
    representative_rows = []
    summary_rows = []
    for cluster in sorted(cluster_ids):
        genome = winners_by_cluster[cluster]["genome"]
        mag = Path(genome).stem
        q = input_rows[mag]
        source = result / "dereplicated_genomes" / genome
        if not source.is_file() or sha256(source) != q["sha256"]:
            raise ValueError(f"ani{ani}: missing or altered representative: {source}")
        copied = fasta_folder / genome
        shutil.copy2(source, copied)
        if sha256(copied) != q["sha256"]:
            raise ValueError(
                f"ani{ani}: exported representative checksum mismatch: {copied}"
            )
        group_names = sorted(
            {input_rows[Path(g).stem]["group"] for g in members[cluster]}
        )
        representative_rows.append(
            {
                "cluster_id": cluster,
                "representative_mag": mag,
                "source_group": q["group"],
                "selection_score": scores_by_genome[genome]["score"],
                "completeness": q["completeness"],
                "contamination": q["contamination"],
                "strain_heterogeneity": q["strain_heterogeneity"],
                "genome_size_bp": q["genome_size_bp"],
                "n50_contigs_bp": q["n50_contigs_bp"],
                "member_count": len(members[cluster]),
                "sha256": q["sha256"],
                "representative_fasta": str(
                    destination / f"ani{ani}" / "representative_mags" / genome
                ),
            }
        )
        summary_rows.append(
            {
                "cluster_id": cluster,
                "representative_mag": mag,
                "member_count": len(members[cluster]),
                "source_group_count": len(group_names),
                "cross_group": "YES" if len(group_names) > 1 else "NO",
                "source_groups": ";".join(group_names),
                "members": ";".join(sorted((Path(g).stem for g in members[cluster]))),
            }
        )
    membership_rows = []
    score_rows = []
    mapping_rows = []
    for mag in sorted(input_rows):
        q = input_rows[mag]
        genome = mag + ".fa"
        eligible = q["eligible"] == "YES"
        cluster = clusters_by_genome[genome]["secondary_cluster"] if eligible else ""
        rep = Path(winners_by_cluster[cluster]["genome"]).stem if eligible else ""
        is_rep = "YES" if eligible and mag == rep else "NO" if eligible else ""
        mapping_rows.append(
            {
                "original_mag": mag,
                "source_group": q["group"],
                "quality_eligible": q["eligible"],
                "exclusion_reason": q["exclusion_reason"],
                "completeness": q["completeness"],
                "contamination": q["contamination"],
                "cluster_id": cluster,
                "representative_mag": rep,
                "is_representative": is_rep,
                "original_fasta_sha256": q["sha256"],
            }
        )
        if not eligible:
            continue
        score = scores_by_genome[genome]["score"]
        membership_rows.append(
            {
                "cluster_id": cluster,
                "member_mag": mag,
                "source_group": q["group"],
                "representative_mag": rep,
                "is_representative": is_rep,
                "selection_score": score,
                "completeness": q["completeness"],
                "contamination": q["contamination"],
                "strain_heterogeneity": q["strain_heterogeneity"],
            }
        )
        score_row = {
            "cluster_id": cluster,
            "mag_id": mag,
            "source_group": q["group"],
            "representative_mag": rep,
            "is_representative": is_rep,
            "selection_score": score,
            "completeness": q["completeness"],
            "contamination": q["contamination"],
            "strain_heterogeneity": q["strain_heterogeneity"],
        }
        for field in sfields:
            if field not in ("genome", "score"):
                score_row["sdb_" + field] = scores_by_genome[genome][field]
        score_rows.append(score_row)
    if not (
        len(mapping_rows) == 252
        and len(membership_rows) == 152
        and (len(score_rows) == 152)
    ):
        raise ValueError(f"ani{ani}: exported row counts are incomplete")
    if len(representative_rows) != len(cluster_ids):
        raise ValueError(f"ani{ani}: representative count differs from cluster count")
    write_tsv(
        folder / "representatives.tsv",
        list(representative_rows[0]),
        representative_rows,
    )
    write_tsv(
        folder / "cluster_membership.tsv", list(membership_rows[0]), membership_rows
    )
    write_tsv(
        folder / "representative_selection_scores.tsv", list(score_rows[0]), score_rows
    )
    write_tsv(
        folder / f"original_mag_to_ani{ani}_representative.tsv",
        list(mapping_rows[0]),
        mapping_rows,
    )
    write_tsv(folder / "cluster_summary.tsv", list(summary_rows[0]), summary_rows)
    metrics = {
        "ani_threshold": f"0.{ani}",
        "original_bins": 252,
        "eligible": 152,
        "excluded": 100,
        "representatives": len(wrows),
        "clusters": len(cluster_ids),
        "singleton_clusters": sum((len(v) == 1 for v in members.values())),
        "multi_member_clusters": sum((len(v) > 1 for v in members.values())),
        "cross_group_clusters": sum(
            (row["cross_group"] == "YES" for row in summary_rows)
        ),
        "largest_cluster": max(map(len, members.values())),
    }
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ani99-summary", type=Path)
    parser.add_argument("--ani95-summary", type=Path)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT)
    args = parser.parse_args()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    destination = REVISION / "deliverables/fixed252_cgt70_conlt10"
    build = REVISION / "deliverables" / f".fixed252_cgt70_conlt10_build_{stamp}"
    status = 1
    if destination.exists():
        raise FileExistsError(f"Export already exists: {destination}")
    input_dir = args.input_dir.resolve(strict=True)
    source_file = input_dir / "all_mags_quality.tsv"
    provenance = json.loads((input_dir / "provenance.json").read_text())
    if provenance["all_bins"] != 252 or provenance["eligible"] != 152:
        raise ValueError("Prepared input counts differ from 252 and 152")
    if sha256(source_file) != provenance["output_sha256"]["all_mags_quality.tsv"]:
        raise ValueError("Prepared quality table checksum changed")
    input_list, _ = read_table(
        source_file,
        "\t",
        (
            "mag_id",
            "group",
            "eligible",
            "exclusion_reason",
            "completeness",
            "contamination",
            "strain_heterogeneity",
            "genome_size_bp",
            "n50_contigs_bp",
            "sha256",
        ),
    )
    input_rows = keyed(input_list, "mag_id", source_file)
    if (
        len(input_rows) != 252
        or sum((r["eligible"] == "YES" for r in input_list)) != 152
    ):
        raise ValueError("Prepared quality table has incorrect row counts")
    summary99 = discover_summary(99, args.ani99_summary)
    summary95 = discover_summary(95, args.ani95_summary)
    build.mkdir(parents=True)
    metrics99 = export_one(99, summary99, input_rows, build, destination, None)
    metrics95 = export_one(95, summary95, input_rows, build, destination, None)
    if metrics99["representatives"] < metrics95["representatives"]:
        raise ValueError("99% ANI produced fewer representatives than 95% ANI")
    write_tsv(
        build / "threshold_comparison.tsv",
        (
            "ani_threshold",
            "original_bins",
            "eligible",
            "excluded",
            "representatives",
            "clusters",
            "singleton_clusters",
            "multi_member_clusters",
            "cross_group_clusters",
            "largest_cluster",
        ),
        [metrics99, metrics95],
    )
    os.replace(build, destination)
    checksum_manifest = (
        REVISION / "metadata" / f"25_export_drep_fixed252_{stamp}_sha256.tsv"
    )
    with checksum_manifest.open("w") as handle:
        handle.write("sha256\tpath\n")
        for path in sorted((p for p in destination.rglob("*") if p.is_file())):
            handle.write(f"{sha256(path)}\t{path}\n")
    print(f"OUTPUT_DIRECTORY={destination}")
    status = 0
    return status


if __name__ == "__main__":
    sys.exit(main())
