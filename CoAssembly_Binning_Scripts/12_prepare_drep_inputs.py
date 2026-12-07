#!/usr/bin/env python3
"""Validate a frozen CheckM run and prepare dRep inputs."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import argparse
import csv
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

REVISION = workdir()


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path, columns):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(columns) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        return list(reader)


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--checkm-run",
        type=Path,
        default=REVISION / configured_path("results/checkm_fixed252_20260928T212446Z"),
    )
    parser.add_argument("--min-completeness", type=float, default=70.0)
    parser.add_argument("--max-contamination", type=float, default=10.0)
    args = parser.parse_args()
    if not 0 <= args.min_completeness <= 100 or not 0 < args.max_contamination <= 100:
        parser.error("Invalid completeness or contamination cutoff")
    run = args.checkm_run.resolve(strict=True)
    tag = f"cgt{args.min_completeness:g}_conlt{args.max_contamination:g}"
    output = REVISION / "inputs" / f"drep_{run.name}_{tag}"
    status = 1
    qa_path = run / "qa_summary.tsv"
    manifest_path = run / "bin_manifest.tsv"
    qa = read_tsv(
        qa_path,
        (
            "Bin Id",
            "Completeness",
            "Contamination",
            "Strain heterogeneity",
            "Genome size (bp)",
            "N50 (contigs)",
        ),
    )
    manifest = read_tsv(manifest_path, ("group", "bin_id", "source_path", "sha256"))
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    if len(qa) != 252 or len(manifest) != 252:
        raise ValueError(
            f"Expected 252 QA and manifest rows; found {len(qa)} and {len(manifest)}"
        )
    qids = [row["Bin Id"] for row in qa]
    mids = [row["bin_id"] for row in manifest]
    if len(set(qids)) != 252 or len(set(mids)) != 252 or set(qids) != set(mids):
        raise ValueError("CheckM IDs and manifest IDs must match uniquely")
    if len({row["sha256"] for row in manifest}) != 252:
        raise ValueError("Two or more manifest FASTAs have identical checksums")
    by_id = {row["Bin Id"]: row for row in qa}
    all_rows = []
    eligible = []
    genome_info = []
    fasta_paths = []
    for entry in manifest:
        mag = entry["bin_id"]
        q = by_id[mag]
        fasta = run / "input_mags" / f"{mag}.fa"
        if not fasta.is_file() or fasta.stat().st_size == 0:
            raise ValueError(f"Missing or empty frozen FASTA: {fasta}")
        if sha256(fasta) != entry["sha256"]:
            raise ValueError(f"Frozen FASTA checksum differs from manifest: {fasta}")
        values = [
            float(q[key])
            for key in ("Completeness", "Contamination", "Strain heterogeneity")
        ]
        completeness, contamination, strain = values
        if any((not math.isfinite(value) for value in values)):
            raise ValueError(f"Nonfinite CheckM value: {mag}")
        if not (
            0 <= completeness <= 100 and contamination >= 0 and (0 <= strain <= 100)
        ):
            raise ValueError(f"Invalid CheckM value: {mag}")
        reasons = []
        if completeness <= args.min_completeness:
            reasons.append("completeness_at_or_below_cutoff")
        if contamination >= args.max_contamination:
            reasons.append("contamination_at_or_above_cutoff")
        row = {
            "group": entry["group"],
            "mag_id": mag,
            "completeness": q["Completeness"],
            "contamination": q["Contamination"],
            "strain_heterogeneity": q["Strain heterogeneity"],
            "genome_size_bp": q["Genome size (bp)"],
            "n50_contigs_bp": q["N50 (contigs)"],
            "eligible": "NO" if reasons else "YES",
            "exclusion_reason": ";".join(reasons),
            "fasta_path": str(fasta),
            "source_path": entry["source_path"],
            "sha256": entry["sha256"],
        }
        all_rows.append(row)
        if not reasons:
            eligible.append(row)
            fasta_paths.append(str(fasta))
            genome_info.append(
                {
                    "genome": fasta.name,
                    "completeness": q["Completeness"],
                    "contamination": q["Contamination"],
                    "strain_heterogeneity": q["Strain heterogeneity"],
                }
            )
    if not eligible:
        raise ValueError("No genomes passed quality filtering")
    output.mkdir(parents=True)
    fields = list(all_rows[0])
    write_tsv(output / "all_mags_quality.tsv", fields, all_rows)
    write_tsv(output / "eligible_mags.tsv", fields, eligible)
    with (output / "drep_genomeInfo.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(genome_info[0]))
        writer.writeheader()
        writer.writerows(genome_info)
    (output / "genome_paths.txt").write_text("\n".join(fasta_paths) + "\n")
    counts = Counter((row["group"] for row in all_rows))
    kept = Counter((row["group"] for row in eligible))
    write_tsv(
        output / "group_counts.tsv",
        ("group", "all_bins", "eligible", "excluded"),
        [
            {
                "group": group,
                "all_bins": counts[group],
                "eligible": kept[group],
                "excluded": counts[group] - kept[group],
            }
            for group in sorted(counts)
        ],
    )
    summary = {
        "checkm_run": str(run),
        "quality_filter": {
            "completeness_greater_than": args.min_completeness,
            "contamination_less_than": args.max_contamination,
        },
        "all_bins": len(all_rows),
        "eligible": len(eligible),
        "excluded": len(all_rows) - len(eligible),
        "input_sha256": {
            "qa_summary.tsv": sha256(qa_path),
            "bin_manifest.tsv": sha256(manifest_path),
        },
        "output_sha256": {
            name: sha256(output / name)
            for name in (
                "all_mags_quality.tsv",
                "eligible_mags.tsv",
                "drep_genomeInfo.csv",
                "genome_paths.txt",
                "group_counts.tsv",
            )
        },
    }
    (output / "provenance.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"OUTPUT_DIRECTORY={output}")
    status = 0
    return status


if __name__ == "__main__":
    sys.exit(main())
