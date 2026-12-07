#!/usr/bin/env python3
"""Export the existing ANI99 MAG-by-sample coverage results as a supplementary TSV.

Python 3.8+; standard library only. Does not map reads, change cutoffs, or edit inputs.
Run from Revision with: python CoAssembly_Binning_Scripts/21_21_export_mag_sample_coverage.py
If a header is unrecognized, the error lists all available headers. Override one with
--column 'metrics.mag_length_bp=YOUR_HEADER' (or 'qc.input_read_mates=YOUR_HEADER').
Counts are inherited alignment counts; they are not paired-end fragment counts.
"""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
import argparse
import csv
import hashlib
import json
import math
import re
import socket
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation
from pathlib import Path

DEFAULT_REVISION = workdir()
CATALOGUE = "fixed252_cgt70_conlt10"
ALIASES = {
    "mag_id": [
        "mag_id",
        "mag",
        "genome_id",
        "representative_mag_id",
        "representative_mag",
        "representative_id",
        "bin_id",
    ],
    "sample": ["sample", "sample_id"],
    "sample_group": ["sample_group", "coassembly_group", "group"],
    "mag_length_bp": [
        "mag_length_bp",
        "genome_length_bp",
        "genome_size_bp",
        "mag_genome_length_bp",
        "mag_total_bp",
        "mag_bp",
        "genome_bp",
        "total_length_bp",
        "reference_length_bp",
        "total_bp",
        "length_bp",
        "reference_bp",
    ],
    "mapped_read_alignments": [
        "mapped_read_alignments",
        "mapped_reads",
        "mapped_alignments",
        "mapped_read_mates",
        "numreads",
        "num_reads",
        "sum_numreads",
        "mapped_reads_count",
        "mapped_read_count",
        "read_alignments",
        "read_count",
    ],
    "mean_depth_x": [
        "mean_depth_x",
        "mean_depth",
        "mean_coverage_depth",
        "length_weighted_mean_depth_x",
    ],
    "breadth_percent": [
        "breadth_percent",
        "breadth_pct",
        "breadth_coverage_percent",
        "coverage_breadth_percent",
        "genome_breadth_percent",
    ],
    "input_read_mates": [
        "input_read_mates",
        "total_input_read_mates",
        "total_filtered_read_mates",
    ],
    "input_read_pairs": ["input_read_pairs", "total_input_read_pairs"],
    "filtered_bam_alignments": ["filtered_bam_alignments"],
    "relative_depth_within_catalogue_percent": [
        "relative_depth_within_catalogue_percent"
    ],
}
FIELDS = [
    "mag_id",
    "sample",
    "sample_group",
    "mag_length_bp",
    "mapped_read_alignments",
    "input_read_mates",
    "mean_depth_x",
    "breadth_percent",
    "rpkm_per_million_input_read_mates",
    "relative_depth_within_catalogue_percent",
]


def utc():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def norm(value):
    return re.sub("[^a-z0-9]", "", value.lower())


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        headers = reader.fieldnames or []
        if not headers or len(headers) != len(set((norm(h) for h in headers))):
            raise ValueError("Missing or duplicate headers in {}".format(path))
        rows = []
        for line_number, row in enumerate(reader, 2):
            if None in row or any((value is None for value in row.values())):
                raise ValueError("Malformed TSV row {} in {}".format(line_number, path))
            rows.append({key: value.strip() for key, value in row.items()})
    if not rows:
        raise ValueError("No data rows in {}".format(path))
    return (headers, rows)


def column(headers, rows, table, field, overrides, chosen, required=True):
    key = "{}.{}".format(table, field)
    if key in overrides:
        matches = [overrides[key]] if overrides[key] in headers else []
    else:
        names = {norm(name) for name in ALIASES[field]}
        matches = [name for name in headers if norm(name) in names]
    if len(matches) > 1 and all(
        (len({row[name] for name in matches}) == 1 for row in rows)
    ):
        matches = matches[:1]
    if len(matches) != 1:
        if not matches and (not required) and (key not in overrides):
            return None
        raise ValueError(
            'Cannot unambiguously identify {}. Matches: {}.\nAvailable headers: {}\nUse --column "{}=EXACT_HEADER" if the intended column exists. Do not substitute read pairs for read mates or infer reads from depth.'.format(
                key, matches, headers, key
            )
        )
    chosen[key] = matches[0]
    return matches[0]


def integer(value, label, positive=False):
    try:
        number = Decimal(value.replace(",", ""))
        valid = (
            number.is_finite()
            and number == number.to_integral_value()
            and (number >= (1 if positive else 0))
        )
        if valid:
            return int(number)
    except (InvalidOperation, ValueError):
        pass
    raise ValueError("Invalid integer {}={!r}".format(label, value))


def nonnegative(value, label):
    try:
        number = float(value.replace(",", ""))
        if math.isfinite(number) and number >= 0:
            return number
    except ValueError:
        pass
    raise ValueError("Invalid number {}={!r}".format(label, value))


def identifier(value, label):
    if not value or value.lower() in {"na", "nan", "none", "null", "-"}:
        raise ValueError("Missing identifier {}".format(label))
    return value


def natural(value):
    return tuple(
        (
            (0, int(part)) if part.isdigit() else (1, part.lower())
            for part in re.split("(\\d+)", value)
        )
    )


def main(args, log, tag):
    revision = args.revision_root.resolve()
    abundance = revision / "results" / CATALOGUE / "mag_abundance_ani99"
    metrics_path = (args.metrics or abundance / "mag_sample_metrics.tsv").resolve()
    qc_path = (args.qc or abundance / "sample_mapping_qc.tsv").resolve()
    out = (
        args.output_dir
        or revision / "deliverables" / CATALOGUE / ("mag_sample_coverage_ani99_" + tag)
    ).resolve()
    if out.exists():
        raise FileExistsError(
            "Output already exists; no files overwritten: {}".format(out)
        )
    overrides = {}
    for item in args.column:
        key, sep, value = item.partition("=")
        if not sep or not value or key in overrides:
            raise ValueError("Invalid or repeated --column argument: {}".format(item))
        overrides[key] = value
    sources = []
    for path in (Path(__file__).resolve(), metrics_path, qc_path):
        digest = sha256(path)
        sources.append({"path": str(path), "sha256": digest})
    qheaders, qrows = read_tsv(qc_path)
    mheaders, mrows = read_tsv(metrics_path)
    chosen = {}
    qcols = {
        field: column(qheaders, qrows, "qc", field, overrides, chosen)
        for field in ("sample", "sample_group", "input_read_mates")
    }
    for field in ("input_read_pairs", "filtered_bam_alignments"):
        qcols[field] = column(qheaders, qrows, "qc", field, overrides, chosen, False)
    needed = (
        "mag_id",
        "sample",
        "mag_length_bp",
        "mapped_read_alignments",
        "mean_depth_x",
        "breadth_percent",
    )
    mcols = {
        field: column(mheaders, mrows, "metrics", field, overrides, chosen)
        for field in needed
    }
    relfield = "relative_depth_within_catalogue_percent"
    relcol = column(mheaders, mrows, "metrics", relfield, overrides, chosen, False)
    unused = set(overrides) - set(chosen)
    if unused:
        raise ValueError("Unused column overrides: {}".format(sorted(unused)))
    samples = {}
    for row in qrows:
        sample = identifier(row[qcols["sample"]], "sample")
        if sample in samples:
            raise ValueError("Duplicate QC sample: {}".format(sample))
        mates = integer(row[qcols["input_read_mates"]], "input_read_mates", True)
        if qcols["input_read_pairs"]:
            pairs = integer(row[qcols["input_read_pairs"]], "input_read_pairs")
            if 2 * pairs != mates:
                raise ValueError(
                    "{}: input_read_mates != 2 * input_read_pairs".format(sample)
                )
        samples[sample] = {
            "group": identifier(row[qcols["sample_group"]], "sample_group"),
            "mates": mates,
            "bam_alignments": (
                integer(
                    row[qcols["filtered_bam_alignments"]], "filtered_bam_alignments"
                )
                if qcols["filtered_bam_alignments"]
                else None
            ),
        }
    if len(samples) != args.expected_samples:
        raise ValueError(
            "Expected {} samples, found {}".format(args.expected_samples, len(samples))
        )
    records = []
    keys = set()
    lengths = {}
    per_sample = Counter()
    for row in mrows:
        values = {field: row[mcols[field]] for field in needed}
        mag = identifier(values["mag_id"], "mag_id")
        sample = identifier(values["sample"], "sample")
        if sample not in samples:
            raise ValueError("Sample absent from QC table: {}".format(sample))
        if (mag, sample) in keys:
            raise ValueError("Duplicate MAG/sample: {} / {}".format(mag, sample))
        keys.add((mag, sample))
        length = integer(values["mag_length_bp"], "mag_length_bp", True)
        if mag in lengths and lengths[mag] != length:
            raise ValueError("MAG length changes between samples: {}".format(mag))
        lengths[mag] = length
        reads = integer(values["mapped_read_alignments"], "mapped_read_alignments")
        depth = nonnegative(values["mean_depth_x"], "mean_depth_x")
        breadth = nonnegative(values["breadth_percent"], "breadth_percent")
        if breadth > 100:
            raise ValueError("Breadth exceeds 100%: {} / {}".format(mag, sample))
        if reads == 0 and (depth > 0 or breadth > 0):
            raise ValueError(
                "Zero reads with positive depth/breadth: {} / {}".format(mag, sample)
            )
        records.append(
            {
                "mag_id": mag,
                "sample": sample,
                "sample_group": samples[sample]["group"],
                "mag_length_bp": length,
                "mapped_read_alignments": reads,
                "input_read_mates": samples[sample]["mates"],
                "mean_depth_x": depth,
                "breadth_percent": breadth,
                "rpkm_per_million_input_read_mates": reads
                * 1000000000.0
                / (length * samples[sample]["mates"]),
                "_original_relative": row[relcol] if relcol else None,
            }
        )
        per_sample[sample] += 1
    if len(lengths) != args.expected_mags:
        raise ValueError(
            "Expected {} MAGs, found {}".format(args.expected_mags, len(lengths))
        )
    if len(records) != args.expected_mags * args.expected_samples or any(
        (per_sample[sample] != args.expected_mags for sample in samples)
    ):
        raise ValueError(
            "Incomplete MAG/sample grid; rows by sample: {}".format(dict(per_sample))
        )
    grouped = defaultdict(list)
    for record in records:
        grouped[record["sample"]].append(record)
    checks = []
    for sample in sorted(samples, key=natural):
        rows = grouped[sample]
        total_depth = math.fsum((row["mean_depth_x"] for row in rows))
        total_counts = sum((row["mapped_read_alignments"] for row in rows))
        info = samples[sample]
        if total_counts > info["mates"]:
            raise ValueError(
                "{}: summed alignment counts exceed input read mates; check count units/filtering".format(
                    sample
                )
            )
        if info["bam_alignments"] is not None and total_counts > info["bam_alignments"]:
            raise ValueError(
                "{}: MAG counts exceed the filtered BAM count; check selected count column".format(
                    sample
                )
            )
        for row in rows:
            relative = 100 * row["mean_depth_x"] / total_depth if total_depth else None
            original = row.pop("_original_relative")
            if original is not None and relative is not None:
                old = nonnegative(original, relfield)
                if not math.isclose(old, relative, rel_tol=1e-05, abs_tol=0.0001):
                    raise ValueError(
                        "Existing relative-depth value disagrees: {} / {}".format(
                            row["mag_id"], sample
                        )
                    )
            row[relfield] = relative
        checks.append(
            {
                "sample": sample,
                "mag_rows": len(rows),
                "input_read_mates": info["mates"],
                "sum_mag_mapped_read_alignments": total_counts,
                "filtered_bam_alignments": info["bam_alignments"],
                "sum_mag_mean_depth_x": total_depth,
                "relative_depth_defined": total_depth > 0,
            }
        )
    out.mkdir(parents=True, exist_ok=False)
    table = out / "Supplementary_MAG_sample_coverage_ANI99.tsv"
    with table.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in sorted(
            records, key=lambda x: (natural(x["mag_id"]), natural(x["sample"]))
        ):
            writer.writerow(
                {
                    key: (
                        ""
                        if value is None
                        else (
                            format(value, ".12g") if isinstance(value, float) else value
                        )
                    )
                    for key, value in row.items()
                }
            )
    readme = out / "README_coverage_metrics.txt"
    readme.write_text(
        "MAG coverage and abundance supplementary table\n\nScope: 99% ANI representatives selected after CheckM completeness >70% and contamination <10%. One row per representative MAG and individual sample.\nMAG IDs are preserved exactly for joining to catalogue and taxonomy tables. These measurements describe the mapped representatives, not independent measurements of all 252 bins.\n\nmag_length_bp: assembled MAG reference length, including uncovered positions. It is not corrected for CheckM completeness.\nmapped_read_alignments: MAG-level read-alignment count inherited from the existing coverage results. Read mates are counted individually, not as read pairs. No new alignment filtering, deduplication or fragment collapsing is performed here. Mapping/coverage filters and any treatment of secondary/supplementary alignments are inherited from the source analysis and should be reported with that analysis.\ninput_read_mates: total QC-filtered read mates supplied for mapping for that sample, including those that did not map to this catalogue. For paired input this is twice the input pairs.\nmean_depth_x: mean aligned-base depth across the full assembled MAG, copied from the existing MAG coverage results. The underlying definition is total counted aligned bases / MAG length; contig means must be weighted by contig length.\nbreadth_percent: percent of assembled MAG positions covered at depth >=1, copied from the existing results. This is not CheckM completeness.\nrpkm_per_million_input_read_mates: mapped_read_alignments * 1,000,000,000 / (mag_length_bp * input_read_mates). RPKM is NOT a percentage. This denominator uses all input read mates, not just reads mapped to the catalogue.\nrelative_depth_within_catalogue_percent: 100 * mean_depth_x / sum(mean_depth_x over all MAGs in the same sample). It describes relative depth within this catalogue, not relative abundance in the entire soil microbial community. It is blank only when total catalogue depth is zero (undefined); it is not imputed.\n\nZero-coverage rows are retained. No presence/absence cutoff is introduced. All input validation is completed before output files are written.\nDefinitions: https://www.htslib.org/doc/samtools-coverage.html\n",
        encoding="utf-8",
    )
    provenance = out / "validation_and_provenance.json"
    provenance.write_text(
        json.dumps(
            {
                "status": "SUCCESS",
                "time_utc": utc(),
                "hostname": socket.gethostname(),
                "python_version": sys.version,
                "inputs": sources,
                "column_mapping": chosen,
                "mags": len(lengths),
                "samples": len(samples),
                "rows": len(records),
                "rpkm_denominator": "all QC-filtered input read mates, mapped and unmapped",
                "sample_checks": checks,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    with (out / "output_sha256.tsv").open("w", encoding="utf-8") as handle:
        handle.write("sha256\tfile\n")
        for path in (table, readme, provenance):
            handle.write("{}\t{}\n".format(sha256(path), path.name))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--revision-root", type=Path, default=DEFAULT_REVISION)
    parser.add_argument("--metrics", type=Path, help="Override mag_sample_metrics.tsv")
    parser.add_argument("--qc", type=Path, help="Override sample_mapping_qc.tsv")
    parser.add_argument(
        "--output-dir", type=Path, help="New output directory; must not already exist"
    )
    parser.add_argument("--expected-mags", type=int, default=126)
    parser.add_argument("--expected-samples", type=int, default=33)
    parser.add_argument(
        "--column", action="append", default=[], metavar="TABLE.FIELD=HEADER"
    )
    arguments = parser.parse_args()
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    logs = arguments.revision_root.resolve() / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    status = 0
    try:
        if arguments.expected_mags < 1 or arguments.expected_samples < 1:
            raise ValueError("Expected counts must be positive")
        main(arguments, None, tag)
    except Exception:
        status = 1
        raise
    sys.exit(status)
