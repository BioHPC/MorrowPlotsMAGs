#!/usr/bin/env python3
"""Summarize the 33 sample coverage tables over the ANI99 catalogue."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
import argparse
import csv
import hashlib
import math
import os
import re
import shutil
import tempfile
from collections import defaultdict
from pathlib import Path


def checksum(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_table(path, required):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(
                f"Missing columns in {path}: {sorted(required - set(reader.fieldnames or []))}"
            )
        return list(reader)


def integer(value, context):
    if not re.fullmatch("[0-9]+", value):
        raise ValueError(f"Expected nonnegative integer for {context}: {value!r}")
    return int(value)


def floating(value, context):
    try:
        result = float(value)
    except ValueError as exc:
        raise ValueError(f"Expected numeric value for {context}: {value!r}") from exc
    if not math.isfinite(result) or result < 0:
        raise ValueError(f"Invalid nonnegative value for {context}: {value!r}")
    return result


def write_tsv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=columns, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def fmt(value):
    return format(value, ".12g")


def load_reference(reference, expected_mags, expected_contigs, expected_bp):
    genome_file = reference / "representative_genomes.tsv"
    contig_file = reference / "contig_to_mag.tsv"
    genome_rows = read_table(
        genome_file,
        {
            "representative_mag",
            "cluster_id",
            "source_group",
            "contig_count",
            "fasta_bp",
        },
    )
    if len(genome_rows) != expected_mags:
        raise ValueError(
            f"Expected {expected_mags} representatives; found {len(genome_rows)}"
        )
    genomes = {}
    for row in genome_rows:
        mag = row["representative_mag"]
        if not mag or mag in genomes:
            raise ValueError(f"Empty or duplicated representative MAG: {mag!r}")
        bp = integer(row["fasta_bp"], f"{mag} fasta_bp")
        n = integer(row["contig_count"], f"{mag} contig_count")
        if bp == 0 or n == 0:
            raise ValueError(f"Empty representative genome: {mag}")
        genomes[mag] = (row["cluster_id"], row["source_group"], bp, n)
    contigs = {}
    bp_by_mag = defaultdict(int)
    n_by_mag = defaultdict(int)
    with contig_file.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        required = {"reference_contig_id", "representative_mag", "length_bp"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Unexpected contig-to-MAG table columns")
        for row in reader:
            name = row["reference_contig_id"]
            mag = row["representative_mag"]
            length = integer(row["length_bp"], f"{name} length_bp")
            if not name or name in contigs or mag not in genomes or (length == 0):
                raise ValueError(f"Invalid or duplicated reference contig: {name}")
            contigs[name] = (mag, length)
            bp_by_mag[mag] += length
            n_by_mag[mag] += 1
    if len(contigs) != expected_contigs or sum(bp_by_mag.values()) != expected_bp:
        raise ValueError("Reference contig count or total length changed")
    for mag, (_, _, bp, n) in genomes.items():
        if bp_by_mag[mag] != bp or n_by_mag[mag] != n:
            raise ValueError(f"Reference contigs disagree with genome summary: {mag}")
    return (genomes, contigs)


def load_manifest(path):
    rows = read_table(path, {"sample", "group", "r1_files", "r2_files"})
    samples = {}
    for row in rows:
        name = row["sample"]
        if (
            name in samples
            or not row["group"]
            or (not row["r1_files"])
            or (not row["r2_files"])
        ):
            raise ValueError(f"Invalid or duplicated sample: {name}")
        samples[name] = row
    if set(samples) != {f"MS{i}" for i in range(1, 34)}:
        raise ValueError("Manifest must contain MS1 through MS33 exactly once")
    return samples


def complete_metrics(path):
    rows = read_table(path, {"metric", "value"})
    values = {}
    for row in rows:
        if row["metric"] in values:
            raise ValueError(f"Duplicate metric in {path}: {row['metric']}")
        values[row["metric"]] = row["value"]
    return values


def parse_bowtie(path):
    contents = path.read_text(encoding="utf-8")
    pairs = re.search("(?m)^\\s*([0-9]+) reads; of these:\\s*$", contents)
    overall = re.search(
        "(?m)^\\s*([0-9]+(?:\\.[0-9]+)?)% overall alignment rate\\s*$", contents
    )
    paired = re.search(
        "(?m)^\\s*[0-9]+ \\(100\\.00%\\) were paired; of these:\\s*$", contents
    )
    if not pairs or not overall or (not paired):
        raise ValueError(f"Cannot parse paired Bowtie2 summary: {path}")
    return (int(pairs.group(1)), float(overall.group(1)))


def parse_flagstat(path):
    with path.open(encoding="utf-8") as stream:
        first_line = stream.readline()
    match = re.match("^\\s*([0-9]+)\\s*\\+\\s*([0-9]+)\\s+in total\\b", first_line)
    if not match:
        raise ValueError(f"Cannot parse flagstat total: {path}")
    return int(match.group(1)) + int(match.group(2))


def audit_file_checksums(path, wanted):
    rows = read_table(path, {"sha256", "file"})
    found = {}
    for row in rows:
        name = row["file"]
        if name in found:
            raise ValueError(f"Duplicate checksum entry: {name} in {path}")
        found[name] = row["sha256"]
    for name, current_hash in wanted.items():
        if found.get(name) != current_hash:
            raise ValueError(
                f"File checksum differs from mapping run: {path.parent / name}"
            )


def parse_coverage(path, contigs, genomes):
    data = {
        mag: {"covered": 0, "reads": 0, "depth_terms": [], "contigs_with_reads": 0}
        for mag in genomes
    }
    seen = set()
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, None)
        if header != [
            "#rname",
            "startpos",
            "endpos",
            "numreads",
            "covbases",
            "coverage",
            "meandepth",
            "meanbaseq",
            "meanmapq",
        ]:
            raise ValueError(f"Unexpected samtools coverage header in {path}")
        for line_number, row in enumerate(reader, start=2):
            if len(row) != 9:
                raise ValueError(
                    f"Expected nine tab-separated fields: {path}:{line_number}"
                )
            name = row[0]
            if name in seen or name not in contigs:
                raise ValueError(
                    f"Unknown or repeated contig: {path}:{line_number}: {name}"
                )
            seen.add(name)
            mag, length = contigs[name]
            start = integer(row[1], f"{name} startpos")
            end = integer(row[2], f"{name} endpos")
            reads = integer(row[3], f"{name} numreads")
            covered = integer(row[4], f"{name} covbases")
            pct = floating(row[5], f"{name} coverage")
            depth = floating(row[6], f"{name} meandepth")
            if start != 1 or end != length or covered > length or (pct > 100):
                raise ValueError(
                    f"Coverage interval or length differs from reference: {name}"
                )
            if abs(pct - 100.0 * covered / length) > 0.01:
                raise ValueError(f"Covered bases and percent disagree: {name}")
            item = data[mag]
            item["covered"] += covered
            item["reads"] += reads
            if reads:
                item["contigs_with_reads"] += 1
            item["depth_terms"].append(depth * length)
    if not seen:
        raise ValueError(f"Coverage has no reference contigs: {path}")
    return (data, len(seen))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--revision-root", type=Path, default=workdir())
    parser.add_argument("--expected-mags", type=int, required=True)
    parser.add_argument("--expected-contigs", type=int, required=True)
    parser.add_argument("--expected-bp", type=int, required=True)
    args = parser.parse_args()
    revision = args.revision_root.resolve(strict=True)
    ref_dir = revision / "results/fixed252_cgt70_conlt10/mapping_reference_ani99"
    mapping_dir = revision / "results/fixed252_cgt70_conlt10/read_mapping_ani99"
    manifest_file = revision / "inputs/fixed252_c50/sample_read_pairs.tsv"
    output_dir = revision / "results/fixed252_cgt70_conlt10/mag_abundance_ani99"
    temporary = None
    status = 1
    try:
        if output_dir.exists():
            raise FileExistsError(
                f"Output directory exists; inspect before rerunning: {output_dir}"
            )
        print(f"OUTPUT_DIRECTORY={output_dir}")
        required_paths = [
            ref_dir / "catalogue_ani99.fa",
            ref_dir / "contig_to_mag.tsv",
            ref_dir / "representative_genomes.tsv",
            manifest_file,
        ]
        if any(
            (not path.is_file() or path.stat().st_size == 0 for path in required_paths)
        ):
            raise FileNotFoundError(
                "Reference file or sample manifest is missing or empty"
            )
        reference_sha = checksum(ref_dir / "catalogue_ani99.fa")
        manifest_sha = checksum(manifest_file)
        genomes, contigs = load_reference(
            ref_dir, args.expected_mags, args.expected_contigs, args.expected_bp
        )
        samples = load_manifest(manifest_file)
        mags = sorted(genomes)
        sample_ids = [f"MS{i}" for i in range(1, 34)]
        inputs = [
            ("reference_fasta", ref_dir / "catalogue_ani99.fa", reference_sha),
            (
                "contig_to_mag",
                ref_dir / "contig_to_mag.tsv",
                checksum(ref_dir / "contig_to_mag.tsv"),
            ),
            (
                "representative_genomes",
                ref_dir / "representative_genomes.tsv",
                checksum(ref_dir / "representative_genomes.tsv"),
            ),
            ("sample_manifest", manifest_file, manifest_sha),
        ]
        long_rows = []
        qc_rows = []
        values = {
            "mean_depth_x": {},
            "breadth_percent": {},
            "rpkm_input_mates": {},
            "relative_depth_within_catalogue_percent": {},
        }
        for sample in sample_ids:
            sample_dir = mapping_dir / sample
            coverage_file = sample_dir / f"{sample}.coverage.tsv"
            flagstat_file = sample_dir / f"{sample}.flagstat.txt"
            bowtie_file = sample_dir / f"{sample}.bowtie2.log"
            complete_file = sample_dir / "COMPLETE.tsv"
            hashes_file = sample_dir / "sha256.tsv"
            bam_file = sample_dir / f"{sample}.mapq10.sorted.bam"
            bai_file = sample_dir / f"{sample}.mapq10.sorted.bam.bai"
            paths = [
                coverage_file,
                flagstat_file,
                bowtie_file,
                complete_file,
                hashes_file,
                bam_file,
                bai_file,
            ]
            if any((not path.is_file() or path.stat().st_size == 0 for path in paths)):
                raise FileNotFoundError(f"Missing mapping output for {sample}")
            complete = complete_metrics(complete_file)
            expected = {
                "sample": sample,
                "group": samples[sample]["group"],
                "reference_sha256": reference_sha,
                "sample_manifest_sha256": manifest_sha,
                "min_mapq": "10",
                "r1_files": samples[sample]["r1_files"],
                "r2_files": samples[sample]["r2_files"],
            }
            for key, val in expected.items():
                if complete.get(key) != val:
                    raise ValueError(f"{sample} COMPLETE.tsv has different {key}")
            file_hashes = {
                path.name: checksum(path)
                for path in (coverage_file, flagstat_file, bowtie_file, complete_file)
            }
            audit_file_checksums(hashes_file, file_hashes)
            for path in (
                coverage_file,
                flagstat_file,
                bowtie_file,
                complete_file,
                hashes_file,
            ):
                digest = (
                    file_hashes[path.name]
                    if path.name in file_hashes
                    else checksum(path)
                )
                inputs.append((sample, path, digest))
            input_pairs, bowtie_percent = parse_bowtie(bowtie_file)
            bam_alignments = parse_flagstat(flagstat_file)
            input_mates = 2 * input_pairs
            if input_pairs <= 0 or bam_alignments > input_mates:
                raise ValueError(
                    f"Invalid input pair or BAM alignment count for {sample}"
                )
            metrics, coverage_rows = parse_coverage(coverage_file, contigs, genomes)
            covered_reads = sum((item["reads"] for item in metrics.values()))
            if covered_reads != bam_alignments:
                raise ValueError(
                    f"{sample}: coverage numreads sum {covered_reads} differs from filtered BAM flagstat {bam_alignments}"
                )
            total_depth = math.fsum(
                (
                    math.fsum(metrics[mag]["depth_terms"]) / genomes[mag][2]
                    for mag in mags
                )
            )
            with_reads = 0
            for mag in mags:
                cluster, source_group, genome_bp, total_contigs = genomes[mag]
                item = metrics[mag]
                breadth = item["covered"] / genome_bp
                depth = math.fsum(item["depth_terms"]) / genome_bp
                rpkm = item["reads"] * 1000000000.0 / (genome_bp * input_mates)
                relative = 100 * depth / total_depth if total_depth else 0.0
                with_reads += int(item["reads"] > 0)
                calculated = {
                    "mean_depth_x": depth,
                    "breadth_percent": 100 * breadth,
                    "rpkm_input_mates": rpkm,
                    "relative_depth_within_catalogue_percent": relative,
                }
                for metric, value in calculated.items():
                    values[metric][mag, sample] = fmt(value)
                long_rows.append(
                    {
                        "sample": sample,
                        "sample_group": samples[sample]["group"],
                        "representative_mag": mag,
                        "cluster_id": cluster,
                        "representative_source_group": source_group,
                        "genome_bp": genome_bp,
                        "total_contigs": total_contigs,
                        "contigs_with_reads": item["contigs_with_reads"],
                        "covered_bp": item["covered"],
                        "breadth_fraction": fmt(breadth),
                        "breadth_percent": values["breadth_percent"][mag, sample],
                        "mean_depth_x": values["mean_depth_x"][mag, sample],
                        "mapped_read_alignments": item["reads"],
                        "rpkm_input_mates": values["rpkm_input_mates"][mag, sample],
                        "relative_depth_within_catalogue_percent": values[
                            "relative_depth_within_catalogue_percent"
                        ][mag, sample],
                    }
                )
            qc_rows.append(
                {
                    "sample": sample,
                    "sample_group": samples[sample]["group"],
                    "input_read_pairs": input_pairs,
                    "input_read_mates": input_mates,
                    "bowtie2_overall_alignment_percent": fmt(bowtie_percent),
                    "filtered_bam_alignments": bam_alignments,
                    "filtered_bam_alignments_percent_of_input_mates": fmt(
                        100 * bam_alignments / input_mates
                    ),
                    "coverage_table_contigs": coverage_rows,
                    "covered_reference_contigs": sum(
                        (item["contigs_with_reads"] for item in metrics.values())
                    ),
                    "mags_with_mapped_reads": with_reads,
                    "sum_mag_mean_depth_x": fmt(total_depth),
                }
            )
        output_dir.parent.mkdir(parents=True, exist_ok=True)
        temporary = Path(
            tempfile.mkdtemp(prefix=".mag_abundance_ani99_", dir=output_dir.parent)
        )
        write_tsv(
            temporary / "mag_sample_metrics.tsv",
            [
                "sample",
                "sample_group",
                "representative_mag",
                "cluster_id",
                "representative_source_group",
                "genome_bp",
                "total_contigs",
                "contigs_with_reads",
                "covered_bp",
                "breadth_fraction",
                "breadth_percent",
                "mean_depth_x",
                "mapped_read_alignments",
                "rpkm_input_mates",
                "relative_depth_within_catalogue_percent",
            ],
            long_rows,
        )
        write_tsv(
            temporary / "sample_mapping_qc.tsv",
            [
                "sample",
                "sample_group",
                "input_read_pairs",
                "input_read_mates",
                "bowtie2_overall_alignment_percent",
                "filtered_bam_alignments",
                "filtered_bam_alignments_percent_of_input_mates",
                "coverage_table_contigs",
                "covered_reference_contigs",
                "mags_with_mapped_reads",
                "sum_mag_mean_depth_x",
            ],
            qc_rows,
        )
        for metric, entries in values.items():
            write_tsv(
                temporary / f"{metric}_matrix.tsv",
                ["representative_mag", *sample_ids],
                [
                    {
                        "representative_mag": mag,
                        **{sample: entries[mag, sample] for sample in sample_ids},
                    }
                    for mag in mags
                ],
            )
        methods = "Reference: representative MAGs from the 99% ANI, CheckM completeness >70%, contamination <10% catalogue.\nInput: 33 individual metagenomes mapped to one pooled reference. Alignments are primary, mapped, MAPQ >=10, and exclude QC-fail, duplicate and supplementary records.\ncovered_bp = sum of samtools coverage covbases over a MAG's reference contigs; absent contig rows contribute zero.\nbreadth_fraction = covered_bp / summed FASTA contig lengths; breadth_percent = 100 * breadth_fraction.\nmean_depth_x = sum(per-contig meandepth * contig length) / summed FASTA contig lengths; uses the depth precision printed by samtools coverage.\nmapped_read_alignments = sum of samtools coverage numreads for a MAG, counting mapped read ends after filtering.\nrpkm_input_mates = mapped_read_alignments * 1e9 / (MAG reference bp * (2 * Bowtie2 input read pairs)).\nrelative_depth_within_catalogue_percent = 100 * MAG mean_depth_x / sum(mean_depth_x over the representative MAGs in the sample). This is conditional on this catalogue, not a fraction of the whole soil community.\nNo MAG presence/absence cutoff is applied in these tables.\n"
        (temporary / "metric_definitions.txt").write_text(methods, encoding="utf-8")
        write_tsv(
            temporary / "input_checksums.tsv",
            ["input_type", "path", "sha256"],
            [
                {"input_type": kind, "path": str(path), "sha256": digest}
                for kind, path, digest in inputs
            ],
        )
        outputs = sorted((p for p in temporary.iterdir() if p.is_file()))
        write_tsv(
            temporary / "output_checksums.tsv",
            ["file", "sha256"],
            [{"file": path.name, "sha256": checksum(path)} for path in outputs],
        )
        os.replace(temporary, output_dir)
        temporary = None
        print(f"OUTPUT_DIRECTORY={output_dir}")
        status = 0
    finally:
        if temporary is not None and temporary.exists():
            shutil.rmtree(temporary)
    if status:
        raise SystemExit(status)


if __name__ == "__main__":
    main()
