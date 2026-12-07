#!/usr/bin/env python3
"""Audit the 99% ANI catalogue and draw initial MAG and sample figures."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import math
import os
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = workdir()
BRANCH = "fixed252_cgt70_conlt10"
STAMP = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = ROOT / "results" / BRANCH / f"figures_first_pass_{STAMP}"


def sha256(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def rows(path, required):
    with path.open(newline="", encoding="utf-8") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        missing = set(required) - set(table.fieldnames or ())
        if missing:
            raise ValueError(f"Missing {sorted(missing)} in {path}")
        result = list(table)
    if not result:
        raise ValueError(f"No data rows in {path}")
    return result


def number(value, label):
    parsed = float(value)
    if not math.isfinite(parsed) or parsed < 0:
        raise ValueError(f"Invalid nonnegative {label}: {value!r}")
    return parsed


def main():
    status = 1
    if OUT.exists():
        raise FileExistsError(OUT)
    quality_path = ROOT / configured_path(
        "inputs/drep_checkm_fixed252_20260928T212446Z_cgt70_conlt10/all_mags_quality.tsv"
    )
    comparison_path = ROOT / "deliverables" / BRANCH / "threshold_comparison.tsv"
    rep_path = ROOT / "deliverables" / BRANCH / "ani99/representatives.tsv"
    data_dir = ROOT / "results" / BRANCH / "mag_abundance_ani99"
    metrics_path = data_dir / "mag_sample_metrics.tsv"
    qc_path = data_dir / "sample_mapping_qc.tsv"
    depth_path = data_dir / "mean_depth_x_matrix.tsv"
    manifest_path = ROOT / "inputs/fixed252_c50/sample_read_pairs.tsv"
    input_files = [
        quality_path,
        comparison_path,
        rep_path,
        metrics_path,
        qc_path,
        depth_path,
        manifest_path,
    ]
    for path in input_files:
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(path)
    quality = rows(
        quality_path, {"mag_id", "completeness", "contamination", "eligible"}
    )
    if len(quality) != 252 or len({r["mag_id"] for r in quality}) != 252:
        raise ValueError("Expected 252 unique DAS Tool MAGs")
    eligible = {r["mag_id"] for r in quality if r["eligible"] == "YES"}
    if len(eligible) != 152 or any(
        (r["eligible"] not in {"YES", "NO"} for r in quality)
    ):
        raise ValueError("Expected 152 quality eligible MAGs")
    for r in quality:
        good = (
            number(r["completeness"], "completeness") > 70
            and number(r["contamination"], "contamination") < 10
        )
        if good != (r["eligible"] == "YES"):
            raise ValueError(f"Quality rule disagrees for {r['mag_id']}")
    comparison = rows(
        comparison_path,
        {"ani_threshold", "original_bins", "eligible", "excluded", "representatives"},
    )
    by_ani = {r["ani_threshold"]: r for r in comparison}
    if set(by_ani) != {"0.99", "0.95"}:
        raise ValueError("Expected both 99% and 95% comparisons")
    for r in comparison:
        counts = (int(r["original_bins"]), int(r["eligible"]), int(r["excluded"]))
        if counts != (252, 152, 100):
            raise ValueError("Threshold table differs from quality filter")
    reps = rows(rep_path, {"representative_mag", "completeness", "contamination"})
    rep_ids = [r["representative_mag"] for r in reps]
    if len(set(rep_ids)) != len(rep_ids) or not set(rep_ids) <= eligible:
        raise ValueError("Representative IDs are duplicated or ineligible")
    if len(reps) != int(by_ani["0.99"]["representatives"]):
        raise ValueError("99% representative count differs from comparison table")
    for r in reps:
        if not (
            number(r["completeness"], "rep completeness") > 70
            and number(r["contamination"], "rep contamination") < 10
        ):
            raise ValueError(
                f"Representative fails quality cutoff: {r['representative_mag']}"
            )
    manifest = rows(manifest_path, {"sample", "group"})
    sample_to_group = {r["sample"]: r["group"] for r in manifest}
    if len(manifest) != 33 or set(sample_to_group) != {f"MS{i}" for i in range(1, 34)}:
        raise ValueError("Sample manifest differs from MS1 to MS33")
    samples = sorted(
        sample_to_group, key=lambda name: (sample_to_group[name], int(name[2:]))
    )
    qc = rows(
        qc_path,
        {
            "sample",
            "sample_group",
            "input_read_pairs",
            "input_read_mates",
            "bowtie2_overall_alignment_percent",
            "filtered_bam_alignments_percent_of_input_mates",
        },
    )
    qc_by_sample = {r["sample"]: r for r in qc}
    if len(qc) != 33 or set(qc_by_sample) != set(samples):
        raise ValueError("Mapping QC does not contain every sample exactly once")
    for sample, r in qc_by_sample.items():
        if r["sample_group"] != sample_to_group[sample]:
            raise ValueError(f"Group mismatch for {sample}")
        if int(r["input_read_mates"]) != 2 * int(r["input_read_pairs"]):
            raise ValueError(f"Read-pair count mismatch for {sample}")
        for key in (
            "bowtie2_overall_alignment_percent",
            "filtered_bam_alignments_percent_of_input_mates",
        ):
            if number(r[key], key) > 100:
                raise ValueError(f"Invalid mapping percentage for {sample}")
    metrics = rows(
        metrics_path,
        {
            "sample",
            "representative_mag",
            "sample_group",
            "mean_depth_x",
            "breadth_percent",
        },
    )
    depth_by_pair = {}
    for r in metrics:
        key = (r["representative_mag"], r["sample"])
        if (
            key in depth_by_pair
            or key[0] not in rep_ids
            or key[1] not in sample_to_group
        ):
            raise ValueError(f"Unexpected or duplicated MAG/sample: {key}")
        if r["sample_group"] != sample_to_group[key[1]]:
            raise ValueError(f"Sample group changed in MAG metrics: {key}")
        if number(r["breadth_percent"], "breadth") > 100:
            raise ValueError(f"Breadth exceeds 100%: {key}")
        depth_by_pair[key] = number(r["mean_depth_x"], "mean depth")
    if len(depth_by_pair) != 33 * len(rep_ids):
        raise ValueError("MAG by sample table is incomplete")
    with depth_path.open(newline="", encoding="utf-8") as stream:
        matrix = csv.DictReader(stream, delimiter="\t")
        if set(matrix.fieldnames or ()) != set(samples) | {"representative_mag"}:
            raise ValueError("Depth matrix columns do not match 33 samples")
        matrix_rows = list(matrix)
    if len(matrix_rows) != len(rep_ids) or {
        r["representative_mag"] for r in matrix_rows
    } != set(rep_ids):
        raise ValueError("Depth matrix MAG IDs differ from representatives")
    for r in matrix_rows:
        mag = r["representative_mag"]
        for sample in samples:
            value = number(r[sample], "matrix depth")
            long_value = depth_by_pair[mag, sample]
            if not math.isclose(value, long_value, rel_tol=1e-10, abs_tol=1e-08):
                raise ValueError(
                    f"Long table and depth matrix disagree: {mag}, {sample}"
                )
    os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp/matplotlib"))
    Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    import numpy as np

    OUT.mkdir(parents=True)

    def save(fig, stem):
        for suffix in ("pdf", "png"):
            path = OUT / f"{stem}.{suffix}"
            fig.savefig(path, dpi=300, bbox_inches="tight")
        plt.close(fig)

    plt.rcParams.update(
        {
            "font.size": 9,
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(
        1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1, 1.2]}
    )
    counts = [252, 152, len(reps), int(by_ani["0.95"]["representatives"])]
    labels = [
        "DAS Tool\nbins",
        "Quality\neligible",
        "99% ANI\nrepresentatives",
        "95% ANI\nrepresentatives",
    ]
    bars = axes[0].bar(
        range(4), counts, color=["#929aa3", "#008c95", "#2865a8", "#8f6ab3"]
    )
    axes[0].set_xticks(range(4), labels)
    axes[0].set_ylabel("Number of MAGs")
    axes[0].set_ylim(0, 280)
    for bar, count in zip(bars, counts):
        axes[0].text(
            bar.get_x() + bar.get_width() / 2,
            count + 5,
            str(count),
            ha="center",
            va="bottom",
        )
    axes[0].set_title("Catalogue sizes")
    excluded = [r for r in quality if r["eligible"] == "NO"]
    kept = [r for r in quality if r["eligible"] == "YES"]
    axes[1].scatter(
        [float(r["completeness"]) for r in excluded],
        [float(r["contamination"]) for r in excluded],
        s=15,
        c="#a8adb1",
        alpha=0.55,
        label="Excluded",
    )
    axes[1].scatter(
        [float(r["completeness"]) for r in kept],
        [float(r["contamination"]) for r in kept],
        s=18,
        c="#008c95",
        alpha=0.65,
        label="Eligible",
    )
    axes[1].scatter(
        [float(r["completeness"]) for r in reps],
        [float(r["contamination"]) for r in reps],
        s=30,
        facecolors="none",
        edgecolors="#12364b",
        linewidths=0.65,
        label="99% representatives",
    )
    axes[1].axvline(70, linestyle="--", color="#444", linewidth=0.8)
    axes[1].axhline(10, linestyle="--", color="#444", linewidth=0.8)
    axes[1].set_yscale("symlog", linthresh=10)
    axes[1].set_xlim(0, 102)
    axes[1].set_xlabel("CheckM completeness (%)")
    axes[1].set_ylabel("CheckM contamination (%)")
    axes[1].set_title("MAG quality")
    axes[1].legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    save(fig, "catalogue_quality_and_dereplication")
    fig, ax = plt.subplots(figsize=(14, 4.2))
    x = np.arange(33)
    overall = [
        float(qc_by_sample[s]["bowtie2_overall_alignment_percent"]) for s in samples
    ]
    filtered = [
        float(qc_by_sample[s]["filtered_bam_alignments_percent_of_input_mates"])
        for s in samples
    ]
    ax.bar(
        x - 0.2, overall, width=0.4, label="Bowtie2 overall alignment", color="#75a6ce"
    )
    ax.bar(
        x + 0.2,
        filtered,
        width=0.4,
        label="Filtered alignments / input mates",
        color="#096b86",
    )
    ax.set_xticks(x, samples, rotation=65, ha="right")
    ax.set_ylabel("Percent of input reads / mates")
    ax.set_title("Individual-sample mapping to the 99% ANI catalogue")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, "sample_mapping_qc")
    totals = Counter()
    for (mag, sample), depth in depth_by_pair.items():
        totals[mag] += depth
    top = sorted(rep_ids, key=lambda mag: (-totals[mag], mag))[:30]
    values = np.array(
        [
            [math.log10(1 + depth_by_pair[mag, sample]) for sample in samples]
            for mag in top
        ]
    )
    cmap = LinearSegmentedColormap.from_list(
        "white_blue", ["#ffffff", "#b9ddeb", "#3e99bb", "#123f68"]
    )
    fig, ax = plt.subplots(figsize=(15.5, max(8.5, len(top) * 0.28)))
    picture = ax.imshow(
        values, aspect="auto", interpolation="nearest", cmap=cmap, vmin=0
    )
    ax.set_xticks(range(33), samples, rotation=65, ha="right", fontsize=7)
    ax.set_yticks(range(len(top)), top, fontsize=6.6)
    ax.set_xlabel("Individual metagenomes, ordered by co-assembly group")
    ax.set_title("Top 30 MAGs by summed mean depth across samples")
    for n in range(1, len(samples)):
        if sample_to_group[samples[n]] != sample_to_group[samples[n - 1]]:
            ax.axvline(n - 0.5, color="#555", linewidth=0.65)
    cbar = fig.colorbar(picture, ax=ax, shrink=0.7)
    cbar.set_label("log10(1 + MAG mean depth)")
    fig.tight_layout()
    save(fig, "top30_mag_depth_by_sample")
    audit = OUT / "audit_summary.tsv"
    audit.write_text(
        "metric\tvalue\n"
        + "\n".join(
            (
                f"{key}\t{value}"
                for key, value in [
                    ("original_bins", 252),
                    ("quality_eligible", 152),
                    ("ani99_representatives", len(reps)),
                    ("ani95_representatives", by_ani["0.95"]["representatives"]),
                    ("samples", 33),
                    ("mag_sample_rows", len(metrics)),
                    ("displayed_heatmap_mags", len(top)),
                ]
            )
        )
        + "\n",
        encoding="utf-8",
    )
    checks = OUT / "output_sha256.tsv"
    with checks.open("w", encoding="utf-8") as stream:
        stream.write("sha256\tfile\n")
        for path in sorted(OUT.iterdir()):
            if path.is_file() and path != checks:
                stream.write(f"{sha256(path)}\t{path.name}\n")
    print(f"OUTPUT_DIRECTORY={OUT}")
    status = 0
    return status


if __name__ == "__main__":
    raise SystemExit(main())
