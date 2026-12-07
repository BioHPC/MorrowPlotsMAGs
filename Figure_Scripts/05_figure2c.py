#!/usr/bin/env python3
"""Plot GC content and genome length of all corrected recovered bins."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

REV = workdir()
CHECKM = REV / configured_path("results/checkm_fixed252_20260928T212446Z")
GROUPS = (
    "CCC_Control",
    "CCC_IF",
    "CCC_OF",
    "COA_Control",
    "COA_IF",
    "COA_OF",
    "CS_Control",
    "CS_IF",
    "CS_OF",
    "SG_CCC",
    "SG_COA",
    "SG_CS",
)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def read(path, required):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not set(required) <= set(reader.fieldnames or []):
            raise ValueError(f"Missing required columns {required}: {path}")
        return list(reader)


def keyed(rows, key):
    result = {row[key]: row for row in rows}
    if len(result) != len(rows) or "" in result:
        raise ValueError(f"Duplicate or empty {key}")
    return result


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main(out):
    qa = keyed(
        read(CHECKM / "qa_summary.tsv", ["Bin Id", "GC", "Genome size (bp)"]), "Bin Id"
    )
    manifest = keyed(read(CHECKM / "bin_manifest.tsv", ["bin_id", "group"]), "bin_id")
    if len(qa) != 252 or set(qa) != set(manifest):
        raise ValueError("QA and manifest must contain the same 252 bins")
    if any((row["group"] not in GROUPS for row in manifest.values())):
        raise ValueError("Unknown co-assembly group")
    data = []
    for mag in sorted(qa):
        gc = float(qa[mag]["GC"])
        bp = float(qa[mag]["Genome size (bp)"])
        if (
            not math.isfinite(gc)
            or not 0 <= gc <= 100
            or (not math.isfinite(bp))
            or (bp <= 0)
        ):
            raise ValueError(f"Invalid GC or genome length: {mag}")
        data.append(
            {
                "mag_id": mag,
                "coassembly_group": manifest[mag]["group"],
                "gc_percent": gc,
                "genome_length_mbp": bp / 1000000.0,
            }
        )
    write(out / "figure2c_points.tsv", data)
    os.environ.setdefault("MPLCONFIGDIR", str(REV / "tmp/matplotlib"))
    Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 11})
    fig, axes = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
    for ax, key, label in (
        (axes[0], "gc_percent", "GC content (%)"),
        (axes[1], "genome_length_mbp", "Genome length (Mbp)"),
    ):
        values = [
            [row[key] for row in data if row["coassembly_group"] == group]
            for group in GROUPS
        ]
        ax.boxplot(
            values,
            positions=range(len(GROUPS)),
            widths=0.7,
            patch_artist=True,
            boxprops={"facecolor": "#d9d9d9", "linewidth": 0.6},
            medianprops={"color": "black"},
            flierprops={
                "marker": "o",
                "markersize": 2,
                "markerfacecolor": "black",
                "markeredgewidth": 0,
            },
        )
        ax.set_ylabel(label)
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=0.2)
    axes[1].set_xticks(range(len(GROUPS)), GROUPS, rotation=90)
    axes[1].set_xlabel("Co-assembly group of recovery")
    fig.tight_layout()
    for extension in ("pdf", "png"):
        fig.savefig(out / f"figure2c_all252.{extension}", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out = REV / "results/fixed252_cgt70_conlt10/paper_figures" / f"42c_figure2c_{tag}"
    status = 1
    out.mkdir(parents=True, exist_ok=False)
    main(out)
    write(
        out / "output_checksums.tsv",
        [
            {"file": path.name, "sha256": sha(path)}
            for path in sorted(out.iterdir())
            if path.is_file()
        ],
    )
    print(f"OUTPUT_DIRECTORY={out}")
    status = 0
    sys.exit(status)
