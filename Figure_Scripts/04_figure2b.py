#!/usr/bin/env python3
"""Plot recovered bins by GTDB phylum and co-assembly of recovery."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import argparse
import csv
import hashlib
import os
import sys
from collections import Counter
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


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main(out, run):
    rows = read(CHECKM / "bin_manifest.tsv", ["bin_id", "group"])
    manifest = {row["bin_id"]: row for row in rows}
    if len(rows) != 252 or len(manifest) != 252:
        raise ValueError("Expected 252 unique bins")
    if any((row["group"] not in GROUPS for row in rows)):
        raise ValueError("Unknown co-assembly group")
    batch = run / "input_genomes.tsv"
    with batch.open() as stream:
        submitted = [row[1] for row in csv.reader(stream, delimiter="\t")]
    if len(submitted) != 252 or set(submitted) != set(manifest):
        raise ValueError("GTDB run must have submitted all 252 bins")
    taxonomy = {}
    for domain in ("bac120", "ar53"):
        path = run / "classify" / f"gtdbtk.{domain}.summary.tsv"
        if not path.is_file():
            continue
        for row in read(path, ["user_genome", "classification"]):
            mag = row["user_genome"]
            if mag not in manifest or mag in taxonomy:
                raise ValueError(f"Unknown or repeated GTDB ID: {mag}")
            taxonomy[mag] = row["classification"]
    if not taxonomy:
        raise ValueError("No classification summaries found")
    data = []
    for mag in sorted(manifest):
        classification = taxonomy.get(mag, "")
        phylum = (
            next(
                (
                    part[3:]
                    for part in classification.split(";")
                    if part.startswith("p__")
                ),
                "",
            )
            or "Unclassified"
        )
        data.append(
            {
                "mag_id": mag,
                "coassembly_group": manifest[mag]["group"],
                "phylum": phylum,
                "classification": classification,
                "gtdb_summary_present": "YES" if mag in taxonomy else "NO",
            }
        )
    write(out / "figure2b_mag_taxonomy.tsv", data)
    counts = Counter(((row["coassembly_group"], row["phylum"]) for row in data))
    phyla = sorted({row["phylum"] for row in data})
    write(
        out / "figure2b_counts.tsv",
        [
            {"coassembly_group": group, "phylum": phylum, "bins": counts[group, phylum]}
            for group in GROUPS
            for phylum in phyla
        ],
    )
    os.environ.setdefault("MPLCONFIGDIR", str(REV / "tmp/matplotlib"))
    Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 11})
    palette = dict(
        zip(
            phyla, plt.cm.tab20([i / max(len(phyla) - 1, 1) for i in range(len(phyla))])
        )
    )
    palette.update(
        {
            "Acidobacteriota": "#4DBBD5",
            "Actinomycetota": "#00A087",
            "Chloroflexota": "#3C5488",
            "Desulfobacterota_B": "#F39B7F",
            "Eisenbacteria": "#8491B4",
            "Gemmatimonadota": "#91D1C2",
            "Methylomirabilota": "#DC0000",
            "Nitrospirota": "#7E6148",
            "Pseudomonadota": "#E64B35",
            "Thermoproteota": "#B09C85",
            "Verrucomicrobiota": "#A1CAF1",
            "Unclassified": "#999999",
        }
    )
    fig, ax = plt.subplots(figsize=(12, 6))
    bottom = [0] * len(GROUPS)
    for phylum in phyla:
        heights = [counts[group, phylum] for group in GROUPS]
        ax.bar(
            range(len(GROUPS)),
            heights,
            bottom=bottom,
            label=phylum,
            color=palette[phylum],
            width=0.9,
            edgecolor="#333333",
            linewidth=0.2,
        )
        bottom = [b + h for b, h in zip(bottom, heights)]
    if sum(bottom) != 252:
        raise ValueError("Plotted counts do not sum to 252")
    ax.set_xticks(range(len(GROUPS)), GROUPS, rotation=90)
    ax.set_xlabel("Co-assembly group of recovery")
    ax.set_ylabel("Number of recovered bins")
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.2)
    ax.legend(
        title="GTDB phylum", bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=9
    )
    fig.tight_layout()
    for extension in ("pdf", "png"):
        fig.savefig(out / f"figure2b_all252.{extension}", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gtdb-run", type=Path, required=True)
    args = parser.parse_args()
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out = REV / "results/fixed252_cgt70_conlt10/paper_figures" / f"42b_figure2b_{tag}"
    status = 1
    out.mkdir(parents=True, exist_ok=False)
    main(out, args.gtdb_run.resolve(strict=True))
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
