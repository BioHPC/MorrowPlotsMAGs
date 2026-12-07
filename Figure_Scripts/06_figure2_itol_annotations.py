#!/usr/bin/env python3
"""Create iTOL annotations for the 252-bin combined tree."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import colorsys
import csv
import hashlib
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

REV = workdir()
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
QA = REV / configured_path("results/checkm_fixed252_20260928T212446Z/qa_summary.tsv")
PHYLUM_COLORS = {
    "Pseudomonadota": "#ffd92f",
    "Proteobacteria": "#ffd92f",
    "Acidobacteriota": "#66c2a5",
    "Actinomycetota": "#fc8d62",
    "Actinobacteriota": "#fc8d62",
    "Gemmatimonadota": "#8da0cb",
    "Methylomirabilota": "#e78ac3",
    "Nitrospirota": "#a6d854",
    "Bacteroidota": "#ffffb3",
    "Chloroflexota": "#00cfd1",
    "Planctomycetota": "#8dd3c7",
    "Verrucomicrobiota": "#b3b3b3",
    "Thermoproteota": "#e5c494",
    "Euryarchaeota": "#80b1d3",
    "Halobacteriota": "#fdb462",
    "Crenarchaeota": "#bebada",
    "Unclassified": "#bdbdbd",
}
DOMAIN_COLORS = {"Bacteria": "#E47466", "Archaea": "#E5C871"}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def messages(path):
    return [line.split("\t")[-1].strip() for line in path.read_text().splitlines()]


def value(items, key):
    matches = [item.split("=", 1)[1] for item in items if item.startswith(key + "=")]
    if not matches:
        raise ValueError(f"Missing log field: {key}")
    return matches[-1]


def read_table(path, key):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    result = {row[key]: row for row in rows}
    if len(result) != len(rows):
        raise ValueError(f"Duplicate IDs: {path}")
    return result


def write_lines(path, lines):
    path.write_text("\n".join(lines) + "\n")


def colorstrip(path, rows, field, title, palette):
    categories = sorted({row[field] for row in rows})
    header = [
        "DATASET_COLORSTRIP",
        "SEPARATOR\tTAB",
        f"DATASET_LABEL\t{title}",
        "COLOR\t#000000",
        "STRIP_WIDTH\t25",
        "MARGIN\t5",
        "BORDER_WIDTH\t0",
        f"LEGEND_TITLE\t{title}",
        "LEGEND_SHAPES\t" + "\t".join(("1" for _ in categories)),
        "LEGEND_COLORS\t" + "\t".join((palette[x] for x in categories)),
        "LEGEND_LABELS\t" + "\t".join(categories),
        "DATA",
    ]
    data = [
        f"{row['tree_tip_id']}\t{palette[row[field]]}\t{row[field]}" for row in rows
    ]
    write_lines(path, header + data)


def heatmap(path, rows, field, title, low, high, maximum):
    header = [
        "DATASET_GRADIENT",
        "SEPARATOR\tTAB",
        f"DATASET_LABEL\t{title}",
        f"COLOR\t{high}",
        "STRIP_WIDTH\t25",
        "MARGIN\t5",
        "BORDER_WIDTH\t0",
        "AUTO_LEGEND\t1",
        "USE_MID_COLOR\t0",
        f"COLOR_MIN\t{low}",
        f"COLOR_MAX\t{high}",
        "DATA",
    ]
    data = [f"{row['tree_tip_id']}\t{row[field]:g}" for row in rows]
    write_lines(path, header + data)


def main():
    selected = None
    for path in sorted(
        (REV / "logs").glob("46_shorten_tree_labels_*.log"), reverse=True
    ):
        items = messages(path)
        if {"STATUS=SUCCESS", "FINAL_EXIT_STATUS=0"} <= set(items):
            selected = (path, items)
            break
    if selected is None:
        raise RuntimeError("No successful tree-label shortening output found")
    source46, items46 = selected
    tree = Path(value(items46, "ITOL_TREE"))
    mapping_path = Path(value(items46, "TIP_ID_MAPPING"))
    source45 = Path(value(items46, "SOURCE_LOG"))
    items45 = messages(source45)
    if not {"STATUS=SUCCESS", "FINAL_EXIT_STATUS=0"} <= set(items45):
        raise ValueError("The source tree-joining run did not succeed")
    tree_run = Path(value(items45, "TREE_RUN"))
    membership_path = tree_run / "tree_membership.tsv"
    mapping = read_table(mapping_path, "original_bin_id")
    metadata = read_table(membership_path, "mag_id")
    qa = read_table(QA, "Bin Id")
    tree_ids = re.findall("(?<=[(,])\\s*([A-Za-z0-9_.-]+)(?=\\s*:)", tree.read_text())
    mapped_ids = [row["tree_tip_id"] for row in mapping.values()]
    if (
        len(tree_ids) != 252
        or len(set(tree_ids)) != 252
        or len(mapping) != 252
        or (len(set(mapped_ids)) != 252)
        or (set(mapped_ids) != set(tree_ids))
        or (set(mapping) != set(metadata))
        or (set(mapping) != set(qa))
    ):
        raise ValueError("Tree, mapping, metadata and QA IDs do not match")
    rows = []
    for original_id, mapped in mapping.items():
        meta = metadata[original_id]
        quality = qa[original_id]
        marker = meta["marker_set"]
        domain = {"bac120": "Bacteria", "ar53": "Archaea"}.get(marker)
        if domain is None:
            raise ValueError(f"Missing domain assignment: {original_id}")
        taxonomy = {}
        for part in meta["classification"].split(";"):
            part = part.strip()
            if "__" in part:
                rank, name = part.split("__", 1)
                taxonomy[rank] = name
        if taxonomy.get("d") and taxonomy["d"] != domain:
            raise ValueError(f"Taxonomy/domain mismatch: {original_id}")
        completeness = float(quality["Completeness"])
        contamination = float(quality["Contamination"])
        if (
            not math.isfinite(completeness)
            or not 0 <= completeness <= 100
            or (not math.isfinite(contamination))
            or (contamination < 0)
        ):
            raise ValueError(f"Invalid quality values: {original_id}")
        rows.append(
            {
                "original_bin_id": original_id,
                "tree_tip_id": mapped["tree_tip_id"],
                "source_group": meta["source_group"],
                "domain": domain,
                "phylum": taxonomy.get("p") or "Unclassified",
                "completeness": completeness,
                "contamination": contamination,
            }
        )
    by_tip = {row["tree_tip_id"]: row for row in rows}
    rows = [by_tip[tip] for tip in tree_ids]
    extra_phyla = sorted({row["phylum"] for row in rows} - set(PHYLUM_COLORS))
    for index, phylum in enumerate(extra_phyla):
        rgb = colorsys.hsv_to_rgb((0.13 + index * 0.61803398875) % 1, 0.55, 0.8)
        color = "#" + "".join((f"{round(channel * 255):02x}" for channel in rgb))
        PHYLUM_COLORS[phylum] = color
    out = tree.parent / f"annotations_{TAG}"
    out.mkdir(exist_ok=False)
    colorstrip(out / "01_phylum_strip.txt", rows, "phylum", "Phylum", PHYLUM_COLORS)
    colorstrip(out / "02_domain_strip.txt", rows, "domain", "Domain", DOMAIN_COLORS)
    heatmap(
        out / "03_completeness_ring.txt",
        rows,
        "completeness",
        "Completeness (%)",
        "#fff7bc",
        "#d95f0e",
        100,
    )
    contamination_max = max((row["contamination"] for row in rows))
    heatmap(
        out / "04_contamination_ring.txt",
        rows,
        "contamination",
        "Contamination (%)",
        "#f0f0f0",
        "#636363",
        max(1, contamination_max),
    )
    ranges = ["TREE_COLORS", "SEPARATOR TAB", "DATA"]
    for row in rows:
        tip = row["tree_tip_id"]
        ranges.append(f"{tip}\trange\t{PHYLUM_COLORS[row['phylum']]}\t{row['phylum']}")
        ranges.append(f"{tip}\tlabel\t#000000\tnormal\t1")
    write_lines(out / "05_phylum_ranges.txt", ranges)
    with (out / "annotation_metadata.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    for path in sorted(out.glob("*.txt")):
        lines = path.read_text().splitlines()
        data = lines[lines.index("DATA") + 1 :]
        ids = [line.split("\t")[0] for line in data]
        expected_rows = 504 if path.name == "05_phylum_ranges.txt" else 252
        if len(ids) != expected_rows or set(ids) != set(tree_ids):
            raise ValueError(f"Annotation ID validation failed: {path}")
    with (out / "output_checksums.tsv").open("w") as stream:
        stream.write("sha256\tfile\n")
        for path in sorted(out.iterdir()):
            if path.is_file() and path.name != "output_checksums.tsv":
                stream.write(f"{sha(path)}\t{path.name}\n")
    print(f"OUTPUT_DIRECTORY={out}")


if __name__ == "__main__":
    status = 1
    main()
    status = 0
    sys.exit(status)
