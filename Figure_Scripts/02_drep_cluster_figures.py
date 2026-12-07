#!/usr/bin/env python3
"""Plot cluster sizes and coassembly membership from dRep exports."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone

REV = workdir()
INPUT = REV / "deliverables/fixed252_cgt70_conlt10"
OUT = (
    REV
    / "results/fixed252_cgt70_conlt10"
    / configured_path("figures_first_pass_20261005T033957024276Z")
)
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
GROUPS = [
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
]
ALIASES = {
    "sod_grass_CCC_Control": "SG_CCC",
    "sod_grass_COA_Control": "SG_COA",
    "sod_grass_CS_Control": "SG_CS",
}
CREATED = []


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_tsv(name, fields, rows):
    path = OUT / name
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    CREATED.append(path)


def load_clusters(ani, expected_clusters):
    path = INPUT / f"ani{ani}/cluster_membership.tsv"
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        required = {"cluster_id", "member_mag", "source_group", "representative_mag"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"Missing required columns: {path}")
        rows = list(reader)
    ids = [row["member_mag"] for row in rows]
    if len(ids) != 152 or len(set(ids)) != 152:
        raise ValueError(f"ANI{ani}: expected 152 unique eligible MAGs")
    clusters = defaultdict(list)
    for row in rows:
        row["source_group"] = ALIASES.get(row["source_group"], row["source_group"])
        if row["source_group"] not in GROUPS:
            raise ValueError(f"Unknown group: {row['source_group']}")
        if not row["cluster_id"]:
            raise ValueError("Empty cluster ID")
        clusters[row["cluster_id"]].append(row)
    if len(clusters) != expected_clusters:
        raise ValueError(
            f"ANI{ani}: expected {expected_clusters} clusters; found {len(clusters)}"
        )
    for cluster, members in clusters.items():
        reps = {row["representative_mag"] for row in members}
        if len(reps) != 1:
            raise ValueError(f"Inconsistent representative: {cluster}")
        if next(iter(reps)) not in {row["member_mag"] for row in members}:
            raise ValueError(f"Representative absent from cluster: {cluster}")
    return (clusters, set(ids))


def save_figure(fig, stem, plt):
    for extension in ("pdf", "png"):
        path = OUT / f"{stem}.{extension}"
        fig.savefig(path, dpi=300, bbox_inches="tight")
        CREATED.append(path)
    plt.close(fig)


def plot_sizes(all_clusters, plt, np):
    maximum = max(
        (
            len(members)
            for clusters in all_clusters.values()
            for members in clusters.values()
        )
    )
    sizes = np.arange(1, maximum + 1)
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    records = []
    for ani, shift, color in ((99, -0.2, "#3b65a0"), (95, 0.2, "#8967aa")):
        clusters = all_clusters[ani]
        counts = Counter((len(members) for members in clusters.values()))
        values = [counts[size] for size in sizes]
        bars = ax.bar(
            sizes + shift, values, width=0.38, color=color, label=f"{ani}% ANI"
        )
        for bar, count in zip(bars, values):
            if count:
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    count + 0.7,
                    str(count),
                    ha="center",
                    va="bottom",
                    fontsize=9,
                )
        for size in sizes:
            records.append(
                {
                    "ani_percent": ani,
                    "cluster_size": int(size),
                    "number_of_clusters": counts[size],
                    "number_of_member_mags": int(size) * counts[size],
                }
            )
    ax.set(
        xlabel="MAGs per cluster",
        ylabel="Number of clusters",
        title="Cluster sizes after pooled dereplication",
        xticks=sizes,
    )
    ax.set_ylim(0, ax.get_ylim()[1] * 1.14)
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save_figure(fig, "drep_cluster_size_distribution", plt)
    write_tsv("drep_cluster_size_distribution.tsv", list(records[0]), records)


def plot_membership(ani, clusters, plt, np):
    from matplotlib.colors import BoundaryNorm
    from matplotlib.lines import Line2D

    selected = sorted(
        (cluster for cluster, members in clusters.items() if len(members) > 1),
        key=lambda cluster: (-len(clusters[cluster]), cluster),
    )
    if not selected:
        raise ValueError(f"ANI{ani}: no multi-member clusters")
    matrix = np.zeros((len(selected), len(GROUPS)), dtype=int)
    records = []
    summary = []
    rep_positions = []
    for row_index, cluster in enumerate(selected):
        members = clusters[cluster]
        counts = Counter((row["source_group"] for row in members))
        rep = members[0]["representative_mag"]
        rep_group = next(
            (row["source_group"] for row in members if row["member_mag"] == rep)
        )
        rep_positions.append(GROUPS.index(rep_group))
        for col_index, group in enumerate(GROUPS):
            matrix[row_index, col_index] = counts[group]
        records.append(
            {"cluster_id": cluster, **{group: counts[group] for group in GROUPS}}
        )
        summary.append(
            {
                "ani_percent": ani,
                "cluster_id": cluster,
                "member_count": len(members),
                "source_group_count": len(counts),
                "representative_mag": rep,
                "representative_source_group": rep_group,
                "members": ";".join(sorted((row["member_mag"] for row in members))),
            }
        )
    vmax = int(matrix.max())
    cmap = plt.get_cmap("Blues", vmax + 1)
    norm = BoundaryNorm(np.arange(-0.5, vmax + 1.5), cmap.N)
    height = max(5.0, 0.31 * len(selected) + 2.3)
    fig, ax = plt.subplots(figsize=(10.5, height))
    image = ax.imshow(matrix, cmap=cmap, norm=norm, aspect="auto")
    for r in range(matrix.shape[0]):
        for c in range(matrix.shape[1]):
            count = matrix[r, c]
            if count:
                ax.text(
                    c,
                    r,
                    str(count),
                    ha="center",
                    va="center",
                    color="white" if count > vmax * 0.55 else "black",
                    fontsize=9,
                )
        ax.scatter(
            rep_positions[r] + 0.31,
            r - 0.25,
            marker="*",
            s=55,
            c="#e69f00",
            edgecolors="black",
            linewidths=0.4,
            zorder=3,
        )
    labels = [f"{cluster}  (n={len(clusters[cluster])})" for cluster in selected]
    cross_group = sum(
        (len({row["source_group"] for row in clusters[c]}) > 1 for c in selected)
    )
    ax.set_xticks(range(len(GROUPS)), GROUPS, rotation=45, ha="right")
    ax.set_yticks(range(len(selected)), labels)
    ax.set_xlabel("Source coassembly group")
    ax.set_ylabel("Cluster ID (member count)")
    ax.set_title(
        f"{ani}% ANI: multi-member cluster membership\n{len(selected)} multi-member clusters; {cross_group} span multiple coassemblies"
    )
    colorbar = fig.colorbar(image, ax=ax, pad=0.02, fraction=0.035)
    colorbar.set_ticks(range(vmax + 1))
    colorbar.set_label("MAGs from source group")
    star = Line2D(
        [],
        [],
        marker="*",
        linestyle="None",
        markerfacecolor="#e69f00",
        markeredgecolor="black",
        markersize=10,
        label="Representative source group",
    )
    fig.legend(
        handles=[star], loc="lower center", bbox_to_anchor=(0.5, 0.005), frameon=False
    )
    fig.tight_layout(rect=(0, 0.055, 1, 1))
    save_figure(fig, f"drep_ani{ani}_coassembly_membership", plt)
    write_tsv(
        f"drep_ani{ani}_coassembly_membership.tsv", ["cluster_id"] + GROUPS, records
    )
    write_tsv(f"drep_ani{ani}_multi_member_clusters.tsv", list(summary[0]), summary)


def main():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42, "ps.fonttype": 42})
    if not OUT.is_dir():
        raise FileNotFoundError(f"Expected existing figure folder: {OUT}")
    if list(OUT.glob("drep_cluster_size_distribution.*")) or any(
        (list(OUT.glob(f"drep_ani{ani}_coassembly_membership.*")) for ani in (99, 95))
    ):
        raise FileExistsError("These dRep plot outputs already exist")
    c99, ids99 = load_clusters(99, 126)
    c95, ids95 = load_clusters(95, 87)
    if ids99 != ids95:
        raise ValueError("The two thresholds used different input MAGs")
    plot_sizes({99: c99, 95: c95}, plt, np)
    plot_membership(99, c99, plt, np)
    plot_membership(95, c95, plt, np)
    checksum = OUT / f"drep_figures_checksums_{TAG}.tsv"
    with checksum.open("w") as stream:
        stream.write("sha256\tfile\n")
        for path in CREATED:
            stream.write(f"{sha(path)}\t{path.name}\n")
    print(f"OUTPUT_DIRECTORY={OUT}")


if __name__ == "__main__":
    status = 1
    main()
    status = 0
    sys.exit(status)
