#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import argparse
import hashlib
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ANI = 99
EXPECTED_REPS = 126
REV = workdir()
BASE = REV / "results/fixed252_cgt70_conlt10"
GENES = BASE / configured_path("functional_genes_20261013T154353493912Z")
REPS = REV / f"deliverables/fixed252_cgt70_conlt10/ani{ANI}/representatives.tsv"
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = BASE / f"functional_overview_ani{ANI}_{TAG}"
COG_NAMES = {
    "A": "RNA processing and modification",
    "B": "Chromatin structure and dynamics",
    "C": "Energy production and conversion",
    "D": "Cell cycle control and chromosome partitioning",
    "E": "Amino acid transport and metabolism",
    "F": "Nucleotide transport and metabolism",
    "G": "Carbohydrate transport and metabolism",
    "H": "Coenzyme transport and metabolism",
    "I": "Lipid transport and metabolism",
    "J": "Translation and ribosome biogenesis",
    "K": "Transcription",
    "L": "Replication, recombination and repair",
    "M": "Cell wall/membrane/envelope biogenesis",
    "N": "Cell motility",
    "O": "Protein modification, turnover and chaperones",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolite biosynthesis and transport",
    "R": "General function prediction only",
    "S": "Function unknown",
    "T": "Signal transduction",
    "U": "Intracellular trafficking and secretion",
    "V": "Defense mechanisms",
    "W": "Extracellular structures",
    "Y": "Nuclear structure",
    "Z": "Cytoskeleton",
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def rows(path):
    with path.open() as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_table(path, data):
    if not data:
        raise ValueError(f"No data for {path}")
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(data[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(data)


def normalize(value):
    value = Path(value.strip()).name
    value = re.sub("\\.(fa|fna|fasta)$", "", value)
    return re.sub("^(?:sod_grass|sg)_(CCC|COA|CS)_Control(?=[._]|$)", "SG_\\1", value)


def assigned(value):
    return value.strip() not in {"", "-", "NA", "None"}


def eggnog_rows(path):
    with path.open() as handle:
        fields = None
        for line in handle:
            if line.startswith("#query\t"):
                fields = line.rstrip("\r\n").lstrip("#").split("\t")
                break
        if fields is None:
            raise ValueError("eggNOG #query header not found")
        reader = csv.DictReader(
            (line for line in handle if line.strip() and (not line.startswith("#"))),
            fieldnames=fields,
            delimiter="\t",
        )
        yield from reader


def save_figure(fig, name):
    for extension in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"{name}.{extension}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_a(data):
    keys = ["COG_category_percent", "eggnog_KO_percent", "kofam_KO_percent"]
    labels = [
        "COG category\n(eggNOG)",
        "KEGG ortholog\n(eggNOG)",
        "KEGG ortholog\n(KOfam; threshold passed)",
    ]
    colors = ["#0072B2", "#009E73", "#CC79A7"]
    values = [np.array([r[k] for r in data]) for k in keys]
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    box = ax.boxplot(
        values,
        positions=[1, 2, 3],
        widths=0.48,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "black", "linewidth": 1.5},
    )
    rng = np.random.default_rng(20261016)
    for i, (arr, color, patch) in enumerate(zip(values, colors, box["boxes"]), 1):
        patch.set_facecolor(color)
        patch.set_alpha(0.2)
        ax.scatter(
            rng.uniform(i - 0.14, i + 0.14, len(arr)),
            arr,
            color=color,
            s=15,
            alpha=0.7,
            edgecolors="none",
            zorder=3,
        )
    ax.set_xticks([1, 2, 3])
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Predicted genes with assignment (%)")
    ax.set_title("A  Functional annotation coverage", loc="left")
    ax.text(
        1,
        1.02,
        f"{len(data)} MAGs · {ANI}% ANI representatives",
        transform=ax.transAxes,
        ha="right",
        fontsize=9,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save_figure(fig, "overview_A_annotation_coverage")


def plot_b(summary):
    data = sorted(summary, key=lambda r: (-r["median_percent"], r["COG"]))
    med = np.array([r["median_percent"] for r in data])
    low = np.array([r["q25_percent"] for r in data])
    high = np.array([r["q75_percent"] for r in data])
    y = np.arange(len(data))
    fig, ax = plt.subplots(figsize=(10.5, 9.0))
    colors = ["#999999" if r["COG"] in {"R", "S"} else "#0072B2" for r in data]
    ax.barh(y, med, color=colors, alpha=0.8, height=0.7)
    ax.errorbar(
        med,
        y,
        xerr=np.vstack([med - low, high - med]),
        fmt="none",
        ecolor="#222222",
        capsize=2,
        linewidth=1,
    )
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['COG']}  {r['category']}" for r in data], fontsize=9)
    ax.invert_yaxis()
    ax.set_xlim(left=0)
    ax.set_xlabel("Predicted genes per MAG (%) — median and IQR")
    ax.set_title("B  COG functional categories", loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", alpha=0.18)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save_figure(fig, "overview_B_COG_categories")


def main():
    inputs = {
        "gene_map": GENES / "gene_to_mag.tsv",
        "gene_summary": GENES / "mag_gene_summary.tsv",
        "eggnog": GENES / "eggnog/all_152.emapper.annotations",
        "kofam": GENES
        / configured_path("annotation_audit_20261015T135104166222Z")
        / "kofam_accepted_assignments.tsv",
        "representatives": REPS,
    }
    for path in inputs.values():
        if not path.is_file():
            raise FileNotFoundError(path)
    gene_mag = {}
    totals = Counter()
    for row in rows(inputs["gene_map"]):
        gene, mag = (row["gene_id"], row["mag_id"])
        if gene in gene_mag:
            raise ValueError(f"Duplicate gene: {gene}")
        gene_mag[gene] = mag
        totals[mag] += 1
    if len(gene_mag) != 588414 or len(totals) != 152:
        raise ValueError("Unexpected gene/MAG counts")
    summary = list(rows(inputs["gene_summary"]))
    if len(summary) != 152 or {r["mag_id"] for r in summary} != set(totals):
        raise ValueError("Gene summary MAGs do not match gene map")
    for row in summary:
        if int(row["genes"]) != totals[row["mag_id"]]:
            raise ValueError(f"Gene count mismatch: {row['mag_id']}")
    canonical = {}
    for mag in totals:
        key = normalize(mag)
        if key in canonical:
            raise ValueError(f"Ambiguous normalized MAG ID: {key}")
        canonical[key] = mag
    rep_rows = list(rows(REPS))
    if len(rep_rows) != EXPECTED_REPS:
        raise ValueError(f"Expected {EXPECTED_REPS} representatives, found {len(rep_rows)}")
    matching_columns = {}
    for column in rep_rows[0]:
        values = [normalize(r.get(column) or "") for r in rep_rows]
        if len(set(values)) == EXPECTED_REPS and all((v in canonical for v in values)):
            matching_columns[column] = tuple((canonical[v] for v in values))
    if not matching_columns:
        raise ValueError(
            "Cannot identify representative MAG column. Columns: "
            + ", ".join(rep_rows[0])
        )
    if len(set(matching_columns.values())) != 1:
        raise ValueError("Multiple representative columns disagree")
    selected = set(next(iter(matching_columns.values())))
    coverage = defaultdict(Counter)
    category_counts = defaultdict(Counter)
    seen = set()
    for row in eggnog_rows(inputs["eggnog"]):
        gene = row["query"]
        if gene not in gene_mag or gene in seen:
            raise ValueError(f"Unknown or duplicate eggNOG gene: {gene}")
        seen.add(gene)
        mag = gene_mag[gene]
        coverage[mag]["eggnog_annotation_rows"] += 1
        if assigned(row["COG_category"]):
            raw = row["COG_category"].strip()
            if not re.fullmatch("[A-Z,;| ]+", raw):
                raise ValueError(f"Unexpected COG value: {raw}")
            cats = set(re.findall("[A-Z]", raw))
            if not cats or cats - set(COG_NAMES):
                raise ValueError(f"Unrecognized COG categories: {raw}")
            coverage[mag]["COG_category_genes"] += 1
            for category in cats:
                category_counts[mag][category] += 1
        if assigned(row["KEGG_ko"]):
            coverage[mag]["eggnog_KO_genes"] += 1
    accepted = set()
    for row in rows(inputs["kofam"]):
        gene = row["gene_id"]
        if gene not in gene_mag:
            raise ValueError(f"Unknown KOfam gene: {gene}")
        if row["mag_id"] != gene_mag[gene]:
            raise ValueError(f"KOfam MAG mismatch: {gene}")
        accepted.add(gene)
    for gene in accepted:
        coverage[gene_mag[gene]]["kofam_KO_genes"] += 1
    all_data = []
    for mag in sorted(totals):
        total = totals[mag]
        row = {
            "mag_id": mag,
            "display_mag_id": normalize(mag),
            f"ANI{ANI}_representative": "YES" if mag in selected else "NO",
            "predicted_genes": total,
            "eggnog_annotation_rows": coverage[mag]["eggnog_annotation_rows"],
        }
        for prefix in ("COG_category", "eggnog_KO", "kofam_KO"):
            number = coverage[mag][prefix + "_genes"]
            row[prefix + "_genes"] = number
            row[prefix + "_percent"] = 100 * number / total
        all_data.append(row)
    selected_data = [row for row in all_data if row[f"ANI{ANI}_representative"] == "YES"]
    category_data = []
    category_summary = []
    for category, name in COG_NAMES.items():
        values = []
        for mag in sorted(selected):
            count = category_counts[mag][category]
            percent = 100 * count / totals[mag]
            values.append(percent)
            category_data.append(
                {
                    "mag_id": mag,
                    "display_mag_id": normalize(mag),
                    "COG": category,
                    "category": name,
                    "assigned_genes": count,
                    "predicted_genes": totals[mag],
                    "percent": percent,
                }
            )
        q25, median, q75 = np.percentile(values, [25, 50, 75])
        category_summary.append(
            {
                "COG": category,
                "category": name,
                "MAGs": len(values),
                "median_percent": float(median),
                "q25_percent": float(q25),
                "q75_percent": float(q75),
            }
        )
    OUT.mkdir(parents=True, exist_ok=False)
    write_table(OUT / "annotation_coverage_all152.tsv", all_data)
    write_table(OUT / f"overview_A_data_{EXPECTED_REPS}MAGs.tsv", selected_data)
    write_table(OUT / f"overview_B_data_{EXPECTED_REPS}MAGs.tsv", category_data)
    write_table(OUT / "overview_B_category_summary.tsv", category_summary)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    plot_a(selected_data)
    plot_b(category_summary)
    (OUT / "figure_notes.txt").write_text(
        f"Overview A: annotation coverage in {EXPECTED_REPS} representatives at {ANI}% ANI.\nEach point is one MAG; denominator is all predicted genes in that MAG.\nBoxes show median and quartiles; whiskers extend to observations within 1.5 IQR. All observations are displayed as points.\nCOG assignment includes R (general prediction) and S (unknown function).\neggNOG KO and threshold-passing KOfam KO assignments are counted separately. Multiple KOfam KOs for one gene count once in A.\nOverview B: median percentage of predicted genes assigned to each COG category across the {EXPECTED_REPS} MAGs; error bars show the 25th–75th percentiles.\nEach gene contributes once to every assigned category. Percentages across categories may exceed 100%; unassigned genes remain in the denominator.\nAll 25 standard COG categories are shown, including zero-count categories.\nEach MAG receives equal weight. These are descriptive genome summaries, not sample abundance estimates or treatment comparisons.\nAnnotation coverage for all 152 MAGs is also supplied as a table.\n"
    )
    (OUT / "software_versions.txt").write_text(
        f"Python={sys.version}\nmatplotlib={matplotlib.__version__}\nnumpy={np.__version__}\n"
    )
    with (OUT / "output_sha256.tsv").open("w") as handle:
        handle.write("file\tsha256\n")
        for path in sorted(OUT.iterdir()):
            if path.name != "output_sha256.tsv":
                handle.write(f"{path.name}\t{sha(path)}\n")
    print("OUTPUT_DIRECTORY=%s" % (OUT,))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Functional overview for a dereplicated catalogue")
    parser.add_argument("--ani", type=int, choices=(99, 95), default=99)
    ANI = parser.parse_args().ani
    EXPECTED_REPS = {99: 126, 95: 87}[ANI]
    REPS = REV / f"deliverables/fixed252_cgt70_conlt10/ani{ANI}/representatives.tsv"
    OUT = BASE / f"functional_overview_ani{ANI}_{TAG}"

    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
