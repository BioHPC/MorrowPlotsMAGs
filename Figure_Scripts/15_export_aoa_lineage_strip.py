#!/usr/bin/env python3
"""Summarize amoA placements and export the current 31-tip Figure 3 strip."""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import re
from Bio import Phylo

FIGURE_TIPS = "COA_IF.bin.68\nREF_GCA_025924135.1_TH1177\nCCC_Control.bin.23_sub\nCOA_Control.bin.52\nCS_Control.bin.64_sub\nSG_CCC.025\nREF_GCA_021324715.1_TA-21\nCCC_OF.bin.16\nSG_CCC.bin.29\nCS_IF.011\nREF_GCA_035643635.1_DASQQB01\nCCC_IF.003_sub\nCOA_IF.bin.91\nCS_IF.003_sub\nSG_COA.001\nCS_Control.bin.9_sub\nCOA_Control.bin.73\nCCC_Control.bin.25_sub\nREF_GCA_025449515.1_JARBAU01\nCCC_IF.bin.28\nCOA_IF.007_sub\nCCC_Control.bin.47\nSG_COA.019\nCOA_IF.bin.70_sub\nCS_Control.bin.78\nCCC_IF.bin.124\nREF_GCA_041156085.1_JAFAQB01\nCCC_Control.001_sub\nCS_IF.bin.83_sub\nCS_Control.001\nREF_GCA_036522495.1_JAFAQB01".splitlines()
MIN_SITES = 297
MIN_LWR = 0.95
COLORS = {
    "NS-Alpha": "#A6DBA0",
    "NS-Beta": "#009E73",
    "NS-Gamma": "#0072B2",
    "NS-Delta": "#E69F00",
    "NS-Epsilon": "#CC79A7",
    "NS-Zeta": "#1F78B4",
    "Conflicting": "#D55E00",
    "Unassigned": "#BDBDBD",
}
DISPLAY = dict(
    zip(
        COLORS,
        [
            "NS-α",
            "NS-β",
            "NS-γ",
            "NS-δ",
            "NS-ε",
            "NS-ζ",
            "Conflicting amoA lineages",
            "Unassigned",
        ],
    )
)


def write_tsv(path, rows, fields):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--jplace", required=True, type=Path)
    parser.add_argument("--qc", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    data = json.loads(args.jplace.read_text())
    with args.qc.open() as f:
        qc_rows = list(csv.DictReader(f, delimiter="\t"))
    qc = {r["query_id"]: r for r in qc_rows}
    if len(qc) != len(qc_rows) or len(qc) != 37:
        raise ValueError("Expected 37 unique query IDs")
    newick = re.sub("\\{(\\d+)\\}", "[edge=\\1]", data["tree"])
    tree = Phylo.read(io.StringIO(newick), "newick")
    terminals = tree.get_terminals()
    all_tips = {t.name for t in terminals}
    if len(all_tips) != len(terminals) or len(all_tips) != 1190:
        raise ValueError("Unexpected reference tree tips")
    pattern = "^(N[CPST]-(?:Alpha|Beta|Gamma|Delta|Epsilon|Zeta|Eta|Theta))(?=[_.-])"
    labels, groups = ({}, defaultdict(set))
    for tip in all_tips:
        match = re.match(pattern, tip)
        labels[tip] = match[1] if match else "Unresolved"
        groups[labels[tip]].add(tip)
    for label, members in groups.items():
        if label.startswith("NS-"):
            observed = {
                t.name for t in tree.common_ancestor(sorted(members)).get_terminals()
            }
            if observed != members:
                raise ValueError(f"Published lineage is not monophyletic: {label}")
    edges = {}
    for node in tree.find_clades():
        if not node.comment:
            continue
        edge = int(node.comment.split("=")[1])
        side = {t.name for t in node.get_terminals()}
        candidates = set()
        for part in (side, all_tips - side):
            labs = {labels[t] for t in part}
            if len(labs) == 1:
                lab = next(iter(labs))
                if lab != "Unresolved" and part < groups[lab]:
                    candidates.add(lab)
        edges[edge] = next(iter(candidates)) if len(candidates) == 1 else "Unresolved"
    fields = data["fields"]
    ei, wi = (fields.index("edge_num"), fields.index("like_weight_ratio"))
    genes, masses, seen = ([], [], set())
    for item in data["placements"]:
        totals = Counter()
        for placement in item["p"]:
            weight = float(placement[wi])
            if not 0 <= weight <= 1:
                raise ValueError("Invalid likelihood weight")
            totals[edges[int(placement[ei])]] += weight
        if abs(sum(totals.values()) - 1) > 0.001:
            raise ValueError("Placement weights do not sum to one")
        best, support = totals.most_common(1)[0]
        names = item.get("n", []) or [x[0] for x in item.get("nm", [])]
        for name in names:
            if name in seen or name not in qc:
                raise ValueError(f"Duplicate or unknown query: {name}")
            seen.add(name)
            row = dict(qc[name])
            eligible = int(row["aligned_acgt_sites"]) >= MIN_SITES
            supported = support >= MIN_LWR and best.startswith("NS-")
            row.update(
                best_lineage=best,
                lineage_LWR=f"{support:.8f}",
                reported_lineage=best if eligible and supported else "Unassigned",
                assignment_status=(
                    "INSUFFICIENT_ALIGNED_SEQUENCE"
                    if not eligible
                    else "SUPPORTED_PLACEMENT" if supported else "UNRESOLVED_PLACEMENT"
                ),
            )
            genes.append(row)
            for lineage, weight in sorted(totals.items()):
                masses.append(
                    dict(query_id=name, lineage=lineage, LWR=f"{weight:.10f}")
                )
    if seen != set(qc):
        raise ValueError("Missing queries in placement output")
    genes.sort(key=lambda r: r["query_id"])
    by_tip = defaultdict(list)
    for row in genes:
        by_tip[row["tree_tip"]].append(row)
    figure = []
    for tip in FIGURE_TIPS:
        rows = by_tip[tip]
        calls = sorted(
            {
                r["reported_lineage"]
                for r in rows
                if r["reported_lineage"] != "Unassigned"
            }
        )
        call = "Conflicting" if len(calls) > 1 else calls[0] if calls else "Unassigned"
        reason = (
            "CONFLICTING_GENE_PLACEMENTS"
            if len(calls) > 1
            else (
                "SUPPORTED_GENE_PLACEMENT"
                if calls
                else (
                    "NO_AMOA_QUERY_AVAILABLE"
                    if not rows
                    else "INSUFFICIENT_OR_UNRESOLVED_EVIDENCE"
                )
            )
        )
        figure.append(
            dict(
                tree_tip=tip,
                kind="reference" if tip.startswith("REF_") else "study_MAG",
                lineage=call,
                status=reason,
                supported_lineages=";".join(calls),
                query_ids=";".join((r["query_id"] for r in rows)),
                gene_ids=";".join((r["gene_id"] for r in rows)),
            )
        )
    args.out.mkdir(parents=True, exist_ok=False)
    write_tsv(args.out / "amoA_gene_lineage_evidence.tsv", genes, list(genes[0]))
    write_tsv(
        args.out / "amoA_lineage_weights.tsv", masses, ["query_id", "lineage", "LWR"]
    )
    write_tsv(args.out / "Figure3_lineage_assignments.tsv", figure, list(figure[0]))
    used = [lab for lab in COLORS if any((r["lineage"] == lab for r in figure))]
    strip = args.out / "Figure3_AOA_lineage_31tips.txt"
    with strip.open("w") as f:
        f.write(
            "DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tAOA lineage (amoA)\n"
        )
        f.write("COLOR\t#000000\nCOLOR_BRANCHES\t0\nSTRIP_WIDTH\t25\n")
        f.write("LEGEND_TITLE\tAOA lineage (amoA placement)\n")
        f.write("LEGEND_SHAPES\t" + "\t".join(("1" for _ in used)) + "\n")
        f.write("LEGEND_COLORS\t" + "\t".join((COLORS[x] for x in used)) + "\n")
        f.write("LEGEND_LABELS\t" + "\t".join((DISPLAY[x] for x in used)) + "\nDATA\n")
        for row in figure:
            lab = row["lineage"]
            f.write(f"{row['tree_tip']}\t{COLORS[lab]}\t{DISPLAY[lab]}\n")
    (args.out / "METHODS.txt").write_text(
        "amoA queries placed on the Alves et al. 2018 reference topology using EPA-ng; RAxML-NG fitted branch lengths/model parameters under GTR+G4+F. Lineage LWR is summed over edges within the published lineage crown. Stem/inter-lineage edges remain unresolved. Reporting requires >=297 of 594 aligned ACGT sites and lineage LWR >=0.95. These are analysis-specific screening criteria, not calibrated accuracy guarantees or bootstrap values. Partial predictions may receive lineage assignments but remain partial in the gene evidence table. Discordant qualifying genes yield Conflicting. Missing queries or insufficient evidence yield Unassigned; no genus-based imputation.\n"
    )
    paths = [args.jplace, args.qc, Path(__file__).resolve()]
    paths += sorted((p for p in args.out.iterdir() if p.is_file()))
    with (args.out / "sha256.tsv").open("w") as f:
        f.write("sha256\tpath\n")
        for path in paths:
            f.write(
                hashlib.sha256(path.read_bytes()).hexdigest()
                + "\t"
                + str(path.resolve())
                + "\n"
            )
    for kind in ("study_MAG", "reference"):
        print(kind, dict(Counter((r["lineage"] for r in figure if r["kind"] == kind))))
    for row in figure:
        if row["lineage"] == "Conflicting":
            print(
                "CONFLICT=" + row["tree_tip"] + " LINEAGES=" + row["supported_lineages"]
            )
    print(f"ITOL_FILE={strip.resolve()}")
    print(f"OUTPUT_DIRECTORY={args.out.resolve()}")
    print("TREE_TIPS=31\nSTATUS=SUCCESS")


if __name__ == "__main__":
    main()
