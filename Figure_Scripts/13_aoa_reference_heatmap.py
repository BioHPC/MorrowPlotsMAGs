#!/usr/bin/env python3
"""Add reviewed reference evidence while preserving MAG annotation rules."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
from collections import defaultdict
import csv
import hashlib
import shutil

BASE = workdir() / "results/fixed252_cgt70_conlt10"
OLD = BASE / "itol_aoa36_gene_panel"
ROOT = BASE / "aoa_reference_assessment"
SEARCH = ROOT / "panel_search"
OUT = BASE / "itol_aoa36_gene_panel_with_reference_evidence"
MAP = ROOT / "gene_prediction/reference_gene_to_genome.tsv"
KOFAM = SEARCH / "reference_panel.kofam.detail.tsv"
AMOA = SEARCH / "amoA_seed_hits_with_genomes.tsv"
BC = SEARCH / "BC_reference_hits_with_genomes.tsv"
KO_COL = {
    "K10945": "amoB",
    "K10946": "amoC",
    "K03320": "amt",
    "K01915": "glnA",
    "K04751": "PII",
    "K04752": "PII",
}
COLS = ["amoA", "amoB", "amoC", "amt", "glnA", "PII"]
REVIEWED_A = {
    "GCA_025924135.1__JAICEO010000161.1_3",
    "GCA_021324715.1__JAJPIN010000202.1_9",
    "GCA_036522495.1__DATDFS010000185.1_1",
    "GCA_035643635.1__DASQQB010000034.1_6",
    "GCA_025449515.1__JANWJI010000052.1_17",
    "GCA_036522495.1__DATDFS010000255.1_4",
    "GCA_041156085.1__JBEVTH010000123.1_8",
}


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows, fields):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    print("STATUS=STARTED")
    if OUT.exists():
        raise FileExistsError(f"Output already exists: {OUT}")
    gene_rows = read(MAP)
    genes = {row["gene_id"]: row for row in gene_rows}
    if len(genes) != len(gene_rows):
        raise ValueError("Duplicate gene IDs")
    tips = {row["tree_tip"] for row in gene_rows}
    if len(tips) != 6:
        raise ValueError("Expected six reference tips")
    a_hits = {
        row["gene_id"] for row in read(AMOA) if row["reference_id"].startswith("AOA_")
    }
    if a_hits != REVIEWED_A:
        raise ValueError("AmoA results differ from the reviewed candidate set")
    bc_rows = read(BC)
    bc_supported = {
        row["gene_id"]
        for row in bc_rows
        if row["reference_id"].startswith(("REF_nmr_", "REF_nga_", "REF_nvn_"))
    }
    hits = defaultdict(lambda: defaultdict(set))
    accepted_genes = set()
    with KOFAM.open() as handle:
        for line in handle:
            if not line.lstrip().startswith("*"):
                continue
            fields = line.split()
            gene, ko = fields[1:3]
            if gene not in genes:
                raise ValueError(f"Unknown accepted gene: {gene}")
            column = KO_COL.get(ko)
            if column is None:
                continue
            if column in ("amoB", "amoC") and gene not in bc_supported:
                raise ValueError(f"Missing B/C reference support: {gene}")
            hits[genes[gene]["tree_tip"]][column].add(gene)
            accepted_genes.add(gene)
    for gene in REVIEWED_A:
        if gene not in genes:
            raise ValueError(f"Missing reviewed AmoA gene: {gene}")
        hits[genes[gene]["tree_tip"]]["amoA"].add(gene)
    states = {}
    for tip in tips:
        states[tip] = {}
        for column in COLS:
            selected = hits[tip][column]
            if column == "amoA":
                value = 2 if selected else 0
            else:
                value = (
                    2
                    if any((genes[g]["partial"] == "00" for g in selected))
                    else 1 if selected else 0
                )
            states[tip][column] = value
    matrix = read(OLD / "gene_evidence_matrix.tsv")
    reference_rows = [r for r in matrix if r["type"] == "GTDB_reference"]
    if {r["tree_tip"] for r in reference_rows} != tips:
        raise ValueError("Reference tree IDs do not match the gene metadata")
    for row in reference_rows:
        for column in COLS:
            row[column] = states[row["tree_tip"]][column]
    heatmap = (OLD / "02_gene_evidence_heatmap.txt").read_text()
    header, data = heatmap.split("\nDATA\n", 1)
    output_lines = []
    updated = set()
    for line in data.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if parts[0] in states:
            parts = [parts[0]] + [str(states[parts[0]][c]) for c in COLS]
            updated.add(parts[0])
        output_lines.append("\t".join(parts))
    if updated != tips:
        raise ValueError("Did not update exactly six heatmap rows")
    extra = [
        row
        for row in bc_rows
        if row["gene_id"] not in accepted_genes
        and row["reference_id"].startswith(("REF_nmr_", "REF_nga_", "REF_nvn_"))
    ]
    OUT.mkdir()
    for name in (
        "01_aoa36_plus6refs.newick",
        "03_completeness_heatmap.txt",
        "04_contamination_heatmap.txt",
        "tree_tip_manifest.tsv",
    ):
        shutil.copy2(OLD / name, OUT / name)
    (OUT / "02_gene_evidence_heatmap.txt").write_text(
        header + "\nDATA\n" + "\n".join(output_lines) + "\n"
    )
    write(OUT / "gene_evidence_matrix.tsv", matrix, list(matrix[0]))
    write(OUT / "reference_BC_below_threshold_matches.tsv", extra, list(bc_rows[0]))
    details = []
    for tip in sorted(tips):
        for column in COLS:
            for gene in sorted(hits[tip][column]):
                details.append(
                    {
                        "tree_tip": tip,
                        "column": column,
                        "gene_id": gene,
                        "length_aa": genes[gene]["length_aa"],
                        "partial": genes[gene]["partial"],
                        "evidence": (
                            "reviewed_AOA_seed_match"
                            if column == "amoA"
                            else (
                                "accepted_KOfam_plus_AOA_reference_match"
                                if column in ("amoB", "amoC")
                                else "accepted_KOfam"
                            )
                        ),
                    }
                )
    write(OUT / "reference_supported_gene_evidence.tsv", details, list(details[0]))
    (OUT / "README_reference_update.txt").write_text(
        "Tree and 36 MAG gene rows unchanged.\nSix reference gene rows assessed using the downloaded exact assemblies.\namoA: seven reviewed long candidates across six genomes.\nB/C: accepted KOfam hit plus AOA reference-sequence support.\nOther columns: accepted KOfam hits; same KOs as the MAG panel.\n0 means no qualifying detection under these rules, not biological absence.\nTH1177 has a 123-aa C fragment and GCA_036522495.1 has a 57-aa C fragment supported by sequence similarity but below KOfam threshold. These remain 0 in the primary matrix for consistency with MAG rules; their evidence is retained in reference_BC_below_threshold_matches.tsv.\nReference completeness and contamination remain unassessed.\n"
    )
    files = sorted((p for p in OUT.iterdir() if p.is_file()))
    with (OUT / "output_sha256.tsv").open("w") as handle:
        handle.write("file\tsha256\n")
        for path in files:
            handle.write(
                f"{path.name}\t{hashlib.sha256(path.read_bytes()).hexdigest()}\n"
            )
    print("REFERENCE_STATES: 0=no qualifying hit; 1=partial; 2=long/non-partial")
    print("tree_tip\t" + "\t".join(COLS))
    for tip in sorted(tips):
        print(tip + "\t" + "\t".join((str(states[tip][c]) for c in COLS)))
    print(f"OUTPUT_DIRECTORY={OUT}")
    print("REFERENCE_ROWS_UPDATED=6")
    print("STATUS=SUCCESS")


if __name__ == "__main__":
    main()
