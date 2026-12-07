#!/usr/bin/env python3
"""Export 36 MAGs plus six GTDB references and gene-evidence annotations."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
from collections import defaultdict
import csv
import hashlib
import re
from Bio import Phylo

REV = workdir()
BASE = REV / "results/fixed252_cgt70_conlt10"
GENES = BASE / configured_path("functional_genes_20261013T154353493912Z")
PREP = GENES / configured_path("aoa_heatmap_inputs_20261030T231554505451Z")
EVIDENCE = PREP / configured_path("gene_evidence_20261030T232212499756Z")
SELECTED = PREP / "selected_MAGs.tsv"
ACCEPTED = GENES / configured_path(
    "annotation_audit_20261015T135104166222Z/kofam_accepted_assignments.tsv"
)
PROTEINS = GENES / "all_152.proteins.faa"
COMPARISON = EVIDENCE / configured_path(
    "reference_check_20261030T233853489895Z/BC_reference_comparison.tsv"
)
TREE = BASE / configured_path(
    "gtdbtk_all252_20261005T141920889465946Z/classify/gtdbtk.ar53.classify.tree"
)
OUT = BASE / "itol_aoa36_gene_panel"
REFERENCES = {
    "GCA_021324715.1": "TA-21",
    "GCA_025449515.1": "JARBAU01",
    "GCA_025924135.1": "TH1177",
    "GCA_035643635.1": "DASQQB01",
    "GCA_036522495.1": "JAFAQB01",
    "GCA_041156085.1": "JAFAQB01",
}
KO_COLUMN = {
    "K10945": "amoB",
    "K10946": "amoC",
    "K03320": "amt",
    "K01915": "glnA",
    "K04751": "PII",
    "K04752": "PII",
}
COLUMNS = ["amoA", "amoB", "amoC", "amt", "glnA", "PII"]


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def heatmap(path, label, columns, data, maximum, color, gene=False):
    settings = [
        "DATASET_HEATMAP",
        "SEPARATOR TAB",
        f"DATASET_LABEL\t{label}",
        f"COLOR\t{color}",
        "FIELD_LABELS\t" + "\t".join(columns),
        "COLOR_MIN\t#FFFFFF",
        f"COLOR_MAX\t{color}",
        "COLOR_NAN\t#BDBDBD",
        "USER_MIN_VALUE\t0",
        f"USER_MAX_VALUE\t{maximum}",
        "STRIP_WIDTH\t25",
        "BORDER_WIDTH\t0.5",
        "BORDER_COLOR\t#888888",
        "SHOW_LABELS\t1",
        "LABEL_ROTATION\t45",
        "MARGIN\t5",
    ]
    if gene:
        settings += [
            "USE_MID_COLOR\t1",
            "COLOR_MID\t#FDD0A2",
            "USER_MID_VALUE\t1",
            "AUTO_LEGEND\t0",
            "LEGEND_TITLE\tGene evidence",
            "LEGEND_SHAPES\t1\t1\t1\t1",
            "LEGEND_COLORS\t#E6550D\t#FDD0A2\t#FFFFFF\t#BDBDBD",
            "LEGEND_LABELS\tLong/non-partial supported prediction\tPartial prediction only\tNot detected\tNot assessed",
        ]
    else:
        settings += ["AUTO_LEGEND\t1"]
    path.write_text(
        "\n".join(settings)
        + "\nDATA\n"
        + "\n".join(
            (name + "\t" + "\t".join(map(str, values)) for name, values in data)
        )
        + "\n"
    )


def main():
    print("STATUS=STARTED", flush=True)
    inputs = [SELECTED, ACCEPTED, PROTEINS, COMPARISON, TREE]
    for path in inputs:
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(path)
    if OUT.exists():
        raise FileExistsError(
            f"Output already exists; preserve it before rerunning: {OUT}"
        )
    selected = read_tsv(SELECTED)
    mags = {row["mag_id"]: row for row in selected}
    if len(selected) != 36 or len(mags) != 36:
        raise ValueError("Expected 36 unique selected MAGs")
    if len({row["display_mag_id"] for row in selected}) != 36:
        raise ValueError("Display MAG IDs are not unique")
    assignments = defaultdict(lambda: defaultdict(set))
    gene_info = {}
    with ACCEPTED.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            mag = row["mag_id"]
            column = KO_COLUMN.get(row["KO"])
            if mag not in mags or column is None:
                continue
            gene = row["gene_id"]
            assignments[mag][column].add(gene)
            if gene in gene_info and gene_info[gene]["mag_id"] != mag:
                raise ValueError(f"Conflicting MAG assignment: {gene}")
            gene_info[gene] = {"mag_id": mag}
    reference_hits = {}
    for row in read_tsv(COMPARISON):
        if row["reference_group"] == "AOA" and row["bitscore"]:
            reference_hits[row["gene_id"], "amo" + row["candidate_subunit"]] = row
    for mag in mags:
        for column in ("amoB", "amoC"):
            for gene in assignments[mag][column]:
                if (gene, column) not in reference_hits:
                    raise ValueError(f"Missing AOA reference support: {gene}")
    partial = {}
    with PROTEINS.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            gene = line[1:].split()[0]
            if gene not in gene_info:
                continue
            match = re.search("\\bpartial=([01]{2})\\b", line)
            if match is None:
                raise ValueError(f"Missing Prodigal partial flag: {gene}")
            if gene in partial:
                raise ValueError(f"Duplicate protein ID: {gene}")
            partial[gene] = match.group(1)
    if set(partial) != set(gene_info):
        raise ValueError("Some accepted panel genes are missing from protein FASTA")
    states = {}
    evidence_rows = []
    for mag, row in mags.items():
        if int(row["amoA_long_candidates"]) > 0:
            amo_a = 2
        elif int(row["amoA_partial_candidates"]) > 0:
            amo_a = 1
        elif int(row["amoA_short_fragments"]) > 0:
            raise ValueError(f"Short-only amoA evidence requires manual review: {mag}")
        else:
            amo_a = 0
        states[mag] = {"amoA": amo_a}
        for column in COLUMNS[1:]:
            genes = assignments[mag][column]
            state = 2 if any((partial[g] == "00" for g in genes)) else 1 if genes else 0
            states[mag][column] = state
            for gene in sorted(genes):
                hit = reference_hits.get((gene, column), {})
                evidence_rows.append(
                    {
                        "mag_id": mag,
                        "display_mag_id": row["display_mag_id"],
                        "column": column,
                        "gene_id": gene,
                        "prodigal_partial": partial[gene],
                        "AOA_reference": hit.get("reference_id", ""),
                        "identity_percent": hit.get("identity_percent", ""),
                        "candidate_span_percent": hit.get("candidate_span_percent", ""),
                        "reference_span_percent": hit.get("reference_span_percent", ""),
                    }
                )
    tree = Phylo.read(TREE, "newick")
    tips = tree.get_terminals()
    tip_names = [tip.name for tip in tips]
    if len(set(tip_names)) != len(tip_names):
        raise ValueError("Duplicate input tree tip IDs")

    def accession(name):
        return re.sub("^(GB_|RS_)", "", name)

    mapping = {}
    for mag, row in mags.items():
        matches = [tip.name for tip in tips if tip.name in {mag, row["display_mag_id"]}]
        if len(matches) != 1:
            raise ValueError(f"Expected one tree tip for MAG {mag}: {matches}")
        mapping[matches[0]] = (row["display_mag_id"], mag, "MAG")
    for acc, genus in REFERENCES.items():
        matches = [tip.name for tip in tips if accession(tip.name) == acc]
        if len(matches) != 1:
            raise ValueError(f"Expected one reference tip for {acc}: {matches}")
        label = f"REF_{acc}_{genus}"
        mapping[matches[0]] = (label, acc, "GTDB_reference")
    keep = set(mapping)

    def prune(clade, root=False):
        if clade.is_terminal():
            return clade if clade.name in keep else None
        children = [prune(child) for child in clade.clades]
        clade.clades = [child for child in children if child is not None]
        if not clade.clades:
            return None
        if len(clade.clades) == 1 and (not root):
            child = clade.clades[0]
            child.branch_length = (clade.branch_length or 0) + (
                child.branch_length or 0
            )
            return child
        return clade

    tree.root = prune(tree.root, root=True)
    if tree.root is None:
        raise ValueError("Pruned tree is empty")
    while len(tree.root.clades) == 1:
        tree.root = tree.root.clades[0]
    tree.root.branch_length = 0
    if {tip.name for tip in tree.get_terminals()} != keep:
        raise ValueError("Pruned tip set does not match selection")
    tip_records = []
    gene_data = []
    completeness_data = []
    contamination_data = []
    matrix = []
    for tip in tree.get_terminals():
        original = tip.name
        display, source, kind = mapping[original]
        tip.name = display
        tip_records.append(
            {
                "tree_tip": display,
                "original_tree_tip": original,
                "source_id": source,
                "type": kind,
            }
        )
        if kind == "MAG":
            row = mags[source]
            values = [states[source][column] for column in COLUMNS]
            completeness = float(row["completeness"])
            contamination = float(row["contamination"])
            if not (70 < completeness <= 100 and 0 <= contamination < 10):
                raise ValueError(f"Unexpected quality values: {source}")
        else:
            values = ["X"] * len(COLUMNS)
            completeness = contamination = "X"
        gene_data.append((display, values))
        completeness_data.append((display, [completeness]))
        contamination_data.append((display, [contamination]))
        matrix.append(
            {
                "tree_tip": display,
                "type": kind,
                **dict(zip(COLUMNS, values)),
                "completeness": completeness,
                "contamination": contamination,
            }
        )
    for clade in tree.get_nonterminals():
        clade.name = None
        clade.confidence = None
    OUT.mkdir()
    Phylo.write(
        tree, OUT / "01_aoa36_plus6refs.newick", "newick", format_branch_length="%1.10g"
    )
    heatmap(
        OUT / "02_gene_evidence_heatmap.txt",
        "Gene evidence",
        COLUMNS,
        gene_data,
        2,
        "#E6550D",
        gene=True,
    )
    heatmap(
        OUT / "03_completeness_heatmap.txt",
        "Completeness (%)",
        ["Completeness (%)"],
        completeness_data,
        100,
        "#2166AC",
    )
    heatmap(
        OUT / "04_contamination_heatmap.txt",
        "Contamination (%)",
        ["Contamination (%)"],
        contamination_data,
        10,
        "#B2182B",
    )
    write_tsv(OUT / "tree_tip_manifest.tsv", list(tip_records[0]), tip_records)
    write_tsv(OUT / "gene_evidence_matrix.tsv", list(matrix[0]), matrix)
    write_tsv(
        OUT / "supporting_gene_evidence.tsv", list(evidence_rows[0]), evidence_rows
    )
    (OUT / "README.txt").write_text(
        "Upload 01_aoa36_plus6refs.newick to iTOL, then upload files 02-04.\nTree: pruned existing GTDB-Tk ar53 placement tree; 36 MAGs and six GTDB reference genomes. No new inference or biological rooting.\nInternal labels/support values omitted from display; original tree is unchanged. Reference labels are GTDB genus placeholders/accessions.\nGene states: 0=not detected; 1=partial only; 2=long amoA candidate or at least one non-partial supported prediction; X=not assessed.\namoA uses previously reviewed reference-search evidence, not a relaxed KOfam threshold. Long does not guarantee a complete gene.\namoB/amoC use accepted shared KOfam profiles plus reviewed AOA reference hits. These are putative homologs, not activity measurements.\namt=K03320; glnA=K01915; PII=K04751/K04752 only.\nReference gene and quality cells are not assessed (gray).\nNot detected is not evidence of biological absence.\nGene columns are evidence states, not gene copy counts.\n"
    )
    write_tsv(
        OUT / "input_checksums.tsv",
        ["path", "sha256"],
        [{"path": str(p), "sha256": sha(p)} for p in inputs],
    )
    outputs = sorted((p for p in OUT.iterdir() if p.is_file()))
    write_tsv(
        OUT / "output_checksums.tsv",
        ["path", "sha256"],
        [{"path": p.name, "sha256": sha(p)} for p in outputs],
    )
    print("MAGS=36")
    print("REFERENCES=6")
    print(f"TREE_TIPS={len(tree.get_terminals())}")
    for column in COLUMNS:
        counts = {
            value: sum((states[m][column] == value for m in mags))
            for value in (0, 1, 2)
        }
        print(
            f"COLUMN={column} NOT_DETECTED={counts[0]} PARTIAL_ONLY={counts[1]} LONG_OR_NONPARTIAL={counts[2]}"
        )
    print(f"TREE={OUT / '01_aoa36_plus6refs.newick'}")
    print(f"HEATMAP={OUT / '02_gene_evidence_heatmap.txt'}")
    print(f"OUTPUT_DIRECTORY={OUT}")
    print("STATUS=SUCCESS")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        print("STATUS=FAILED", flush=True)
        raise
