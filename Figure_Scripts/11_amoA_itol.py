#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import re
import shutil
import sys
from datetime import datetime, timezone
from Bio import Phylo

REV = workdir()
RUN = (
    REV
    / "results/fixed252_cgt70_conlt10"
    / configured_path("functional_genes_20261013T154353493912Z")
    / configured_path("aoa_phylogeny_20261015T145236652857Z")
    / configured_path("iqtree_20261015T151018377448Z")
)
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = RUN / f"itol_{TAG}"
REFERENCES = {
    "REF_Nmar": "REF_Nitrosopumilus_maritimus",
    "REF_Ngar": "REF_Ca_Nitrososphaera_gargensis",
    "REF_Nvie": "REF_Nitrososphaera_viennensis",
    "REF_Neve": "REF_Ca_Nitrososphaera_evergladensis",
    "REF_Nfra": "REF_Ca_Nitrosocosmicus_franklandianus",
    "REF_Ncav": "REF_Ca_Nitrosocaldus_cavascurensis",
    "REF_Ndev": "REF_Nitrosotalea_devaniterrae",
    "REF_Ncat": "REF_Ca_Nitrosomarinus_catalinensis",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = RUN / "amoA.treefile"
    metadata = RUN / "tip_metadata.tsv"
    tree = Phylo.read(source, "newick")
    original_ids = [tip.name for tip in tree.get_terminals()]
    if len(original_ids) != 33 or len(set(original_ids)) != 33:
        raise ValueError("Expected 33 unique tips")
    with metadata.open() as handle:
        rows = {row["tip_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    if set(rows) != set(original_ids):
        raise ValueError("Tree and metadata IDs disagree")
    names = {}
    for old in original_ids:
        if old in REFERENCES:
            new = REFERENCES[old]
        else:
            new = rows[old]["label"]
        if not re.fullmatch("[A-Za-z0-9_.-]+", new):
            raise ValueError(f"Unexpected label characters: {new}")
        names[old] = new
    if len(set(names.values())) != 33:
        raise ValueError("New labels are not unique")
    original = source.read_text()
    pattern = re.compile("(?<=[(,])([^():,;\\s]+)(?=:)")
    encountered = []

    def rename(match):
        old = match.group(1)
        if old not in names:
            raise ValueError(f"Unexpected leaf token: {old}")
        encountered.append(old)
        return names[old]

    renamed = pattern.sub(rename, original)
    if sorted(encountered) != sorted(original_ids):
        raise ValueError("Did not replace every leaf exactly once")
    OUT.mkdir(parents=True, exist_ok=False)
    output = OUT / "amoA_display_labels.newick"
    output.write_text(renamed)
    check = Phylo.read(output, "newick")
    if {t.name for t in check.get_terminals()} != set(names.values()):
        raise ValueError("Exported tree labels failed validation")
    with (OUT / "tip_label_mapping.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["original_tip_id", "display_tip_id", "type", "source_id"])
        for old in original_ids:
            writer.writerow(
                [old, names[old], rows[old]["type"], rows[old]["source_id"]]
            )
    shutil.copy2(metadata, OUT / "original_tip_metadata.tsv")
    (OUT / "README.txt").write_text(
        "Display copy of the maximum-likelihood AmoA tree.\nOnly leaf labels were changed. Branch lengths, support labels, and topology are preserved exactly.\nSupport labels: SH-aLRT / ultrafast bootstrap.\nInterpret as unrooted; the first displayed tip is not an outgroup.\nIdentical sequences have no resolved relative branching order.\nGene suffixes are retained to distinguish proteins from the same MAG.\n"
    )
    with (OUT / "output_sha256.tsv").open("w") as handle:
        handle.write("file\tsha256\n")
        for path in sorted(OUT.iterdir()):
            if path.name != "output_sha256.tsv":
                handle.write(f"{path.name}\t{sha(path)}\n")
    print("OUTPUT_DIRECTORY=%s" % (OUT,))


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
