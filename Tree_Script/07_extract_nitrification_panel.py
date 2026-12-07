#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import sys
from collections import defaultdict
from datetime import datetime, timezone
from Bio import SeqIO

REV = workdir()
BASE = REV / "results/fixed252_cgt70_conlt10"
GENES = BASE / configured_path("functional_genes_20261013T154353493912Z")
TAX = GENES / configured_path("candidate_taxonomy_20261015T141315038371Z")
KOFAM = GENES / configured_path(
    "kofam_20261014T134303057794713Z/all_152.kofam.detail.tsv"
)
KO_LIST = REV / configured_path("databases/kofam_20261013T002100745040839Z/ko_list")
PANEL = ["K28504", "K10944", "K10945", "K10946", "K10535", "K00370", "K00371"]
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = GENES / f"nitrification_panel_{TAG}"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    mags = read(TAX / "all_152_MAGs_annotation_and_taxonomy.tsv")
    mag_info = {r["mag_id"]: r for r in mags}
    mapping = read(GENES / "gene_to_mag.tsv")
    genes = {r["gene_id"]: r for r in mapping}
    definitions = {r["knum"]: r for r in read(KO_LIST) if r["knum"] in PANEL}
    if len(mag_info) != 152 or len(genes) != 588414:
        raise ValueError("Unexpected MAG or gene counts")
    if set(definitions) != set(PANEL):
        raise ValueError("One or more panel KOs are missing from ko_list")
    if any((r["mag_id"] not in mag_info for r in genes.values())):
        raise ValueError("Gene-to-MAG mapping and taxonomy disagree")
    OUT.mkdir(exist_ok=False)
    with (OUT / "panel_KO_definitions.tsv").open("w") as stream:
        fields = ["knum", "threshold", "score_type", "definition"]
        w = csv.DictWriter(
            stream,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        w.writeheader()
        for ko in PANEL:
            w.writerow(definitions[ko])
    reported = defaultdict(set)
    accepted = defaultdict(set)
    selected_genes = set()
    with KOFAM.open() as source, (OUT / "all_reported_panel_hits.tsv").open(
        "w"
    ) as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "gene_id",
                "mag_id",
                "display_mag_id",
                "classification",
                "KO",
                "passes_kofam_threshold",
                "threshold",
                "score",
                "evalue",
                "definition",
                "contig_id",
                "start",
                "end",
                "strand",
            ]
        )
        for number, line in enumerate(source, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = next(csv.reader([line], delimiter="\t"))
            if len(fields) != 7:
                raise ValueError(f"Malformed KOfam row {number}")
            flag, gene, ko, threshold, score, evalue, definition = (
                field.strip() for field in fields
            )
            if ko not in PANEL:
                continue
            if gene not in genes or flag not in {"", "*"}:
                raise ValueError(f"Unexpected gene or flag at row {number}")
            position = genes[gene]
            mag = position["mag_id"]
            info = mag_info[mag]
            reported[mag, ko].add(gene)
            selected_genes.add(gene)
            if flag == "*":
                accepted[mag, ko].add(gene)
            w.writerow(
                [
                    gene,
                    mag,
                    info["display_mag_id"],
                    info["classification"],
                    ko,
                    "YES" if flag == "*" else "NO",
                    threshold,
                    score,
                    evalue,
                    definition,
                    position["contig_id"],
                    position["start"],
                    position["end"],
                    position["strand"],
                ]
            )
    header = [
        "mag_id",
        "display_mag_id",
        "classification",
        "completeness",
        "contamination",
    ]
    for ko in PANEL:
        header.extend([f"{ko}_reported_genes", f"{ko}_accepted_genes"])
    all_path = OUT / "panel_counts_all152.tsv"
    screen_path = OUT / "panel_counts_taxonomy_screen.tsv"
    with all_path.open("w") as all_stream, screen_path.open("w") as screen_stream:
        all_writer = csv.writer(all_stream, delimiter="\t", lineterminator="\n")
        screen_writer = csv.writer(screen_stream, delimiter="\t", lineterminator="\n")
        all_writer.writerow(header)
        screen_writer.writerow(header)
        print("MAG\t" + "\t".join(PANEL), flush=True)
        for mag, info in sorted(mag_info.items()):
            row = [
                mag,
                info["display_mag_id"],
                info["classification"],
                info["completeness"],
                info["contamination"],
            ]
            for ko in PANEL:
                row.extend([len(reported[mag, ko]), len(accepted[mag, ko])])
            all_writer.writerow(row)
            if info["taxonomy_screen"]:
                screen_writer.writerow(row)
                print(
                    info["display_mag_id"]
                    + "\t"
                    + "\t".join((str(len(accepted[mag, k])) for k in PANEL)),
                    flush=True,
                )
    fasta = GENES / "all_152.proteins.faa"
    found = set()
    with (OUT / "panel_candidate_proteins.faa").open("w") as stream:
        for record in SeqIO.parse(fasta, "fasta"):
            if record.id in selected_genes:
                if record.id in found:
                    raise ValueError(f"Duplicate protein: {record.id}")
                sequence = str(record.seq).removesuffix("*")
                stream.write(f">{record.id}\n{sequence}\n")
                found.add(record.id)
    if found != selected_genes:
        raise ValueError("Some panel proteins were not found in FASTA")
    with (OUT / "output_sha256.tsv").open("w") as stream:
        stream.write("filename\tsha256\n")
        for path in sorted(OUT.iterdir()):
            if path.is_file() and path.name != "output_sha256.tsv":
                stream.write(f"{path.name}\t{sha(path)}\n")
    print(f"OUTPUT_DIRECTORY={OUT}")


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
