#!/usr/bin/env python3
"""Prepare Alves et al. (2018) amoA references and locate existing query inputs.

Reference: https://doi.org/10.1038/s41467-018-03861-1
Source: Supplementary Data 3.
This preparation step does not assign lineages.
"""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import io
from pathlib import Path
import re
import sys
import urllib.request
import zipfile

ARCHIVE_SHA = "c84fec6a024b123d9e7303a6be506463cd9eab2adb3a009f4ee4fe3ba18dd173"
SUFFIX = "/esm/art%3A10.1038%2Fs41467-018-03861-1/MediaObjects/41467_2018_3861_MOESM6_ESM.zip"
URLS = [
    "https://static-content.springer.com" + SUFFIX,
    "https://media.springernature.com/original/springer-static" + SUFFIX,
]
MEMBERS = {
    "reference_alignment.fna": "AamoA.db_an96.roguesout_epa/AamoA.db_an96.aln.roguesout.fasta",
    "reference_tree.newick": "AamoA.db_an96.roguesout_epa/AamoA.db_tree.all.branches.newick",
    "published_taxonomy_qiime.tsv": "AamoA.db_nr_qiime.mothur/AamoA.db_nr.aln_taxonomy_qiime.txt",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fasta(text):
    records = {}
    name = None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError(f"Duplicate FASTA ID: {name}")
            records[name] = ""
        elif line.strip():
            if name is None:
                raise ValueError("Sequence before FASTA header")
            records[name] += line.strip().upper()
    return records


def write_verified(path, data):
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"Existing file differs; preserved: {path}")
    else:
        with path.open("xb") as handle:
            handle.write(data)


def main(revision, log):
    db = revision / "databases/alves_2018_amoA"
    db.mkdir(parents=True, exist_ok=True)
    archive = db / "Alves2018_SupplementaryData3.zip"
    if archive.exists():
        data = archive.read_bytes()
    else:
        data = None
        for url in URLS:
            try:
                request = urllib.request.Request(
                    url, headers={"User-Agent": "Mozilla/5.0"}
                )
                with urllib.request.urlopen(request, timeout=60) as response:
                    trial = response.read()
                if sha(trial) != ARCHIVE_SHA:
                    raise ValueError(
                        "Archive checksum differs from the inspected publication download"
                    )
                data = trial
                break
            except Exception:
                pass
        if data is None:
            raise RuntimeError("Both publication download URLs failed")
        write_verified(archive, data)
    if sha(data) != ARCHIVE_SHA:
        raise ValueError("Archive checksum mismatch; existing archive was not changed")
    with zipfile.ZipFile(io.BytesIO(data)) as package:
        bad = package.testzip()
        if bad:
            raise ValueError(f"Corrupt archive member: {bad}")
        for name, member in MEMBERS.items():
            content = package.read(member)
            write_verified(db / name, content)
    records = fasta((db / "reference_alignment.fna").read_text())
    if len(records) != 1190 or {len(sequence) for sequence in records.values()} != {
        594
    }:
        raise ValueError("Unexpected published alignment dimensions")
    allowed = set("ACGTRYSWKMBDHVN-?")
    if any((set(sequence) - allowed for sequence in records.values())):
        raise ValueError("Unexpected nucleotide characters")
    tree = (db / "reference_tree.newick").read_text()
    tips = re.findall("(?<=[(,])([^():,;\\s]+):", tree)
    if len(tips) != len(set(tips)) or set(tips) != set(records):
        raise ValueError("Reference tree tips and alignment IDs do not match")
    counts = Counter()
    rows = ["reference_id\tpublished_label\tbroad_lineage"]
    for name in records:
        label = name.split("_OTU", 1)[0]
        match = re.match(
            "^(NC|NP|NS|NT)-(Alpha|Beta|Gamma|Delta|Epsilon|Zeta|Eta|Theta)(?:-|$)",
            label,
        )
        lineage = "-".join(match.groups()) if match else "Unresolved_" + label[:2]
        counts[lineage] += 1
        rows.append(f"{name}\t{label}\t{lineage}")
    write_verified(db / "reference_lineages.tsv", ("\n".join(rows) + "\n").encode())
    base = revision / "results/fixed252_cgt70_conlt10"
    genes = base / configured_path("functional_genes_20261013T154353493912Z")
    references = base / "aoa_reference_assessment"
    if not genes.is_dir() or not references.is_dir():
        raise FileNotFoundError(f"Expected analysis directories missing under {base}")
    exact_names = {
        "amoA_gene_evidence.tsv",
        "gene_to_mag.tsv",
        "reference_genome_manifest.tsv",
        "amoA_seed_hits_with_genomes.tsv",
        "reference_hits_with_taxonomy.tsv",
        "amoA_long_candidates.faa",
        "reference_hit_proteins.faa",
    }
    count = 0
    for root in (genes, references):
        paths = sorted(
            (
                path
                for path in root.rglob("*")
                if path.is_file()
                and (
                    path.name in exact_names
                    or "cds" in path.name.lower()
                    or path.suffix.lower() == ".ffn"
                )
            )
        )
        for path in paths:
            if path.suffix.lower() not in {
                ".tsv",
                ".faa",
                ".fna",
                ".fa",
                ".fasta",
                ".ffn",
            }:
                continue
            count += 1
            with path.open(errors="replace") as handle:
                if path.suffix.lower() == ".tsv":
                    for _ in range(2):
                        line = handle.readline().rstrip()
                else:
                    found = 0
                    for line in handle:
                        if line.startswith(">"):
                            found += 1
                            if found == 2:
                                break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--revision", type=Path, default=workdir())
    args = parser.parse_args()
    revision = args.revision.resolve()
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    logpath = revision / "logs" / f"prepare_aoa_lineage_references_{tag}.log"
    with logpath.open("x") as handle:
        rc = 0
        try:
            main(revision, None)
        except Exception:
            rc = 1
            raise
    sys.exit(rc)
