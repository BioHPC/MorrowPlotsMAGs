#!/usr/bin/env python3
"""Predict genes for the six downloaded reference assemblies."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
from pathlib import Path
import csv
import hashlib
import re
import shutil
import subprocess

REV = workdir()
ROOT = REV / "results/fixed252_cgt70_conlt10/aoa_reference_assessment"
MANIFEST = ROOT / "reference_genome_manifest.tsv"
OUT = ROOT / "gene_prediction"
EXPECTED = {
    "GCA_021324715.1",
    "GCA_025449515.1",
    "GCA_025924135.1",
    "GCA_035643635.1",
    "GCA_036522495.1",
    "GCA_041156085.1",
}


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def records(path):
    header = None
    sequence = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield (header, "".join(sequence))
                header = line[1:]
                sequence = []
            else:
                if header is None:
                    raise ValueError(f"Sequence before header: {path}")
                sequence.append(line)
    if header is not None:
        yield (header, "".join(sequence))


def write_table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    print("STATUS=STARTED", flush=True)
    executable = shutil.which("prodigal")
    if not executable:
        raise RuntimeError("Run this script in morrow_functional")
    with MANIFEST.open() as handle:
        references = list(csv.DictReader(handle, delimiter="\t"))
    if len(references) != 6 or {row["accession"] for row in references} != EXPECTED:
        raise ValueError("Expected the six exact reference assemblies")
    for row in references:
        path = Path(row["genome_fasta"])
        if sha(path) != row["genome_sha256"]:
            raise ValueError(f"Genome checksum mismatch: {path}")
    if OUT.exists():
        raise FileExistsError(
            f"Output already exists; preserve it before rerunning: {OUT}"
        )
    OUT.mkdir(parents=True)
    version = subprocess.run(
        [executable, "-v"], capture_output=True, text=True, check=True
    )
    (OUT / "prodigal_version.txt").write_text(version.stdout + version.stderr)
    (OUT / "input_manifest_sha256.txt").write_text(sha(MANIFEST) + "\n")
    gene_rows = []
    summary = []
    all_ids = set()
    combined_path = OUT / "all_6_references.proteins.faa"
    with combined_path.open("w") as combined:
        for row in references:
            accession = row["accession"]
            directory = OUT / accession
            directory.mkdir()
            protein = directory / f"{accession}.proteins.faa"
            cds = directory / f"{accession}.cds.fna"
            gff = directory / f"{accession}.gff"
            command = [
                executable,
                "-i",
                row["genome_fasta"],
                "-p",
                "single",
                "-g",
                "11",
                "-f",
                "gff",
                "-a",
                str(protein),
                "-d",
                str(cds),
                "-o",
                str(gff),
            ]
            print(f"REFERENCE_BEGIN={accession}", flush=True)
            print("COMMAND=" + " ".join(command), flush=True)
            (directory / "command.txt").write_text(" ".join(command) + "\n")
            with (directory / "prodigal.log").open("w") as handle:
                subprocess.run(command, stdout=handle, stderr=handle, check=True)
            count = 0
            partial_count = 0
            protein_ids = set()
            for header, sequence in records(protein):
                original_id = header.split()[0]
                if original_id in protein_ids:
                    raise ValueError(f"Duplicate protein: {original_id}")
                protein_ids.add(original_id)
                match = re.search("\\bpartial=([01]{2})\\b", header)
                if match is None:
                    raise ValueError(f"Missing partial flag: {header}")
                partial = match.group(1)
                search_sequence = sequence.removesuffix("*")
                if not search_sequence or "*" in search_sequence:
                    raise ValueError(
                        f"Empty protein or internal stop: {accession}:{original_id}"
                    )
                gene_id = f"{accession}__{original_id}"
                if gene_id in all_ids:
                    raise ValueError(f"Duplicate combined ID: {gene_id}")
                all_ids.add(gene_id)
                combined.write(f">{gene_id} partial={partial}\n{search_sequence}\n")
                gene_rows.append(
                    {
                        "gene_id": gene_id,
                        "accession": accession,
                        "tree_tip": row["tree_tip"],
                        "original_prodigal_id": original_id,
                        "length_aa": len(search_sequence),
                        "partial": partial,
                        "translation_table": 11,
                    }
                )
                count += 1
                partial_count += partial != "00"
            cds_ids = [header.split()[0] for header, _ in records(cds)]
            if count == 0 or len(cds_ids) != count or set(cds_ids) != protein_ids:
                raise ValueError(f"Protein/CDS ID mismatch: {accession}")
            if not gff.is_file() or gff.stat().st_size == 0:
                raise ValueError(f"Missing GFF: {accession}")
            summary.append(
                {
                    "accession": accession,
                    "tree_tip": row["tree_tip"],
                    "genes": count,
                    "partial_predictions": partial_count,
                    "translation_table": 11,
                    "mode": "single",
                    "protein_fasta": str(protein),
                    "cds_fasta": str(cds),
                    "gff": str(gff),
                }
            )
            print(
                f"REFERENCE_END={accession} GENES={count} PARTIAL_PREDICTIONS={partial_count} STATUS=SUCCESS",
                flush=True,
            )
    write_table(OUT / "reference_gene_to_genome.tsv", list(gene_rows[0]), gene_rows)
    write_table(OUT / "reference_gene_summary.tsv", list(summary[0]), summary)
    files = sorted((path for path in OUT.rglob("*") if path.is_file()))
    write_table(
        OUT / "output_sha256.tsv",
        ["path", "sha256"],
        [{"path": str(path.relative_to(OUT)), "sha256": sha(path)} for path in files],
    )
    print(f"REFERENCES_COMPLETED={len(summary)}")
    print(f"TOTAL_GENES={len(gene_rows)}")
    print(f"PROTEIN_FASTA={combined_path}")
    print(f"OUTPUT_DIRECTORY={OUT}")
    print("STATUS=SUCCESS", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        print("STATUS=FAILED", flush=True)
        raise
