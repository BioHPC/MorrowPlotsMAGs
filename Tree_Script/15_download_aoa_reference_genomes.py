#!/usr/bin/env python3
"""Download and validate the six exact GTDB reference assemblies."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
from datetime import datetime, timezone
import csv
import hashlib
import json
import platform
import shutil
import subprocess
import urllib.request
import zipfile

REV = workdir()
BASE = REV / "results/fixed252_cgt70_conlt10"
TIP_MANIFEST = BASE / "itol_aoa36_gene_panel/tree_tip_manifest.tsv"
OUT = BASE / "aoa_reference_assessment"
TOOLS = REV / "tools/ncbi_datasets"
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


def fasta_stats(path):
    ids = set()
    total = 0
    length = None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if length == 0:
                    raise ValueError(f"Empty sequence: {path}")
                identifier = line[1:].split()[0]
                if identifier in ids:
                    raise ValueError(f"Duplicate contig: {identifier}")
                ids.add(identifier)
                length = 0
            else:
                if length is None:
                    raise ValueError(f"Sequence before FASTA header: {path}")
                if set(line.upper()) - set("ACGTRYSWKMBDHVN"):
                    raise ValueError(f"Unexpected nucleotide characters: {path}")
                length += len(line)
                total += len(line)
    if not ids or not total or length == 0:
        raise ValueError(f"Empty or invalid FASTA: {path}")
    return (len(ids), total)


def main():
    print("STATUS=STARTED", flush=True)
    if not TIP_MANIFEST.is_file():
        raise FileNotFoundError(TIP_MANIFEST)
    with TIP_MANIFEST.open() as handle:
        references = [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["type"] == "GTDB_reference"
        ]
    accessions = {row["source_id"] for row in references}
    if accessions != EXPECTED or len(references) != 6:
        raise ValueError(f"Unexpected reference selection: {accessions}")
    OUT.mkdir(parents=True, exist_ok=True)
    for name in ("packages", "genomes", "metadata"):
        (OUT / name).mkdir(exist_ok=True)
    executable = TOOLS / "datasets"
    if not executable.is_file():
        if platform.system() != "Linux" or platform.machine() not in (
            "x86_64",
            "amd64",
        ):
            raise RuntimeError("This download URL requires Linux AMD64")
        TOOLS.mkdir(parents=True, exist_ok=True)
        url = "https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets"
        temporary = TOOLS / "datasets.part"
        print(f"TOOL_DOWNLOAD={url}", flush=True)
        with urllib.request.urlopen(url, timeout=120) as response:
            with temporary.open("wb") as handle:
                shutil.copyfileobj(response, handle)
        temporary.chmod(488)
        temporary.replace(executable)
    version = subprocess.check_output([str(executable), "--version"], text=True).strip()
    print(f"DATASETS_VERSION={version}", flush=True)
    (OUT / "metadata/datasets_version.txt").write_text(version + "\n")
    (OUT / "metadata/datasets_sha256.txt").write_text(sha(executable) + "\n")
    manifest = []
    for reference in sorted(references, key=lambda row: row["source_id"]):
        accession = reference["source_id"]
        archive = OUT / "packages" / f"{accession}.zip"
        print(f"REFERENCE_BEGIN={accession}", flush=True)
        if not archive.is_file():
            temporary = archive.with_suffix(".zip.part")
            if temporary.exists():
                temporary.unlink()
            command = [
                str(executable),
                "download",
                "genome",
                "accession",
                accession,
                "--include",
                "genome",
                "--filename",
                str(temporary),
                "--no-progressbar",
            ]
            print("COMMAND=" + " ".join(command), flush=True)
            subprocess.run(command, check=True)
            with zipfile.ZipFile(temporary) as package:
                bad = package.testzip()
                if bad is not None:
                    raise ValueError(f"Corrupt ZIP member: {bad}")
            temporary.replace(archive)
        else:
            print(f"REUSE_PACKAGE={archive}", flush=True)
        with zipfile.ZipFile(archive) as package:
            bad = package.testzip()
            if bad is not None:
                raise ValueError(f"Corrupt ZIP member: {bad}")
            report_name = "ncbi_dataset/data/assembly_data_report.jsonl"
            report_text = package.read(report_name).decode()
            reports = [
                json.loads(line) for line in report_text.splitlines() if line.strip()
            ]
            if len(reports) != 1 or reports[0].get("accession") != accession:
                found = [r.get("accession") for r in reports]
                raise ValueError(
                    f"Assembly version mismatch: wanted {accession}, got {found}"
                )
            report = reports[0]
            (OUT / "metadata" / f"{accession}.assembly_report.jsonl").write_text(
                report_text
            )
            prefix = f"ncbi_dataset/data/{accession}/"
            genome_members = [
                name
                for name in package.namelist()
                if name.startswith(prefix) and name.endswith("_genomic.fna")
            ]
            if len(genome_members) != 1:
                raise ValueError(
                    f"Expected one genomic FASTA for {accession}: {genome_members}"
                )
            genome = OUT / "genomes" / f"{accession}.fna"
            temporary = genome.with_suffix(".fna.part")
            with package.open(genome_members[0]) as source:
                with temporary.open("wb") as destination:
                    shutil.copyfileobj(source, destination)
            contigs, bp = fasta_stats(temporary)
            if genome.exists():
                if sha(genome) != sha(temporary):
                    raise ValueError(f"Existing genome differs: {genome}")
                temporary.unlink()
            else:
                temporary.replace(genome)
        organism = report.get("organism", {}).get("organismName", "")
        assembly_info = report.get("assemblyInfo", {})
        manifest.append(
            {
                "accession": accession,
                "tree_tip": reference["tree_tip"],
                "organism": organism,
                "assembly_level": assembly_info.get("assemblyLevel", ""),
                "assembly_status": assembly_info.get("assemblyStatus", ""),
                "contigs": contigs,
                "total_bp": bp,
                "genome_fasta": str(genome),
                "genome_sha256": sha(genome),
                "package_sha256": sha(archive),
            }
        )
        print(
            f"REFERENCE_END={accession} CONTIGS={contigs} BP={bp} ORGANISM={organism} STATUS=SUCCESS",
            flush=True,
        )
    manifest_path = OUT / "reference_genome_manifest.tsv"
    temporary = manifest_path.with_suffix(".tsv.part")
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)
    temporary.replace(manifest_path)
    (OUT / "metadata/download_completed_utc.txt").write_text(
        datetime.now(timezone.utc).isoformat() + "\n"
    )
    print(f"REFERENCES_VALIDATED={len(manifest)}")
    print(f"MANIFEST={manifest_path}")
    print(f"GENOME_DIRECTORY={OUT / 'genomes'}")
    print(f"OUTPUT_DIRECTORY={OUT}")
    print("STATUS=SUCCESS", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        print("STATUS=FAILED", flush=True)
        raise
