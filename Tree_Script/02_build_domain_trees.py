#!/usr/bin/env python3
"""Build bacterial and archaeal trees from the completed all-252 GTDB-Tk run."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

REV = workdir()
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = REV / "results/fixed252_cgt70_conlt10" / f"itol_all252_{TAG}"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    return digest.hexdigest()


def table(path, key):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    result = {row[key]: row for row in rows}
    if len(result) != len(rows):
        raise ValueError(f"Duplicate identifiers: {path}")
    return result


def read_msa(path):
    reader = gzip.open if path.suffix == ".gz" else open
    result = {}
    identifier = None
    with reader(path, "rt") as stream:
        for line in stream:
            if line.startswith(">"):
                identifier = line[1:].split()[0]
                if identifier in result:
                    raise ValueError(f"Duplicate alignment identifier: {identifier}")
                result[identifier] = []
            elif line.strip():
                if identifier is None:
                    raise ValueError(f"Invalid FASTA: {path}")
                result[identifier].append(line.strip())
    result = {identifier: "".join(sequence) for identifier, sequence in result.items()}
    lengths = {len(sequence) for sequence in result.values()}
    if not result or len(lengths) != 1 or 0 in lengths:
        raise ValueError(f"Empty or unequal-length alignment: {path}")
    return result


def command(arguments, environment):
    with subprocess.Popen(
        arguments,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        env=environment,
    ) as process:
        returncode = process.wait()
    if returncode:
        raise RuntimeError(f"Command failed with exit status {returncode}")


def main():
    executable = shutil.which("gtdbtk")
    if not executable:
        raise RuntimeError("Activate the gtdbtk conda environment first")
    threads = int(os.environ.get("THREADS", "8"))
    if threads < 1:
        raise ValueError("THREADS must be positive")
    selected = None
    for path in sorted((REV / "logs").glob("43_run_gtdbtk_all252_*.log"), reverse=True):
        lines = path.read_text(errors="replace").splitlines()
        directories = [
            line.split("=", 1)[1]
            for line in lines
            if line.startswith("RESULT_DIRECTORY=")
        ]
        if (
            directories
            and "STATUS=SUCCESS" in lines
            and ("FINAL_EXIT_STATUS=0" in lines)
        ):
            selected = (path, Path(directories[-1]), lines)
            break
    if selected is None:
        raise RuntimeError("No successfully completed all-252 GTDB-Tk run found")
    source_log, run, lines = selected
    checkm = REV / configured_path("results/checkm_fixed252_20260928T212446Z")
    manifest = table(checkm / "bin_manifest.tsv", "bin_id")
    qa = table(checkm / "qa_summary.tsv", "Bin Id")
    batch = run / "input_genomes.tsv"
    with batch.open() as stream:
        identifiers = [row[1] for row in csv.reader(stream, delimiter="\t")]
    if (
        len(identifiers) != 252
        or len(set(identifiers)) != 252
        or set(identifiers) != set(manifest)
        or (set(identifiers) != set(qa))
    ):
        raise ValueError(
            "GTDB inputs, CheckM, and manifest must contain the same 252 bins"
        )
    environment = os.environ.copy()
    databases = [
        line.split("=", 1)[1] for line in lines if line.startswith("GTDBTK_DATA_PATH=")
    ]
    if databases:
        environment["GTDBTK_DATA_PATH"] = databases[-1]
    database = environment.get("GTDBTK_DATA_PATH")
    if not database or not Path(database).is_dir():
        raise ValueError("GTDBTK_DATA_PATH from the classification run is unavailable")
    OUT.mkdir(parents=True, exist_ok=False)
    temporary = REV / "tmp" / f"itol_all252_{TAG}"
    temporary.mkdir(parents=True, exist_ok=False)
    environment.update(TMPDIR=str(temporary), TMP=str(temporary), TEMP=str(temporary))
    command([executable, "--version"], environment)
    taxonomy = {}
    alignments = {}
    assigned = {}
    for domain in ("bac120", "ar53"):
        summary = run / "classify" / f"gtdbtk.{domain}.summary.tsv"
        if summary.is_file():
            for identifier, row in table(summary, "user_genome").items():
                if identifier not in manifest or identifier in taxonomy:
                    raise ValueError(f"Unexpected or duplicate GTDB ID: {identifier}")
                taxonomy[identifier] = row["classification"]
        source = run / "align" / f"gtdbtk.{domain}.user_msa.fasta.gz"
        if not source.is_file():
            source = source.with_suffix("")
        if not source.is_file():
            continue
        sequences = read_msa(source)
        for identifier in sequences:
            if identifier not in manifest or identifier in assigned:
                raise ValueError(f"Unexpected or duplicate alignment ID: {identifier}")
            assigned[identifier] = domain
        destination = OUT / f"all252_{domain}.msa.fasta"
        with destination.open("w") as stream:
            for identifier, sequence in sequences.items():
                stream.write(f">{identifier}\n{sequence}\n")
        alignments[domain] = (destination, len(sequences))
    if not assigned:
        raise ValueError("No bins found in user marker alignments")
    with (OUT / "tree_membership.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "mag_id",
                "source_group",
                "completeness",
                "contamination",
                "classification",
                "marker_set",
                "tree_status",
            ]
        )
        for identifier in sorted(manifest):
            writer.writerow(
                [
                    identifier,
                    manifest[identifier]["group"],
                    qa[identifier]["Completeness"],
                    qa[identifier]["Contamination"],
                    taxonomy.get(identifier, ""),
                    assigned.get(identifier, ""),
                    (
                        "IN_ALIGNMENT"
                        if identifier in assigned
                        else "ABSENT_FROM_USER_MSA"
                    ),
                ]
            )
    for domain, (alignment, number) in alignments.items():
        if number < 3:
            raise ValueError(
                f"{domain}: only {number} aligned bins; inspect before tree inference"
            )
        prefix = f"all252_{domain}"
        directory = OUT / domain
        command(
            [
                executable,
                "infer",
                "--msa_file",
                str(alignment),
                "--out_dir",
                str(directory),
                "--prefix",
                prefix,
                "--prot_model",
                "LG",
                "--gamma",
                "--cpus",
                str(threads),
                "--tmpdir",
                str(temporary),
            ],
            environment,
        )
        tree = directory / f"{prefix}.unrooted.tree"
        if not tree.is_file() or not tree.stat().st_size:
            raise ValueError(f"Missing tree: {tree}")
    with (OUT / "output_checksums.tsv").open("w") as stream:
        stream.write("sha256\tfile\n")
        for path in sorted(OUT.rglob("*")):
            if path.is_file() and path.name != "output_checksums.tsv":
                stream.write(f"{sha(path)}\t{path.relative_to(OUT)}\n")
    print(f"OUTPUT_DIRECTORY={OUT}")


if __name__ == "__main__":
    status = 1
    main()
    status = 0
    sys.exit(status)
