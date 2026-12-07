#!/usr/bin/env python3
"""Extract existing amoA CDS and add them to the Alves 2018 alignment."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
from datetime import datetime, timezone
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile


def read_fasta(path):
    header, parts = (None, [])
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield (header, "".join(parts).upper())
                header, parts = (line[1:].strip(), [])
            elif line.strip():
                if header is None:
                    raise ValueError(f"Sequence before header: {path}")
                parts.append(line.strip())
    if header is not None:
        yield (header, "".join(parts).upper())


def rows(path, required):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing columns {missing}: {path}")
        return list(reader)


def checksum(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_fasta(path, records):
    with path.open("x") as handle:
        for name, sequence in records.items():
            handle.write(f">{name}\n{sequence}\n")


def main(revision, tag, log):
    threads = int(os.environ.get("THREADS", "8"))
    if threads < 1:
        raise ValueError("THREADS must be positive")
    mafft = shutil.which("mafft")
    if not mafft:
        raise RuntimeError(
            "Run this script through the morrow_functional conda environment"
        )
    base = revision / "results/fixed252_cgt70_conlt10"
    genes = base / configured_path("functional_genes_20261013T154353493912Z")
    refs = base / "aoa_reference_assessment"
    db = revision / "databases/alves_2018_amoA"
    evidence = (
        genes
        / configured_path("aoa_validation_20261015T144444879237Z")
        / "amoA_gene_evidence.tsv"
    )
    seed_hits = refs / "panel_search/amoA_seed_hits_with_genomes.tsv"
    targets = {}
    for row in rows(
        evidence,
        ["gene_id", "mag_id", "display_mag_id", "length_aa", "sequence_category"],
    ):
        gene = row["gene_id"]
        if gene in targets:
            raise ValueError(f"Duplicate candidate gene: {gene}")
        targets[gene] = {
            "kind": "study_MAG",
            "genome_id": row["mag_id"],
            "tree_tip": row["display_mag_id"],
            "length_aa": int(row["length_aa"]),
            "category": row["sequence_category"],
            "source_id": gene,
            "cds_path": genes / "all_152.cds.fna",
        }
    manifest = rows(refs / "reference_genome_manifest.tsv", ["accession", "tree_tip"])
    ref_tips = {row["accession"]: row["tree_tip"] for row in manifest}
    if len(ref_tips) != 6 or len(manifest) != 6:
        raise ValueError("Expected six distinct reference genomes")
    for row in rows(
        seed_hits, ["reference_id", "gene_id", "accession", "tree_tip", "length_aa"]
    ):
        if not row["reference_id"].startswith("AOA_"):
            continue
        accession = row["accession"]
        gene = row["gene_id"]
        prefix = accession + "__"
        if row["tree_tip"] != ref_tips.get(accession) or not gene.startswith(prefix):
            raise ValueError(f"Reference identifier mismatch: {gene}")
        item = {
            "kind": "reference",
            "genome_id": accession,
            "tree_tip": row["tree_tip"],
            "length_aa": int(row["length_aa"]),
            "category": "reference_seed_hit",
            "source_id": gene[len(prefix) :],
            "cds_path": refs / "gene_prediction" / accession / f"{accession}.cds.fna",
        }
        if gene in targets and targets[gene] != item:
            raise ValueError(f"Conflicting evidence: {gene}")
        targets[gene] = item
    recovered_refs = {
        value["genome_id"] for value in targets.values() if value["kind"] == "reference"
    }
    if recovered_refs != set(ref_tips):
        raise ValueError(
            "At least one reference has no candidate; inspect seed-hit evidence"
        )
    out = base / "aoa_lineage_assignment" / f"alignment_{tag}"
    out.mkdir(parents=True, exist_ok=False)
    print(f"OUTPUT_DIRECTORY={out}")
    inputs = {
        evidence,
        seed_hits,
        refs / "reference_genome_manifest.tsv",
        db / "reference_alignment.fna",
    }
    inputs.update((value["cds_path"] for value in targets.values()))
    with (out / "input_sha256.tsv").open("x") as handle:
        handle.write("sha256\tpath\n")
        for path in sorted(inputs):
            if not path.is_file():
                raise FileNotFoundError(path)
            handle.write(f"{checksum(path)}\t{path}\n")
    dna = {}
    for path in sorted({value["cds_path"] for value in targets.values()}):
        wanted = {
            value["source_id"]: gene
            for gene, value in targets.items()
            if value["cds_path"] == path
        }
        found = set()
        for header, sequence in read_fasta(path):
            source_id = header.split()[0]
            if source_id not in wanted:
                continue
            gene = wanted[source_id]
            if source_id in found:
                raise ValueError(f"Duplicate CDS record: {source_id}")
            found.add(source_id)
            if set(sequence) - set("ACGTRYSWKMBDHVN") or len(sequence) % 3:
                raise ValueError(f"Invalid coding sequence: {gene}")
            if sequence[-3:] in {"TAA", "TAG", "TGA"}:
                sequence = sequence[:-3]
            if any(
                (
                    sequence[i : i + 3] in {"TAA", "TAG", "TGA"}
                    for i in range(0, len(sequence), 3)
                )
            ):
                raise ValueError(f"Internal stop codon: {gene}")
            if len(sequence) // 3 != targets[gene]["length_aa"]:
                raise ValueError(f"CDS/protein length mismatch: {gene}")
            partial = re.search("partial=([01]{2})", header)
            targets[gene]["partial"] = partial.group(1) if partial else "unknown"
            dna[gene] = sequence
        if found != set(wanted):
            raise ValueError(f"Missing CDS in {path}: {sorted(set(wanted) - found)}")
    queries = {}
    query_info = {}
    for i, gene in enumerate(sorted(targets), 1):
        query = f"Q{i:05d}"
        queries[query] = dna[gene]
        query_info[query] = {"gene_id": gene, **targets[gene]}
    query_file = out / "amoA_queries.fna"
    write_fasta(query_file, queries)
    reference = dict(
        (
            (header.split()[0], sequence)
            for header, sequence in read_fasta(db / "reference_alignment.fna")
        )
    )
    if len(reference) != 1190 or {len(s) for s in reference.values()} != {594}:
        raise ValueError("Unexpected reference alignment")
    tmp_root = revision / "tmp"
    tmp_root.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="amoA_lineage_", dir=tmp_root) as tmp:
        env = os.environ.copy()
        env.update({"TMPDIR": tmp, "TMP": tmp, "TEMP": tmp})
        cmd = [
            mafft,
            "--nuc",
            "--auto",
            "--thread",
            str(threads),
            "--addfragments",
            str(query_file),
            "--keeplength",
            "--mapout",
            str(db / "reference_alignment.fna"),
        ]
        with (out / "combined.aligned.fna").open("x") as stdout, (
            out / "mafft.log"
        ).open("x") as stderr:
            result = subprocess.run(cmd, stdout=stdout, stderr=stderr, env=env)
        if result.returncode:
            raise RuntimeError(f"MAFFT failed; inspect {out / 'mafft.log'}")
    aligned = {}
    for header, sequence in read_fasta(out / "combined.aligned.fna"):
        name = header.split()[0]
        if name in aligned:
            raise ValueError(f"Duplicate alignment ID: {name}")
        aligned[name] = sequence
    if set(aligned) != set(reference) | set(queries):
        raise ValueError("Alignment identifiers changed")
    if {len(s) for s in aligned.values()} != {594}:
        raise ValueError("Alignment columns changed")
    if any((aligned[name] != sequence for name, sequence in reference.items())):
        raise ValueError("Published reference alignment was altered")
    write_fasta(
        out / "queries.aligned.fna", {query: aligned[query] for query in queries}
    )
    fields = [
        "query_id",
        "gene_id",
        "kind",
        "genome_id",
        "tree_tip",
        "category",
        "partial",
        "length_aa",
        "cds_nt_without_stop",
        "aligned_acgt_sites",
        "reference_coverage_percent",
    ]
    with (out / "query_alignment_qc.tsv").open("x", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        for query, item in query_info.items():
            sites = sum((character in "ACGT" for character in aligned[query]))
            writer.writerow(
                {
                    **item,
                    "query_id": query,
                    "cds_nt_without_stop": len(queries[query]),
                    "aligned_acgt_sites": sites,
                    "reference_coverage_percent": f"{100 * sites / 594:.2f}",
                }
            )


if __name__ == "__main__":
    revision = workdir()
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    rc = 0
    try:
        main(revision, tag, None)
    except Exception:
        rc = 1
        raise
    sys.exit(rc)
