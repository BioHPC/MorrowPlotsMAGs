#!/usr/bin/env python3
"""Search six reference proteomes with the existing targeted gene panel."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
from collections import Counter
import csv
import hashlib
import os
import shutil
import subprocess

REV = workdir()
BASE = REV / "results/fixed252_cgt70_conlt10"
ROOT = BASE / "aoa_reference_assessment"
GENES = BASE / configured_path("functional_genes_20261013T154353493912Z")
PROTEINS = ROOT / "gene_prediction/all_6_references.proteins.faa"
GENE_MAP = ROOT / "gene_prediction/reference_gene_to_genome.tsv"
KOFAM = REV / configured_path("databases/kofam_20261013T002100745040839Z")
AMOA_REFS = GENES / configured_path(
    "amo_reference_search_20261015T142552351125Z/references/amo_pmo_seed_references.faa"
)
BC_REFS = GENES / configured_path(
    "aoa_heatmap_inputs_20261030T231554505451Z/gene_evidence_20261030T232212499756Z/reference_check_20261030T233853489895Z/BC_reference_proteins.faa"
)
OUT = ROOT / "panel_search"
KOS = ["K28504", "K10944", "K10945", "K10946", "K03320", "K01915", "K04751", "K04752"]


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run(command, name):
    print("COMMAND=" + " ".join(map(str, command)), flush=True)
    (OUT / f"{name}.command.txt").write_text(" ".join(map(str, command)) + "\n")
    with (OUT / f"{name}.log").open("w") as handle:
        subprocess.run(
            list(map(str, command)), stdout=handle, stderr=handle, check=True
        )


def main():
    print("STATUS=STARTED", flush=True)
    threads = int(os.environ.get("THREADS", "8"))
    if threads < 1:
        raise ValueError("THREADS must be positive")
    tools = {}
    for name in ("exec_annotation", "hmmsearch", "parallel", "makeblastdb", "blastp"):
        tools[name] = shutil.which(name)
        if not tools[name]:
            raise RuntimeError(f"Missing executable: {name}")
    profiles = [KOFAM / "profiles" / f"{ko}.hmm" for ko in KOS]
    inputs = [PROTEINS, GENE_MAP, AMOA_REFS, BC_REFS, KOFAM / "ko_list", *profiles]
    for path in inputs:
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(path)
    with GENE_MAP.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    gene_map = {row["gene_id"]: row for row in rows}
    if len(gene_map) != len(rows):
        raise ValueError("Duplicate gene IDs in reference gene map")
    if len({row["accession"] for row in rows}) != 6:
        raise ValueError("Expected six reference genomes")
    fasta_ids = []
    with PROTEINS.open() as handle:
        for line in handle:
            if line.startswith(">"):
                fasta_ids.append(line[1:].split()[0])
    if len(fasta_ids) != len(set(fasta_ids)):
        raise ValueError("Duplicate protein FASTA IDs")
    if set(fasta_ids) != set(gene_map):
        raise ValueError("Protein FASTA and gene map disagree")
    if OUT.exists():
        raise FileExistsError(
            f"Output already exists; preserve it before rerunning: {OUT}"
        )
    OUT.mkdir(parents=True)
    (OUT / "blastdb").mkdir()
    profile_list = OUT / "panel.hal"
    profile_list.write_text("\n".join((str(path) for path in profiles)) + "\n")
    config = OUT / "kofam_config.yml"
    config.write_text(
        f"hmmsearch: {tools['hmmsearch']}\nparallel: {tools['parallel']}\n"
    )
    with (OUT / "input_sha256.tsv").open("w") as handle:
        handle.write("path\tsha256\n")
        for path in inputs:
            handle.write(f"{path}\t{sha(path)}\n")
    print(f"INPUT_PROTEINS={len(gene_map)}", flush=True)
    print("KOFAM_EXECUTION_BEGIN", flush=True)
    result = OUT / "reference_panel.kofam.detail.tsv"
    run(
        [
            tools["exec_annotation"],
            "-c",
            config,
            "-p",
            profile_list,
            "-k",
            KOFAM / "ko_list",
            "--cpu",
            threads,
            "--tmp-dir",
            OUT / "kofam_tmp",
            "-f",
            "detail-tsv",
            "-o",
            result,
            PROTEINS,
        ],
        "kofam",
    )
    print("KOFAM_EXECUTION_END", flush=True)
    if not result.is_file():
        raise FileNotFoundError(result)
    accepted = Counter()
    with result.open() as handle:
        for line in handle:
            if line.lstrip().startswith("*"):
                fields = line.split()
                if len(fields) < 3:
                    raise ValueError(f"Malformed accepted hit: {line}")
                gene, ko = fields[1:3]
                if gene not in gene_map or ko not in KOS:
                    raise ValueError(f"Unexpected accepted hit: {line}")
                accepted[ko] += 1
    db = OUT / "blastdb/reference_proteins"
    run(
        [tools["makeblastdb"], "-in", PROTEINS, "-dbtype", "prot", "-out", db],
        "makeblastdb",
    )
    outfmt = "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"
    for name, queries in (("amoA_seed", AMOA_REFS), ("BC_reference", BC_REFS)):
        raw = OUT / f"{name}_vs_six_genomes.blastp.tsv"
        run(
            [
                tools["blastp"],
                "-query",
                queries,
                "-db",
                db,
                "-out",
                raw,
                "-outfmt",
                outfmt,
                "-evalue",
                "1e-5",
                "-seg",
                "yes",
                "-max_hsps",
                "1",
                "-max_target_seqs",
                len(gene_map),
                "-num_threads",
                threads,
            ],
            name,
        )
        annotated = OUT / f"{name}_hits_with_genomes.tsv"
        hit_genes = set()
        with raw.open() as source, annotated.open("w", newline="") as target:
            writer = csv.writer(target, delimiter="\t")
            writer.writerow(
                [
                    "reference_id",
                    "gene_id",
                    "accession",
                    "tree_tip",
                    "partial",
                    "length_aa",
                    "identity_percent",
                    "alignment_length",
                    "reference_span_percent",
                    "candidate_span_percent",
                    "evalue",
                    "bitscore",
                ]
            )
            for line in source:
                values = line.rstrip("\n").split("\t")
                if len(values) != 12:
                    raise ValueError(f"Malformed BLAST row: {line}")
                ref, gene = values[:2]
                if gene not in gene_map:
                    raise ValueError(f"Unknown hit protein: {gene}")
                metadata = gene_map[gene]
                reference_span = (
                    100 * (int(values[7]) - int(values[6]) + 1) / int(values[4])
                )
                candidate_span = (
                    100 * (int(values[9]) - int(values[8]) + 1) / int(values[5])
                )
                writer.writerow(
                    [
                        ref,
                        gene,
                        metadata["accession"],
                        metadata["tree_tip"],
                        metadata["partial"],
                        metadata["length_aa"],
                        values[2],
                        values[3],
                        round(reference_span, 2),
                        round(candidate_span, 2),
                        values[10],
                        values[11],
                    ]
                )
                hit_genes.add(gene)
        print(f"SEARCH={name} UNIQUE_PROTEINS_WITH_HITS={len(hit_genes)}", flush=True)
    for ko in KOS:
        print(f"KO={ko} ACCEPTED_HIT_ROWS={accepted[ko]}")
    files = sorted((path for path in OUT.iterdir() if path.is_file()))
    with (OUT / "output_sha256.tsv").open("w") as handle:
        handle.write("path\tsha256\n")
        for path in files:
            handle.write(f"{path.name}\t{sha(path)}\n")
    print(f"OUTPUT_DIRECTORY={OUT}")
    print("STATUS=SUCCESS", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        print("STATUS=FAILED", flush=True)
        raise
