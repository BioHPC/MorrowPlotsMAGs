#!/usr/bin/env python3
"""Compare existing B/C candidates with KEGG reference proteins."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
from datetime import datetime, timezone
import csv
import hashlib
import os
import shutil
import subprocess
import time
import urllib.request

REV = workdir()
GENES = REV / configured_path(
    "results/fixed252_cgt70_conlt10/functional_genes_20261013T154353493912Z"
)
SOURCE = GENES / configured_path(
    "aoa_heatmap_inputs_20261030T231554505451Z/gene_evidence_20261030T232212499756Z"
)
ORGANISMS = {
    "nmr": ("AOA", "Nitrosopumilus maritimus"),
    "nga": ("AOA", "Candidatus Nitrososphaera gargensis"),
    "nvn": ("AOA", "Nitrososphaera viennensis"),
    "mca": ("methane_oxidizer", "Methylococcus capsulatus"),
}
TARGETS = {
    "B": ("K10945", SOURCE / "amoB_candidates.faa"),
    "C": ("K10946", SOURCE / "amoC_candidates.faa"),
}
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = SOURCE / f"reference_check_{TAG}"


def fasta(path):
    records = {}
    name = None
    parts = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(parts)
            name = line[1:].split()[0]
            if name in records:
                raise ValueError(f"Duplicate FASTA ID: {name}")
            parts = []
        elif line.strip():
            if name is None:
                raise ValueError(f"Sequence before header: {path}")
            parts.append(line.strip())
    if name is not None:
        records[name] = "".join(parts)
    if not records or any((not s for s in records.values())):
        raise ValueError(f"Empty FASTA or sequence: {path}")
    return records


def fetch(endpoint, destination):
    url = "https://rest.kegg.jp/" + endpoint
    for attempt in range(3):
        try:
            time.sleep(0.4)
            request = urllib.request.Request(
                url, headers={"User-Agent": "AOA-reference-check/1.0"}
            )
            with urllib.request.urlopen(request, timeout=90) as response:
                text = response.read().decode()
            if not text.strip():
                raise ValueError(f"Empty response: {url}")
            destination.write_text(text)
            return text
        except Exception:
            if attempt == 2:
                raise
            time.sleep(3)
    raise RuntimeError(url)


def table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    print("STATUS=STARTED", flush=True)
    blast = shutil.which("blastp")
    if not blast:
        raise RuntimeError("blastp not found; run in morrow_functional")
    candidates = {part: fasta(path) for part, (_, path) in TARGETS.items()}
    OUT.mkdir(parents=True, exist_ok=False)
    downloads = OUT / "reference_records"
    downloads.mkdir()
    with (OUT / "blast_version.txt").open("w") as handle:
        subprocess.run([blast, "-version"], stdout=handle, check=True)
    references = {}
    sequences = {}
    for organism, (kind, organism_name) in ORGANISMS.items():
        links = fetch(
            f"link/ko/{organism}", downloads / f"{organism}.gene_KO_links.tsv"
        )
        pairs = [line.split("\t") for line in links.splitlines()]
        for part, (ko, _) in TARGETS.items():
            gene_ids = sorted(
                {p[0] for p in pairs if len(p) == 2 and p[1] == f"ko:{ko}"}
            )
            print(
                f"REFERENCE_DISCOVERY={organism} SUBUNIT={part} GENES={len(gene_ids)}",
                flush=True,
            )
            for gene in gene_ids:
                safe = gene.replace(":", "_")
                record = fetch(f"get/{gene}", downloads / f"{safe}.kegg.txt")
                if ko not in record:
                    raise ValueError(f"Expected {ko} missing from {gene}")
                sequence_path = downloads / f"{safe}.faa"
                fetch(f"get/{gene}/aaseq", sequence_path)
                parsed = fasta(sequence_path)
                if len(parsed) != 1:
                    raise ValueError(f"Expected one sequence: {gene}")
                ref_id = f"REF_{safe}"
                sequence = next(iter(parsed.values()))
                sequences[ref_id] = sequence
                references[ref_id] = {
                    "reference_id": ref_id,
                    "kegg_gene": gene,
                    "organism": organism_name,
                    "reference_group": kind,
                    "subunit": part,
                    "KO": ko,
                    "length_aa": len(sequence),
                }
    for part in TARGETS:
        if not any(
            (
                r["subunit"] == part and r["reference_group"] == "AOA"
                for r in references.values()
            )
        ):
            raise RuntimeError(f"No AOA subunit {part} reference retrieved")
    table(
        OUT / "reference_manifest.tsv",
        [
            "reference_id",
            "kegg_gene",
            "organism",
            "reference_group",
            "subunit",
            "KO",
            "length_aa",
        ],
        references.values(),
    )
    reference_fasta = OUT / "BC_reference_proteins.faa"
    with reference_fasta.open("w") as handle:
        for name, sequence in sequences.items():
            handle.write(f">{name}\n{sequence}\n")
    summary = []
    fields = (
        "qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"
    )
    for part, (_, query) in TARGETS.items():
        raw = OUT / f"subunit_{part}.blastp.tsv"
        command = [
            blast,
            "-query",
            str(query),
            "-subject",
            str(reference_fasta),
            "-out",
            str(raw),
            "-outfmt",
            "6 " + fields,
            "-evalue",
            "1e-5",
            "-seg",
            "yes",
            "-max_hsps",
            "1",
            "-max_target_seqs",
            str(max(100, len(references))),
            "-num_threads",
            os.environ.get("THREADS", "8"),
        ]
        print("COMMAND=" + " ".join(command), flush=True)
        with (OUT / f"subunit_{part}.blastp.log").open("w") as handle:
            subprocess.run(command, stdout=handle, stderr=handle, check=True)
        hits = {}
        with raw.open() as handle:
            for line in handle:
                values = line.rstrip("\n").split("\t")
                if len(values) != 12:
                    raise ValueError(f"Unexpected BLAST row: {line}")
                query_id, reference_id = values[:2]
                if query_id not in candidates[part]:
                    raise ValueError(f"Unknown query: {query_id}")
                hits.setdefault(query_id, []).append(values)
        for gene_id in candidates[part]:
            for kind in ("AOA", "methane_oxidizer"):
                available = [
                    r
                    for r in references.values()
                    if r["subunit"] == part and r["reference_group"] == kind
                ]
                matching = [
                    h
                    for h in hits.get(gene_id, [])
                    if references[h[1]]["subunit"] == part
                    and references[h[1]]["reference_group"] == kind
                ]
                row = {
                    "gene_id": gene_id,
                    "candidate_subunit": part,
                    "reference_group": kind,
                    "status": (
                        "NO_REFERENCE_AVAILABLE"
                        if not available
                        else "NO_HIT_AT_EVALUE_1E-5"
                    ),
                    "reference_id": "",
                    "organism": "",
                    "identity_percent": "",
                    "candidate_span_percent": "",
                    "reference_span_percent": "",
                    "evalue": "",
                    "bitscore": "",
                }
                if matching:
                    best = max(matching, key=lambda h: float(h[11]))
                    ref = references[best[1]]
                    row.update(
                        {
                            "status": "HIT_REQUIRES_REVIEW",
                            "reference_id": best[1],
                            "organism": ref["organism"],
                            "identity_percent": best[2],
                            "candidate_span_percent": round(
                                100 * (int(best[7]) - int(best[6]) + 1) / int(best[4]),
                                2,
                            ),
                            "reference_span_percent": round(
                                100 * (int(best[9]) - int(best[8]) + 1) / int(best[5]),
                                2,
                            ),
                            "evalue": best[10],
                            "bitscore": best[11],
                        }
                    )
                summary.append(row)
        aoa_hits = sum(
            (
                r["candidate_subunit"] == part
                and r["reference_group"] == "AOA"
                and (r["status"] == "HIT_REQUIRES_REVIEW")
                for r in summary
            )
        )
        print(
            f"SUBUNIT={part} CANDIDATES={len(candidates[part])} WITH_AOA_REFERENCE_HITS={aoa_hits}",
            flush=True,
        )
    table(OUT / "BC_reference_comparison.tsv", list(summary[0]), summary)
    checksum_path = OUT / "output_sha256.tsv"
    with checksum_path.open("w") as handle:
        handle.write("path\tsha256\n")
        for path in sorted(OUT.rglob("*")):
            if path.is_file() and path != checksum_path:
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                handle.write(f"{path.relative_to(OUT)}\t{digest}\n")
    print(f"RESULT_TABLE={OUT / 'BC_reference_comparison.tsv'}")
    print(f"OUTPUT_DIRECTORY={OUT}")
    print("STATUS=SUCCESS", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        print("STATUS=FAILED", flush=True)
        raise
