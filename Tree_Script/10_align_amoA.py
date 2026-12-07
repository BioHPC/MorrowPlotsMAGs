#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import io
import os
import shlex
import shutil
import subprocess
import tempfile
import sys
import time
from datetime import datetime, timezone
import requests
from Bio import SeqIO

REV = workdir()
GENES = (
    REV
    / "results/fixed252_cgt70_conlt10"
    / configured_path("functional_genes_20261013T154353493912Z")
)
SOURCE = GENES / configured_path("aoa_validation_20261015T144444879237Z")
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = GENES / f"aoa_phylogeny_{TAG}"
THREADS = int(os.environ.get("THREADS", "8"))
REFERENCES = [
    ("REF_Nmar", "nmr:Nmar_1500"),
    ("REF_Ngar", "nga:Ngar_c25350"),
    ("REF_Nvie", "nvn:NVIE_027270"),
    ("REF_Neve", "nev:NTE_00961"),
    ("REF_Nfra", "nfn:NFRAN_0675"),
    ("REF_Ncav", "ncv:NCAV_0492"),
    ("REF_Ndev", "ndv:NDEV_1777"),
    ("REF_Ncat", "nct:NMSP_0259"),
]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def download(url):
    for attempt in range(3):
        try:
            response = requests.get(url, timeout=(20, 120))
            response.raise_for_status()
            if not response.text.strip():
                raise ValueError(f"Empty response: {url}")
            time.sleep(0.5)
            return response.text
        except (requests.RequestException, ValueError):
            if attempt == 2:
                raise
            time.sleep(2)


def main():
    if THREADS < 1:
        raise ValueError("THREADS must be positive")
    mafft = shutil.which("mafft")
    if not mafft:
        raise FileNotFoundError("mafft is not available in this environment")
    candidates_path = SOURCE / "amoA_long_candidates.faa"
    evidence_path = SOURCE / "amoA_gene_evidence.tsv"
    manifest_path = SOURCE / "output_sha256.tsv"
    with manifest_path.open() as handle:
        expected = {
            r["file"]: r["sha256"] for r in csv.DictReader(handle, delimiter="\t")
        }
    for path in (candidates_path, evidence_path):
        observed = sha(path)
        if observed != expected[path.name]:
            raise ValueError(f"Input checksum mismatch: {path}")
    with evidence_path.open() as handle:
        evidence = {
            r["gene_id"]: r
            for r in csv.DictReader(handle, delimiter="\t")
            if r["phylogeny_input"] == "YES"
        }
    records = list(SeqIO.parse(candidates_path, "fasta"))
    if len(records) != 25 or len({r.id for r in records}) != 25:
        raise ValueError("Expected 25 unique candidate IDs")
    if {r.id for r in records} != set(evidence):
        raise ValueError("Candidate FASTA and evidence table disagree")
    OUT.mkdir(parents=True, exist_ok=False)
    refdir = OUT / "references"
    refdir.mkdir()
    sequences = {}
    tips = []
    for record in records:
        sequence = str(record.seq).upper()
        if "*" in sequence or "-" in sequence:
            raise ValueError(f"Unexpected stop/gap in {record.id}")
        sequences[record.id] = sequence
        row = evidence[record.id]
        tips.append(
            {
                "tip_id": record.id,
                "type": "MAG_candidate",
                "label": row["display_mag_id"] + "__" + record.id.split("__", 1)[1],
                "source_id": row["mag_id"],
                "classification": row["classification"],
            }
        )
    reference_rows = []
    for tip, gene in REFERENCES:
        record_url = f"https://rest.kegg.jp/get/{gene}"
        sequence_url = record_url + "/aaseq"
        text = download(record_url)
        fasta = download(sequence_url)
        (refdir / f"{tip}.kegg.txt").write_text(text)
        (refdir / f"{tip}.download.faa").write_text(fasta)
        if "K28504" not in text:
            raise ValueError(f"Reference lacks K28504: {gene}")
        organism_lines = [
            line for line in text.splitlines() if line.startswith("ORGANISM")
        ]
        if len(organism_lines) != 1:
            raise ValueError(f"Cannot read organism: {gene}")
        organism = organism_lines[0].split(None, 2)[2]
        downloaded = list(SeqIO.parse(io.StringIO(fasta), "fasta"))
        if len(downloaded) != 1:
            raise ValueError(f"Expected one reference sequence: {gene}")
        record = downloaded[0]
        if record.id.lower() != gene.lower():
            raise ValueError(f"Reference ID mismatch: {gene} / {record.id}")
        sequence = str(record.seq).upper().rstrip("*")
        if not sequence or "*" in sequence or "-" in sequence:
            raise ValueError(f"Invalid reference sequence: {gene}")
        sequences[tip] = sequence
        reference_rows.append(
            {
                "tip_id": tip,
                "kegg_gene": gene,
                "organism": organism,
                "KO": "K28504",
                "length_aa": len(sequence),
                "record_url": record_url,
                "sequence_url": sequence_url,
                "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            }
        )
        tips.append(
            {
                "tip_id": tip,
                "type": "reference",
                "label": organism + " [" + gene + "]",
                "source_id": gene,
                "classification": "",
            }
        )
    table(refdir / "reference_manifest.tsv", list(reference_rows[0]), reference_rows)
    table(OUT / "tip_metadata.tsv", list(tips[0]), tips)
    combined = OUT / "amoA_candidates_and_references.faa"
    with combined.open("w") as handle:
        for tip, sequence in sequences.items():
            handle.write(f">{tip}\n{sequence}\n")
    version = subprocess.run(
        [mafft, "--version"], capture_output=True, text=True, check=True
    )
    (OUT / "mafft_version.txt").write_text(version.stdout + version.stderr)
    alignment = OUT / "amoA.aligned.faa"
    command = [
        mafft,
        "--amino",
        "--localpair",
        "--maxiterate",
        "1000",
        "--thread",
        str(THREADS),
        str(combined),
    ]
    (OUT / "mafft_command.txt").write_text(shlex.join(command) + "\n")
    (REV / "tmp").mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="mafft_aoa_", dir=REV / "tmp") as tmp:
        env = os.environ.copy()
        env.update(TMPDIR=tmp, TMP=tmp, TEMP=tmp)
        with alignment.open("w") as stdout, (OUT / "mafft.log").open("w") as stderr:
            subprocess.run(command, stdout=stdout, stderr=stderr, env=env, check=True)
    aligned = list(SeqIO.parse(alignment, "fasta"))
    if len(aligned) != len(sequences):
        raise ValueError("Alignment sequence count mismatch")
    if {r.id for r in aligned} != set(sequences):
        raise ValueError("Alignment IDs differ from input")
    lengths = {len(r.seq) for r in aligned}
    if len(lengths) != 1:
        raise ValueError("Alignment rows differ in length")
    width = next(iter(lengths))
    qc = []
    for record in aligned:
        sequence = str(record.seq)
        if sequence.replace("-", "") != sequences[record.id]:
            raise ValueError(f"Alignment changed sequence: {record.id}")
        qc.append(
            {
                "tip_id": record.id,
                "ungapped_length": len(sequences[record.id]),
                "alignment_columns": width,
                "gap_percent": f"{100 * sequence.count('-') / width:.2f}",
            }
        )
    table(OUT / "alignment_qc.tsv", list(qc[0]), qc)
    identity_groups = {}
    for tip, sequence in sequences.items():
        identity_groups.setdefault(sequence, []).append(tip)
    identical = []
    for number, members in enumerate(identity_groups.values(), 1):
        for tip in members:
            identical.append(
                {
                    "sequence_group": f"SEQ{number:03d}",
                    "tip_id": tip,
                    "identical_sequence_count": len(members),
                }
            )
    table(OUT / "identical_sequence_groups.tsv", list(identical[0]), identical)
    (OUT / "README.txt").write_text(
        "Input: 25 long MAG AmoA candidates and eight KEGG K28504 archaeal reference proteins.\nPartial candidates and the 37-aa fragment are documented in the preceding evidence tables and excluded here.\nAlignment: MAFFT L-INS-i; no columns trimmed at this stage.\nIdentical sequences are retained and explicitly recorded.\nThis alignment is for focused archaeal AmoA comparison; it is not a comprehensive functional-family classification.\nNo biological root or outgroup is assigned.\n"
    )
    with (OUT / "output_sha256.tsv").open("w") as handle:
        handle.write("file\tsha256\n")
        for path in sorted(OUT.rglob("*")):
            if path.is_file() and path.name != "output_sha256.tsv":
                handle.write(f"{path.relative_to(OUT)}\t{sha(path)}\n")
    print("OUTPUT_DIRECTORY=%s" % (OUT,))


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
