#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import io
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
import requests
from Bio import SeqIO

REV = workdir()
BASE = REV / "results/fixed252_cgt70_conlt10"
GENES = BASE / configured_path("functional_genes_20261013T154353493912Z")
TAX = GENES / configured_path("candidate_taxonomy_20261015T141315038371Z")
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = GENES / f"amo_reference_search_{TAG}"
REFS = [
    (
        "AOA_Nmar",
        "nmr:Nmar_1500",
        "K28504",
        "Nitrosopumilus maritimus",
        "archaeal_AmoA",
    ),
    (
        "AOA_Ngar",
        "nga:Ngar_c25350",
        "K28504",
        "Candidatus Nitrososphaera gargensis",
        "archaeal_AmoA",
    ),
    ("AOB_Neu", "neu:NE0944", "K28504", "Nitrosomonas europaea", "bacterial_AmoA"),
    ("COM_Nino", "nio:NITINOP_1853", "K28504", "Nitrospira inopinata", "comammox_AmoA"),
    (
        "COM_Nkre",
        "nkf:Nkreftii_003170",
        "K28504",
        "Nitrospira kreftii",
        "comammox_AmoA",
    ),
    ("PMO_Mcap", "mca:MCA1797", "K10944", "Methylococcus capsulatus", "PmoA"),
]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def fetch(url):
    last_error = None
    for attempt in range(3):
        try:
            response = requests.get(url, timeout=(20, 120))
            response.raise_for_status()
            if not response.text.strip():
                raise ValueError(f"Empty response: {url}")
            time.sleep(0.5)
            return response.text
        except (requests.RequestException, ValueError) as error:
            last_error = error
            time.sleep(2)
    raise RuntimeError(f"Download failed: {url}") from last_error


def run(command, filename):
    with (OUT / filename).open("w") as stream:
        subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)


def main():
    for tool in ("makeblastdb", "blastp"):
        if shutil.which(tool) is None:
            raise RuntimeError(f"Missing executable: {tool}")
    mapping = read(GENES / "gene_to_mag.tsv")
    gene_mag = {r["gene_id"]: r["mag_id"] for r in mapping}
    taxonomy = {
        r["mag_id"]: r for r in read(TAX / "all_152_MAGs_annotation_and_taxonomy.tsv")
    }
    if len(gene_mag) != 588414 or len(taxonomy) != 152:
        raise ValueError("Unexpected gene or MAG counts")
    OUT.mkdir(exist_ok=False)
    (OUT / "references").mkdir()
    (OUT / "blastdb").mkdir()
    ref_info = {}
    ref_fasta = OUT / "references/amo_pmo_seed_references.faa"
    with ref_fasta.open("w") as fasta_stream, (
        OUT / "references/reference_manifest.tsv"
    ).open("w") as meta_stream:
        w = csv.writer(meta_stream, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "reference_id",
                "KEGG_gene",
                "expected_KO",
                "organism",
                "reference_group",
                "length_aa",
                "record_url",
                "sequence_url",
                "sequence_sha256",
            ]
        )
        for ref_id, gene, ko, organism, group in REFS:
            record_url = f"https://rest.kegg.jp/get/{gene}"
            sequence_url = f"https://rest.kegg.jp/get/{gene}/aaseq"
            record_text = fetch(record_url)
            fasta_text = fetch(sequence_url)
            (OUT / f"references/{ref_id}.kegg.txt").write_text(record_text)
            (OUT / f"references/{ref_id}.download.faa").write_text(fasta_text)
            if ko not in record_text:
                raise ValueError(f"{gene}: expected KO {ko} not in record")
            records = list(SeqIO.parse(io.StringIO(fasta_text), "fasta"))
            if len(records) != 1:
                raise ValueError(f"{gene}: expected one reference sequence")
            if records[0].id.lower() != gene.lower():
                raise ValueError(f"Unexpected downloaded ID: {records[0].id}")
            sequence = str(records[0].seq).removesuffix("*")
            if not sequence or "*" in sequence:
                raise ValueError(f"Invalid reference protein: {gene}")
            fasta_stream.write(f">{ref_id}\n{sequence}\n")
            sequence_sha = hashlib.sha256(sequence.encode()).hexdigest()
            w.writerow(
                [
                    ref_id,
                    gene,
                    ko,
                    organism,
                    group,
                    len(sequence),
                    record_url,
                    sequence_url,
                    sequence_sha,
                ]
            )
            ref_info[ref_id] = (gene, organism, group)
    source = GENES / "all_152.proteins.faa"
    expected = [
        r["sha256"]
        for r in read(GENES / "output_sha256.tsv")
        if r["relative_path"] == source.name
    ]
    if len(expected) != 1 or sha(source) != expected[0]:
        raise ValueError("Source protein checksum mismatch")
    cleaned = OUT / "all_152.search_proteins.faa"
    seen = set()
    with cleaned.open("w") as stream:
        for record in SeqIO.parse(source, "fasta"):
            if record.id in seen or record.id not in gene_mag:
                raise ValueError(f"Unexpected protein ID: {record.id}")
            seen.add(record.id)
            sequence = str(record.seq).removesuffix("*")
            stream.write(f">{record.id}\n{sequence}\n")
    if seen != set(gene_mag):
        raise ValueError("Protein FASTA and gene mapping differ")
    run(["blastp", "-version"], "blast_version.txt")
    db = OUT / "blastdb/all_152"
    run(
        ["makeblastdb", "-in", str(cleaned), "-dbtype", "prot", "-out", str(db)],
        "makeblastdb.log",
    )
    raw = OUT / "reference_vs_all152.blastp.tsv"
    columns = (
        "qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"
    )
    run(
        [
            "blastp",
            "-query",
            str(ref_fasta),
            "-db",
            str(db),
            "-out",
            str(raw),
            "-outfmt",
            "6 " + columns,
            "-evalue",
            "1e-5",
            "-seg",
            "yes",
            "-max_target_seqs",
            str(len(gene_mag)),
            "-max_hsps",
            "1",
            "-num_threads",
            "8",
        ],
        "blastp.log",
    )
    hit_genes = set()
    result = OUT / "reference_hits_with_taxonomy.tsv"
    with raw.open() as source_stream, result.open("w") as output_stream:
        w = csv.writer(output_stream, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "reference_id",
                "reference_group",
                "reference_organism",
                "gene_id",
                "mag_id",
                "display_mag_id",
                "classification",
                "identity_percent",
                "alignment_length",
                "reference_length",
                "candidate_length",
                "reference_span_percent",
                "candidate_span_percent",
                "evalue",
                "bitscore",
            ]
        )
        for fields in csv.reader(source_stream, delimiter="\t"):
            if len(fields) != 12:
                raise ValueError("Unexpected BLAST output columns")
            ref_id, gene = fields[:2]
            mag = gene_mag[gene]
            info = taxonomy[mag]
            qlen, slen = (int(fields[4]), int(fields[5]))
            qspan = abs(int(fields[7]) - int(fields[6])) + 1
            sspan = abs(int(fields[9]) - int(fields[8])) + 1
            w.writerow(
                [
                    ref_id,
                    ref_info[ref_id][2],
                    ref_info[ref_id][1],
                    gene,
                    mag,
                    info["display_mag_id"],
                    info["classification"],
                    fields[2],
                    fields[3],
                    qlen,
                    slen,
                    f"{100 * qspan / qlen:.2f}",
                    f"{100 * sspan / slen:.2f}",
                    fields[10],
                    fields[11],
                ]
            )
            hit_genes.add(gene)
    with (OUT / "reference_hit_proteins.faa").open("w") as stream:
        for record in SeqIO.parse(cleaned, "fasta"):
            if record.id in hit_genes:
                SeqIO.write(record, stream, "fasta")
    with (OUT / "output_sha256.tsv").open("w") as stream:
        stream.write("relative_path\tsha256\n")
        for path in sorted(OUT.rglob("*")):
            if path.is_file() and path != OUT / "output_sha256.tsv":
                stream.write(f"{path.relative_to(OUT)}\t{sha(path)}\n")
    print(f"OUTPUT_DIRECTORY={OUT}")


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
