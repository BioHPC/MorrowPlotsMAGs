#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

REV = workdir()
CHECKM = REV / configured_path("results/checkm_fixed252_20260928T212446Z")
BASE = REV / "deliverables/fixed252_cgt70_conlt10"
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
RUN = REV / "results/fixed252_cgt70_conlt10" / f"rna_all252_{TAG}"
OUT = BASE / f"mag_catalogue_tables_with_RNA_{TAG}"
THREADS = int(os.environ.get("THREADS", "4"))
ALL_NAME = "Supplementary_Table_All_252_Bins.tsv"
REP_NAME = "Supplementary_Table_ANI99_MAG_Catalogue.tsv"
AA20 = set(
    "Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split()
)
INPUT_HASHES = {}


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    return digest.hexdigest()


def record(path):
    value = sha(path)
    INPUT_HASHES[str(path)] = value
    return value


def read_tsv(path):
    record(path)
    with Path(path).open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        data = list(reader)
        return (reader.fieldnames, data)


def index(data, field):
    result = {}
    for row in data:
        key = row[field]
        if not key or key in result:
            raise ValueError(f"Empty/duplicate {field}: {key!r}")
        result[key] = row
    return result


def write_tsv(path, fields, data):
    with Path(path).open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(data)


def previous_tables():
    for path in sorted(
        (REV / "logs").glob("49_build_mag_catalogue_tables_*.log"), reverse=True
    ):
        messages = [
            line.split("\t")[-1].strip() for line in path.read_text().splitlines()
        ]
        if not {"STATUS=SUCCESS", "FINAL_EXIT_STATUS=0"} <= set(messages):
            continue
        directories = [
            text.split("=", 1)[1]
            for text in messages
            if text.startswith("OUTPUT_DIRECTORY=")
        ]
        if directories:
            directory = Path(directories[-1])
            if all(((directory / name).is_file() for name in (ALL_NAME, REP_NAME))):
                record(path)
                return directory
    raise FileNotFoundError(
        "No successful catalogue-table output found. Expected the existing 252-bin and 126-representative tables."
    )


def run_command(command, stdout_path, stderr_path):
    with stdout_path.open("w") as stdout, stderr_path.open("w") as stderr:
        result = subprocess.run(command, stdout=stdout, stderr=stderr)
    if result.returncode:
        raise RuntimeError(f"Command failed ({result.returncode}); see {stderr_path}")


def count_rrna(path):
    counts = {"5S": 0, "16S": 0, "23S": 0}
    full = dict(counts)
    text = path.read_text()
    if not text.startswith("##gff-version"):
        raise ValueError(f"Missing GFF header: {path}")
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 9:
            raise ValueError(f"Invalid GFF row: {path}: {line}")
        attrs = dict(
            (part.split("=", 1) for part in fields[8].split(";") if "=" in part)
        )
        kind = attrs.get("Name", "").replace("_rRNA", "")
        if kind in counts:
            counts[kind] += 1
            if "partial" not in fields[8].lower():
                full[kind] += 1
    return (counts, full)


def count_trna(path):
    text = path.read_text()
    if "Sequence" not in text or "Type" not in text:
        raise ValueError(f"Unrecognized tRNAscan-SE output: {path}")
    total = 0
    nonpseudo = 0
    amino_acids = set()
    for line in text.splitlines():
        fields = line.split()
        if len(fields) < 9:
            continue
        if not fields[1].isdigit():
            continue
        try:
            int(fields[2])
            int(fields[3])
            float(fields[8])
        except ValueError:
            raise ValueError(f"Invalid tRNA prediction: {path}: {line}")
        total += 1
        if "pseudo" not in line.lower():
            nonpseudo += 1
            kind = fields[4]
            if kind in ("iMet", "fMet"):
                kind = "Met"
            if kind in AA20:
                amino_acids.add(kind)
    return (total, nonpseudo, sorted(amino_acids))


def quality_label(completeness, contamination, full, aa_count):
    if (
        completeness > 90
        and contamination < 5
        and all((full[kind] > 0 for kind in ("5S", "16S", "23S")))
        and (aa_count >= 18)
    ):
        return "high"
    if completeness >= 50 and contamination < 10:
        return "medium"
    if completeness < 50 and contamination < 10:
        return "low"
    return "fails contamination criterion"


def main():
    if THREADS < 1:
        raise ValueError("THREADS must be positive")
    for program in ("barrnap", "tRNAscan-SE", "nhmmer"):
        executable = shutil.which(program)
        if not executable:
            raise FileNotFoundError(f"Missing executable: {program}")
    source = previous_tables()
    fields, all_rows = read_tsv(source / ALL_NAME)
    _, rep_rows = read_tsv(source / REP_NAME)
    _, manifest_rows = read_tsv(CHECKM / "bin_manifest.tsv")
    _, qa_rows = read_tsv(CHECKM / "qa_summary.tsv")
    table = index(all_rows, "Original bin ID")
    representatives = index(rep_rows, "Original bin ID")
    manifest = index(manifest_rows, "bin_id")
    qa = index(qa_rows, "Bin Id")
    if len(table) != 252 or len(representatives) != 126:
        raise ValueError("Expected 252 bins and 126 representatives")
    if set(table) != set(manifest) or set(table) != set(qa):
        raise ValueError("Table, manifest and CheckM IDs do not match")
    expected_reps = {
        key for key, row in table.items() if row["Is ANI99 representative"] == "YES"
    }
    if set(representatives) != expected_reps:
        raise ValueError("Representative table IDs do not match")
    if len({row["Bin label"] for row in all_rows}) != 252:
        raise ValueError("Duplicate shortened labels")
    jobs = []
    eligible = 0
    for key, row in table.items():
        q = qa[key]
        comp = float(q["Completeness"])
        cont = float(q["Contamination"])
        if float(row["Completeness"]) != comp or float(row["Contamination"]) != cont:
            raise ValueError(f"CheckM/table mismatch: {key}")
        passed = comp > 70 and cont < 10
        eligible += passed
        if row["Quality eligible (>70%, <10%)"] != ("YES" if passed else "NO"):
            raise ValueError(f"Catalogue eligibility mismatch: {key}")
        domain = row["Domain"]
        if domain not in ("Bacteria", "Archaea"):
            raise ValueError(f"Cannot choose RNA model for {key}: {domain}")
        fasta = CHECKM / "input_mags" / f"{key}.fa"
        if not fasta.is_file():
            fasta = Path(manifest[key]["source_path"])
        digest = record(fasta)
        if digest != manifest[key]["sha256"] or digest != row["FASTA SHA256"]:
            raise ValueError(f"FASTA checksum mismatch: {key}")
        jobs.append((key, row, fasta))
    if eligible != 152:
        raise ValueError(f"Expected 152 eligible bins; found {eligible}")
    RUN.mkdir(parents=True, exist_ok=False)
    prefix = os.environ.get("CONDA_PREFIX")
    if prefix:
        with (RUN / "conda_packages.json").open("w") as stream:
            subprocess.run(
                ["conda", "list", "-p", prefix, "--json"], stdout=stream, check=True
            )
    results = []
    for number, (key, row, fasta) in enumerate(jobs, 1):
        name = row["Bin label"]
        directory = RUN / name
        directory.mkdir()
        bac = row["Domain"] == "Bacteria"
        kingdom = "bac" if bac else "arc"
        domain_flag = "-B" if bac else "-A"
        gff = directory / "barrnap.gff"
        trna = directory / "trnascan.tsv"
        run_command(
            ["barrnap", "--kingdom", kingdom, "--threads", str(THREADS), str(fasta)],
            gff,
            directory / "barrnap.log",
        )
        run_command(
            [
                "tRNAscan-SE",
                domain_flag,
                "-Q",
                "--thread",
                str(THREADS),
                "-o",
                str(trna),
                "-m",
                str(directory / "trnascan_stats.txt"),
                str(fasta),
            ],
            directory / "trnascan.stdout",
            directory / "trnascan.stderr",
        )
        counts, full = count_rrna(gff)
        total, nonpseudo, amino_acids = count_trna(trna)
        label = quality_label(
            float(row["Completeness"]),
            float(row["Contamination"]),
            full,
            len(amino_acids),
        )
        row.update(
            {
                "rrna_23S": counts["23S"],
                "rrna_16S": counts["16S"],
                "rrna_5S": counts["5S"],
                "trna_count": total,
                "Quality": label,
                "rrna_23S_nonpartial": full["23S"],
                "rrna_16S_nonpartial": full["16S"],
                "rrna_5S_nonpartial": full["5S"],
                "trna_nonpseudogene_count": nonpseudo,
                "trna_amino_acid_types": len(amino_acids),
                "trna_amino_acids": ";".join(amino_acids),
                "RNA_domain_model": kingdom,
            }
        )
        results.append(
            {
                "Original bin ID": key,
                "Bin label": name,
                "rrna_23S": counts["23S"],
                "rrna_16S": counts["16S"],
                "rrna_5S": counts["5S"],
                "trna_count": total,
                "trna_amino_acid_types": len(amino_acids),
                "Quality": label,
            }
        )
    extra = [
        "rrna_23S_nonpartial",
        "rrna_16S_nonpartial",
        "rrna_5S_nonpartial",
        "trna_nonpseudogene_count",
        "trna_amino_acid_types",
        "trna_amino_acids",
        "RNA_domain_model",
    ]
    fields = fields + [field for field in extra if field not in fields]
    new_reps = [row for row in all_rows if row["Original bin ID"] in representatives]
    OUT.mkdir(parents=True, exist_ok=False)
    write_tsv(OUT / ALL_NAME, fields, all_rows)
    write_tsv(OUT / REP_NAME, fields, new_reps)
    write_tsv(RUN / "rna_counts.tsv", list(results[0]), results)
    notes = {
        "source_tables": str(source),
        "rna_results": str(RUN),
        "input_sha256": INPUT_HASHES,
        "all_bins": 252,
        "catalogue_eligible": 152,
        "ani99_representatives": 126,
        "quality_counts_all252": dict(Counter((row["Quality"] for row in all_rows))),
        "definitions": {
            "rrna_counts": "All Barrnap predictions, including partial hits",
            "trna_count": "All tRNAscan-SE prediction rows, including pseudogenes",
            "trna_amino_acid_types": "Distinct standard amino acids among non-pseudogene predictions",
            "high": ">90% completeness, <5% contamination, nonpartial 5S/16S/23S predictions, tRNAs covering at least 18 standard amino acids",
            "medium": "Not high; completeness >=50%, contamination <10%",
            "low": "Completeness <50%, contamination <10%",
            "fails contamination criterion": "Contamination >=10%",
            "catalogue_eligibility": "Unchanged: completeness >70%, contamination <10%",
        },
    }
    (OUT / "provenance.json").write_text(json.dumps(notes, indent=2) + "\n")
    for directory in (RUN, OUT):
        files = sorted((path for path in directory.rglob("*") if path.is_file()))
        with (directory / "sha256.tsv").open("x") as stream:
            stream.write("sha256\tpath\n")
            for path in files:
                stream.write(f"{sha(path)}\t{path.relative_to(directory)}\n")


if __name__ == "__main__":
    status = 0
    try:
        main()
    except BaseException:
        status = 1
        raise
    sys.exit(status)
