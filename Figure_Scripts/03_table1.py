#!/usr/bin/env python3
"""Build Table 1 from assembly, read-count, and corrected bin metadata."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import re
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

REV = workdir()
CHECKM = REV / configured_path("results/checkm_fixed252_20260928T212446Z")
GROUPS = (
    "CCC_Control",
    "CCC_IF",
    "CCC_OF",
    "COA_Control",
    "COA_IF",
    "COA_OF",
    "CS_Control",
    "CS_IF",
    "CS_OF",
    "SG_CCC",
    "SG_COA",
    "SG_CS",
)
ALIASES = {
    f"sod_grass_{group}_Control": f"SG_{group}" for group in ("CCC", "COA", "CS")
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def read(path, required):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not set(required) <= set(reader.fieldnames or []):
            raise ValueError(f"Missing columns {required}: {path}")
        return list(reader)


def keyed(rows, key):
    result = {row[key]: row for row in rows}
    if len(result) != len(rows) or "" in result:
        raise ValueError(f"Duplicate or empty {key}")
    return result


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def assembly_count(path):
    h = hashlib.sha256()
    seen = set()
    length = None
    count = 0
    with path.open("rb") as stream:
        for raw in stream:
            h.update(raw)
            line = raw.strip()
            if not line:
                continue
            if line.startswith(b">"):
                if length is not None:
                    if length == 0:
                        raise ValueError(f"Empty FASTA record: {path}")
                    count += length >= 2000
                parts = line[1:].split()
                if not parts or parts[0] in seen:
                    raise ValueError(f"Missing or duplicate FASTA identifier: {path}")
                seen.add(parts[0])
                length = 0
            else:
                if length is None:
                    raise ValueError(f"Sequence before FASTA header: {path}")
                length += len(b"".join(line.split()))
    if length is None or length == 0:
        raise ValueError(f"Empty FASTA or final record: {path}")
    count += length >= 2000
    return count


def quast_n50_l50(path):
    if not path.is_file():
        legacy = {
            "SG_CCC": "sod_grass_CCC_Control",
            "SG_COA": "sod_grass_COA_Control",
            "SG_CS": "sod_grass_CS_Control",
        }.get(path.parent.name)
        candidate = path.parent.parent / legacy / path.name if legacy else path
        if not candidate.is_file():
            raise FileNotFoundError(
                f"QUAST report missing; checked {path} and {candidate}"
            )
        path = candidate
    metrics = {}
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            fields = [value.strip() for value in line.rstrip("\r\n").split("\t")]
            if len(fields) == 1:
                fields = re.split("\\s{2,}", line.strip())
            if fields[0] not in ("N50", "L50"):
                continue
            if len(fields) != 2 or fields[0] in metrics:
                raise ValueError(f"Ambiguous QUAST row: {line.strip()!r} in {path}")
            value = fields[1].replace(",", "")
            if not value.isdigit() or int(value) <= 0:
                raise ValueError(f"Invalid QUAST value: {line.strip()!r}")
            metrics[fields[0]] = int(value)
    if set(metrics) != {"N50", "L50"}:
        raise ValueError(
            f"Cannot find N50 and L50 in {path}; inspect the report header and these rows"
        )
    return (metrics["N50"], metrics["L50"])


def main(out):
    qa = keyed(
        read(CHECKM / "qa_summary.tsv", ["Bin Id", "Completeness", "Contamination"]),
        "Bin Id",
    )
    manifest = keyed(read(CHECKM / "bin_manifest.tsv", ["bin_id", "group"]), "bin_id")
    if len(qa) != 252 or set(qa) != set(manifest):
        raise ValueError("Expected the same 252 bins in QA and manifest")
    if any((row["group"] not in GROUPS for row in manifest.values())):
        raise ValueError("Unknown group in bin manifest")
    recovered = Counter((row["group"] for row in manifest.values()))
    eligible = Counter(
        (
            manifest[mag]["group"]
            for mag, row in qa.items()
            if float(row["Completeness"]) > 70 and float(row["Contamination"]) < 10
        )
    )
    if sum(eligible.values()) != 152:
        raise ValueError("Expected 152 eligible bins")
    qc = keyed(
        read(
            REV
            / "results/fixed252_cgt70_conlt10/mag_abundance_ani99/sample_mapping_qc.tsv",
            ["sample", "sample_group", "input_read_pairs", "input_read_mates"],
        ),
        "sample",
    )
    samples = keyed(
        read(
            REV / "inputs/fixed252_c50/sample_read_pairs.tsv",
            ["sample", "group", "r1_files", "r2_files"],
        ),
        "sample",
    )
    master = keyed(
        read(
            REV.parent / "group_samples_master_newdata.tsv",
            ["sample", "group", "R1s", "R2s"],
        ),
        "sample",
    )
    expected = {f"MS{i}" for i in range(1, 34)}
    if not set(qc) == set(samples) == set(master) == expected:
        raise ValueError("Sample tables must contain MS1–MS33 exactly once")

    def names(text):
        return sorted((Path(item.strip()).name for item in text.split(",")))

    for sample, row in samples.items():
        old = master[sample]
        group = ALIASES.get(old["group"], old["group"])
        if row["group"] != group or qc[sample]["sample_group"] != group:
            raise ValueError(f"Group mismatch: {sample}")
        if names(row["r1_files"]) != names(old["R1s"]) or names(
            row["r2_files"]
        ) != names(old["R2s"]):
            raise ValueError(f"Assembly and mapping read filenames differ: {sample}")
        pairs = int(qc[sample]["input_read_pairs"])
        if pairs <= 0 or int(qc[sample]["input_read_mates"]) != 2 * pairs:
            raise ValueError(f"Invalid read counts: {sample}")
    sample_rows = []
    group_rows = []
    for group in GROUPS:
        contigs = assembly_count(REV.parent / group / "asm/final.contigs.fa")
        n50, l50 = quast_n50_l50(REV.parent / "quast" / group / "report.tsv")
        ids = sorted(
            (sample for sample in samples if samples[sample]["group"] == group),
            key=lambda sample: int(sample[2:]),
        )
        if not ids:
            raise ValueError(f"No samples for {group}")
        shared = {
            "total_filtered_read_pairs": sum(
                (int(qc[sample]["input_read_pairs"]) for sample in ids)
            ),
            "contigs_ge_2000bp": contigs,
            "assembly_n50_bp": n50,
            "assembly_l50": l50,
            "refined_bins": recovered[group],
            "eligible_gt70_lt10": eligible[group],
        }
        group_rows.append(
            {"coassembly_group": group, "samples": ",".join(ids), **shared}
        )
        for sample in ids:
            sample_rows.append(
                {
                    "coassembly_group": group,
                    "sample": sample,
                    "filtered_read_pairs": int(qc[sample]["input_read_pairs"]),
                    **shared,
                }
            )
    write(out / "table1_by_sample.tsv", sample_rows)
    write(out / "table1_by_group.tsv", group_rows)


if __name__ == "__main__":
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out = REV / "results/fixed252_cgt70_conlt10/paper_figures" / f"42a_table1_{tag}"
    status = 1
    out.mkdir(parents=True, exist_ok=False)
    main(out)
    write(
        out / "output_checksums.tsv",
        [
            {"file": path.name, "sha256": sha(path)}
            for path in sorted(out.iterdir())
            if path.is_file()
        ],
    )
    print(f"OUTPUT_DIRECTORY={out}")
    status = 0
    sys.exit(status)
