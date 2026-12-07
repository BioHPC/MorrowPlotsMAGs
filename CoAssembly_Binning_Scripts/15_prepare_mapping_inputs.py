#!/usr/bin/env python3
"""Validate the individual paired reads used for MAG catalogue mapping."""

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
import csv
import gzip
import io
import os
import re
import tempfile
from datetime import datetime, timezone
from pathlib import Path

SCRIPT = Path(__file__).resolve()
REVISION = Path(os.environ.get("REVISION_ROOT", workdir())).resolve()
PROJECT = Path(os.environ.get("PROJECT_ROOT", REVISION.parent)).resolve()
SOURCE = PROJECT / "group_samples_master_newdata.tsv"
OUTPUT = REVISION / "inputs" / "fixed252_c50" / "sample_read_pairs.tsv"
OLD_PREFIX = "/lab/biohpc/Metagenomics_Huang/"
NEW_PREFIX = str(PROJECT.parent) + "/"
GROUP_SAMPLES = {
    "CCC_Control": (1, 3, 4),
    "CCC_IF": (2, 5, 6),
    "CCC_OF": (7, 8),
    "CS_Control": (9, 11, 12),
    "CS_IF": (10, 13, 14),
    "CS_OF": (15, 16),
    "COA_Control": (17, 19, 20),
    "COA_IF": (18, 21, 22),
    "COA_OF": (23, 24),
    "SG_CCC": (25, 26, 27),
    "SG_CS": (28, 29, 30),
    "SG_COA": (31, 32, 33),
}
EXPECTED = {
    f"MS{number}": group
    for group, numbers in GROUP_SAMPLES.items()
    for number in numbers
}
ALIASES = {
    "sod_grass_CCC_Control": "SG_CCC",
    "sod_grass_CS_Control": "SG_CS",
    "sod_grass_COA_Control": "SG_COA",
}


def first_fastq_record(path):
    with path.open("rb") as raw:
        if raw.read(2) != b"\x1f\x8b":
            raise ValueError(f"Not a gzip file: {path}")
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as handle:
        header, sequence, plus, quality = (handle.readline() for _ in range(4))
    sequence = sequence.rstrip("\r\n")
    quality = quality.rstrip("\r\n")
    if (
        not header.startswith("@")
        or not sequence
        or (not plus.startswith("+"))
        or (len(sequence) != len(quality))
    ):
        raise ValueError(f"First FASTQ record is invalid: {path}")
    return re.sub("/[12]$", "", header[1:].split()[0])


def resolve_read(raw_path):
    raw_path = raw_path.strip()
    if not raw_path:
        raise ValueError("Empty FASTQ path")
    if "," in raw_path or "\t" in raw_path or "\n" in raw_path:
        raise ValueError(f"FASTQ path contains a delimiter: {raw_path}")
    raw = Path(raw_path)
    candidates = [raw if raw.is_absolute() else SOURCE.parent / raw]
    if raw_path.startswith(OLD_PREFIX):
        candidates.append(Path(NEW_PREFIX + raw_path[len(OLD_PREFIX) :]))
    for candidate in candidates:
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate.resolve()
    raise FileNotFoundError(
        f"FASTQ is missing or empty: {raw_path}; checked "
        + ", ".join((str(candidate) for candidate in candidates))
    )


def load_rows():
    with SOURCE.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("Sample table has no header")
        fieldnames = [name.strip().lower() for name in reader.fieldnames]
        if len(fieldnames) != len(set(fieldnames)):
            raise ValueError("Duplicate sample-table columns")
        missing = {"group", "sample", "r1s", "r2s"} - set(fieldnames)
        if missing:
            raise ValueError(f"Sample table is missing columns: {sorted(missing)}")
        source_rows = []
        for line_number, row in enumerate(reader, start=2):
            if None in row:
                raise ValueError(f"Extra tab-separated fields on line {line_number}")
            normalized = {
                name.strip().lower(): (value or "").strip()
                for name, value in row.items()
            }
            if not any(normalized.values()):
                continue
            source_rows.append((line_number, normalized))
    return source_rows


def render_tsv(fields, rows):
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(
        buffer, fieldnames=fields, delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def main(log, tag):
    if not SOURCE.is_file():
        raise FileNotFoundError(f"Sample table is missing: {SOURCE}")
    source_rows = load_rows()
    samples = {}
    audit = []
    used_files = set()
    remapped_paths = 0
    for line_number, row in source_rows:
        sample = row["sample"]
        group = ALIASES.get(row["group"], row["group"])
        if sample not in EXPECTED:
            raise ValueError(f"Unknown sample on line {line_number}: {sample}")
        if sample in samples:
            raise ValueError(f"Duplicate sample on line {line_number}: {sample}")
        if group != EXPECTED[sample]:
            raise ValueError(
                f"Unexpected group for {sample} on line {line_number}: {row['group']} (expected {EXPECTED[sample]})"
            )
        r1_raw = [item.strip() for item in row["r1s"].split(",")]
        r2_raw = [item.strip() for item in row["r2s"].split(",")]
        if (
            not r1_raw
            or not all(r1_raw)
            or len(r1_raw) != len(r2_raw)
            or (not all(r2_raw))
        ):
            raise ValueError(f"Missing or unmatched FASTQ mates for {sample}")
        mates = {"R1": [], "R2": []}
        record_ids = {"R1": [], "R2": []}
        for mate, raw_list in (("R1", r1_raw), ("R2", r2_raw)):
            for lane, raw_path in enumerate(raw_list, start=1):
                resolved = resolve_read(raw_path)
                if resolved in used_files:
                    raise ValueError(f"FASTQ reused by more than one entry: {resolved}")
                used_files.add(resolved)
                record_id = first_fastq_record(resolved)
                stat = resolved.stat()
                remapped_paths += str(resolved) != raw_path
                mates[mate].append(str(resolved))
                record_ids[mate].append(record_id)
                audit.append(
                    {
                        "sample": sample,
                        "group": group,
                        "mate": mate,
                        "file_index": lane,
                        "source_path": raw_path,
                        "resolved_path": str(resolved),
                        "bytes": stat.st_size,
                        "mtime_ns": stat.st_mtime_ns,
                        "first_read_id": record_id,
                    }
                )
        for lane, (id1, id2) in enumerate(
            zip(record_ids["R1"], record_ids["R2"]), start=1
        ):
            if id1 != id2:
                raise ValueError(
                    f"FASTQ mates have different first-read IDs: {sample}, pair {lane}"
                )
        samples[sample] = {
            "sample": sample,
            "group": group,
            "r1_files": ",".join(mates["R1"]),
            "r2_files": ",".join(mates["R2"]),
        }
    missing = sorted(set(EXPECTED) - set(samples), key=lambda name: int(name[2:]))
    if missing:
        raise ValueError(f"Samples missing from table: {', '.join(missing)}")
    if len(samples) != 33 or len({row["group"] for row in samples.values()}) != 12:
        raise ValueError("Expected exactly 33 samples and 12 groups")
    fields = ("sample", "group", "r1_files", "r2_files")
    manifest_text = render_tsv(
        fields, [samples[f"MS{number}"] for number in range(1, 34)]
    )
    if OUTPUT.exists():
        if OUTPUT.read_text(encoding="utf-8") != manifest_text:
            raise FileExistsError(
                f"Existing manifest differs; inspect before replacing: {OUTPUT}"
            )
    else:
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                newline="",
                dir=OUTPUT.parent,
                prefix=".sample_read_pairs_",
                delete=False,
            ) as handle:
                temporary = Path(handle.name)
                handle.write(manifest_text)
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(temporary, OUTPUT)
        finally:
            if temporary is not None and temporary.exists():
                temporary.unlink()
    audit_path = REVISION / "metadata" / f"26_mapping_read_file_audit_{tag}.tsv"
    audit_fields = (
        "sample",
        "group",
        "mate",
        "file_index",
        "source_path",
        "resolved_path",
        "bytes",
        "mtime_ns",
        "first_read_id",
    )
    audit_path.write_text(render_tsv(audit_fields, audit), encoding="utf-8")


if __name__ == "__main__":
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    (REVISION / "metadata").mkdir(parents=True, exist_ok=True)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    try:
        status = 0
    except Exception:
        status = 1
        raise
    raise SystemExit(status)
