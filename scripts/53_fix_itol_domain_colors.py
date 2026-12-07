#!/usr/bin/env python3
from _study import workdir
import hashlib
import sys
from datetime import datetime, timezone

REV = workdir()
ROOT = REV / "results/fixed252_cgt70_conlt10"
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
COLORS = {"Archaea": "#E5C871", "Bacteria": "#E47466"}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    files = sorted(ROOT.rglob("02_domain_strip.txt"))
    if not files:
        raise FileNotFoundError("No 02_domain_strip.txt files found")
    prepared = []
    for path in files:
        lines = path.read_text().splitlines()
        if not lines or lines[0].strip() != "DATASET_COLORSTRIP":
            raise ValueError(f"Unexpected dataset format: {path}")
        separator = None
        in_data = False
        entries = {}
        for raw in lines[1:]:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if not in_data:
                if line.startswith("SEPARATOR"):
                    setting = line.split(maxsplit=1)[1]
                    separator = {"TAB": "\t", "SPACE": " ", "COMMA": ","}[setting]
                elif line == "DATA":
                    if separator is None:
                        raise ValueError(f"Missing separator: {path}")
                    in_data = True
                continue
            parts = (
                raw.split(separator, 2) if separator != " " else raw.split(maxsplit=2)
            )
            if len(parts) != 3:
                raise ValueError(f"Invalid domain row: {raw}")
            tip, _, domain = [value.strip() for value in parts]
            domain = domain.removeprefix("d__")
            if not tip or tip in entries or domain not in COLORS:
                raise ValueError(f"Invalid/duplicate entry: {raw}")
            entries[tip] = domain
        if len(entries) != 252:
            raise ValueError(f"{path}: expected 252 tips; found {len(entries)}")
        output = [
            "DATASET_COLORSTRIP",
            "SEPARATOR TAB",
            "DATASET_LABEL\tDomain",
            "COLOR\t#E47466",
            "STRIP_WIDTH\t25",
            "MARGIN\t5",
            "BORDER_WIDTH\t0",
            "LEGEND_TITLE\tDomain",
            "LEGEND_SHAPES\t1\t1",
            "LEGEND_COLORS\t#E5C871\t#E47466",
            "LEGEND_LABELS\tArchaea\tBacteria",
            "DATA",
        ]
        output.extend(
            (f"{tip}\t{COLORS[domain]}\t{domain}" for tip, domain in entries.items())
        )
        prepared.append((path, "\n".join(output) + "\n"))
    for path, content in prepared:
        temporary = path.with_name(path.name + ".tmp")
        temporary.write_text(content)
        temporary.replace(path)
    manifest = REV / "metadata" / f"53_domain_colors_{TAG}_sha256.tsv"
    manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.write_text(
        "sha256\tpath\n" + "".join((f"{sha(path)}\t{path}\n" for path, _ in prepared))
    )


status = 0
try:
    main()
except Exception:
    status = 1
    raise
sys.exit(status)
