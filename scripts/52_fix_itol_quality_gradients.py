#!/usr/bin/env python3
from _study import workdir
import hashlib
import math
import sys
from datetime import datetime, timezone

REV = workdir()
ROOT = REV / "results/fixed252_cgt70_conlt10"
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def convert(path, label):
    lines = path.read_text().splitlines()
    if not lines or lines[0].strip() not in (
        "DATASET_HEATMAP",
        "DATASET_GRADIENT",
        "DATASET_COLOR_GRADIENT",
    ):
        raise ValueError(f"Unexpected dataset format: {path}")
    separator = None
    settings = {}
    values = {}
    in_data = False
    for raw in lines[1:]:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if not in_data:
            parts = line.split(maxsplit=1)
            key = parts[0]
            if key == "SEPARATOR":
                separator = {"TAB": "\t", "COMMA": ",", "SPACE": " "}[parts[1]]
            elif key == "DATA":
                if separator is None:
                    raise ValueError(f"Missing separator: {path}")
                in_data = True
            elif len(parts) == 2:
                settings[key] = parts[1]
            continue
        parts = raw.split(separator) if separator != " " else raw.split()
        if len(parts) != 2:
            raise ValueError(f"Expected one value per tip: {path}: {raw}")
        tip, value = [item.strip() for item in parts]
        number = float(value)
        if not tip or tip in values or (not math.isfinite(number)) or (number < 0):
            raise ValueError(f"Invalid/duplicate entry: {path}: {raw}")
        values[tip] = value
    if len(values) != 252:
        raise ValueError(f"{path}: expected 252 tips, found {len(values)}")
    low = settings.get("COLOR_MIN", settings.get("GRADIENT_MIN"))
    high = settings.get("COLOR_MAX", settings.get("GRADIENT_MAX"))
    if not low or not high:
        raise ValueError(f"Cannot find existing gradient endpoint colors: {path}")
    output = [
        "DATASET_GRADIENT",
        "SEPARATOR TAB",
        f"DATASET_LABEL\t{label}",
        f"COLOR\t{high}",
        f"COLOR_MIN\t{low}",
        f"COLOR_MAX\t{high}",
        "STRIP_WIDTH\t25",
        "MARGIN\t5",
        "BORDER_WIDTH\t0",
        "AUTO_LEGEND\t1",
    ]
    if settings.get("USE_MID_COLOR") == "1":
        if "COLOR_MID" not in settings:
            raise ValueError(f"Missing midpoint color: {path}")
        output.extend(["USE_MID_COLOR\t1", f"COLOR_MID\t{settings['COLOR_MID']}"])
    else:
        output.append("USE_MID_COLOR\t0")
    output.append("DATA")
    output.extend((f"{tip}\t{value}" for tip, value in values.items()))
    return ("\n".join(output) + "\n", set(values))


def main():
    completeness_files = sorted(ROOT.rglob("03_completeness_ring.txt"))
    if not completeness_files:
        raise FileNotFoundError("No 03_completeness_ring.txt files found")
    prepared = []
    for comp in completeness_files:
        cont = comp.parent / "04_contamination_ring.txt"
        if not cont.is_file():
            raise FileNotFoundError(cont)
        comp_text, comp_ids = convert(comp, "Completeness (%)")
        cont_text, cont_ids = convert(cont, "Contamination (%)")
        if comp_ids != cont_ids:
            raise ValueError(f"Completeness/contamination IDs differ: {comp.parent}")
        prepared.extend([(comp, comp_text), (cont, cont_text)])
    for path, content in prepared:
        temporary = path.with_name(path.name + ".tmp")
        temporary.write_text(content)
        temporary.replace(path)
    checksum_file = REV / "metadata" / f"52_quality_gradients_{TAG}_sha256.tsv"
    checksum_file.parent.mkdir(parents=True, exist_ok=True)
    checksum_file.write_text(
        "sha256\tpath\n" + "".join((f"{sha(path)}\t{path}\n" for path, _ in prepared))
    )


status = 0
try:
    main()
except Exception:
    status = 1
    raise
sys.exit(status)
