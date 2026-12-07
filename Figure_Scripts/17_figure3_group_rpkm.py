#!/usr/bin/env python3
import argparse
import csv
import hashlib
import math
from pathlib import Path

TIPS = "COA_IF.bin.68\nREF_GCA_025924135.1_TH1177\nCCC_Control.bin.23_sub\nCOA_Control.bin.52\nCS_Control.bin.64_sub\nSG_CCC.025\nREF_GCA_021324715.1_TA-21\nCCC_OF.bin.16\nSG_CCC.bin.29\nCS_IF.011\nREF_GCA_035643635.1_DASQQB01\nCCC_IF.003_sub\nCOA_IF.bin.91\nCS_IF.003_sub\nSG_COA.001\nCS_Control.bin.9_sub\nCOA_Control.bin.73\nCCC_Control.bin.25_sub\nREF_GCA_025449515.1_JARBAU01\nCCC_IF.bin.28\nCOA_IF.007_sub\nCCC_Control.bin.47\nSG_COA.019\nCOA_IF.bin.70_sub\nCS_Control.bin.78\nCCC_IF.bin.124\nREF_GCA_041156085.1_JAFAQB01\nCCC_Control.001_sub\nCS_IF.bin.83_sub\nCS_Control.001\nREF_GCA_036522495.1_JAFAQB01".splitlines()
GROUPS = {
    "CCC_Control": [1, 3, 4],
    "CCC_IF": [2, 5, 6],
    "CCC_OF": [7, 8],
    "COA_Control": [17, 19, 20],
    "COA_IF": [18, 21, 22],
    "COA_OF": [23, 24],
    "CS_Control": [9, 11, 12],
    "CS_IF": [10, 13, 14],
    "CS_OF": [15, 16],
    "SG_CCC": [25, 26, 27],
    "SG_COA": [31, 32, 33],
    "SG_CS": [28, 29, 30],
}
FIELD = "rpkm_per_million_input_read_mates"


def normalize(name):
    aliases = [
        ("sod_grass_CCC_Control", "SG_CCC"),
        ("sod_grass_COA_Control", "SG_COA"),
        ("sod_grass_CS_Control", "SG_CS"),
    ]
    for old, new in aliases:
        if name == old or name.startswith(old + ".") or name.startswith(old + "_"):
            return new + name[len(old) :]
    return name


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def locate():
    name = "Supplementary_MAG_sample_coverage_ANI99.tsv"
    found = set()
    if Path(name).is_file():
        found.add(Path(name).resolve())
    for folder in ("deliverables", "results", "inputs"):
        if Path(folder).is_dir():
            found.update((p.resolve() for p in Path(folder).rglob(name)))
    if not found:
        raise FileNotFoundError(
            "Cannot find " + name + ". Supply its path using --coverage."
        )
    if len({sha(p) for p in found}) != 1:
        raise ValueError(
            "Different input versions found; select one using --coverage:\n"
            + "\n".join(map(str, sorted(found)))
        )
    return sorted(found)[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--coverage", type=Path)
    ap.add_argument(
        "--out",
        type=Path,
        default=Path("results/fixed252_cgt70_conlt10/figure3_group_rpkm"),
    )
    args = ap.parse_args()
    source = args.coverage.resolve() if args.coverage else locate()
    wanted = {x for x in TIPS if not x.startswith("REF_")}
    sample_group = {f"MS{i}": group for group, ids in GROUPS.items() for i in ids}
    values, original_ids = ({}, {})
    with source.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = {"mag_id", "sample", "sample_group", FIELD}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Required columns: " + ", ".join(sorted(required)))
        for row in reader:
            original = row["mag_id"].strip()
            mag = normalize(original)
            if mag not in wanted:
                continue
            if mag in original_ids and original_ids[mag] != original:
                raise ValueError("Multiple source IDs match " + mag)
            original_ids[mag] = original
            sample = row["sample"].strip()
            if (
                sample not in sample_group
                or row["sample_group"].strip() != sample_group[sample]
            ):
                raise ValueError(f"Unexpected sample/group: {mag}, {sample}")
            key = (mag, sample)
            if key in values:
                raise ValueError(f"Duplicate MAG/sample: {key}")
            value = float(row[FIELD])
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid RPKM: {key}")
            values[key] = value
    missing = [
        (m, s) for m in sorted(wanted) for s in sample_group if (m, s) not in values
    ]
    if missing:
        raise ValueError(f"Missing {len(missing)} MAG/sample rows: {missing[:10]}")
    means = {
        mag: [
            math.fsum((values[mag, f"MS{i}"] for i in ids)) / len(ids)
            for ids in GROUPS.values()
        ]
        for mag in wanted
    }
    maximum = max((math.log10(1 + value) for row in means.values() for value in row))
    args.out.mkdir(parents=True, exist_ok=True)
    table = args.out / "Figure3_mean_RPKM_by_group.tsv"
    with table.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["tree_tip", *GROUPS])
        for tip in TIPS:
            cells = (
                [format(v, ".12g") for v in means[tip]] if tip in means else ["NA"] * 12
            )
            writer.writerow([tip, *cells])
    heatmap = args.out / "Figure3_RPKM_by_group_iTOL.txt"
    with heatmap.open("w", encoding="utf-8", newline="\n") as f:
        f.write("DATASET_HEATMAP\nSEPARATOR TAB\n")
        f.write("# Equal-weight sample means including zeros; log10(1 + mean RPKM).\n")
        f.write("# Gray X cells: reference genomes not assessed by sample mapping.\n")
        f.write("# SOURCE_SHA256=" + sha(source) + "\n")
        f.write("DATASET_LABEL\tMean RPKM by group [log10(1 + mean)]\nCOLOR\t#2166AC\n")
        f.write(
            "FIELD_LABELS\t"
            + "\t".join((g.replace("_Control", "_CT") for g in GROUPS))
            + "\n"
        )
        f.write("COLOR_MIN\t#FFFFFF\nCOLOR_MAX\t#08519C\nCOLOR_NAN\t#BDBDBD\n")
        f.write(
            "USER_MIN_VALUE\t0\nUSER_MAX_VALUE\t" + format(maximum or 1, ".12g") + "\n"
        )
        f.write("AUTO_LEGEND\t1\nSTRIP_WIDTH\t25\nMARGIN\t5\n")
        f.write("SHOW_LABELS\t1\nLABEL_ROTATION\t45\n")
        f.write("BORDER_WIDTH\t0.25\nBORDER_COLOR\t#DDDDDD\nDATA\n")
        for tip in TIPS:
            cells = (
                [format(math.log10(1 + v), ".12g") for v in means[tip]]
                if tip in means
                else ["X"] * 12
            )
            f.write(tip + "\t" + "\t".join(cells) + "\n")
    print(f"INPUT={source}")
    print(f"INPUT_SHA256={sha(source)}")
    print(f"MAGS={len(means)} SAMPLES=33 GROUPS=12 REFERENCES_NOT_ASSESSED=6")
    print(f"ITOL_FILE={heatmap.resolve()}")
    print(f"MEAN_TABLE={table.resolve()}")
    print("STATUS=SUCCESS")


if __name__ == "__main__":
    main()
