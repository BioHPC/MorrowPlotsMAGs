#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir
import argparse
import hashlib
import os
from datetime import datetime, timezone
from pathlib import Path

DEFAULT_PROJECT = workdir().parent
GROUP_NAMES = (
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
SOURCES = (
    ("metabat2", Path("bins/metabat2"), "*.fa", ".fa"),
    ("maxbin2_fixed", Path("bins/maxbin2_fixed"), "*.fasta", ".fasta"),
    ("concoct", Path("bins/concoct"), "*.fa", ".fa"),
)


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def scan_fasta(path):
    identifiers = []
    digest = hashlib.sha256()
    current_id = None
    current_has_sequence = False
    with path.open("rb") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            digest.update(raw_line)
            stripped = raw_line.strip()
            if raw_line.startswith(b">"):
                if current_id is not None and (not current_has_sequence):
                    raise ValueError(
                        f"FASTA record {current_id!r} has no sequence in {path}"
                    )
                header = raw_line[1:].strip().split(maxsplit=1)
                if not header:
                    raise ValueError(f"Empty FASTA header at {path}:{line_number}")
                current_id = header[0].decode("utf-8")
                identifiers.append(current_id)
                current_has_sequence = False
            elif stripped:
                if current_id is None:
                    raise ValueError(
                        f"Sequence before first header at {path}:{line_number}"
                    )
                current_has_sequence = True
    if current_id is not None and (not current_has_sequence):
        raise ValueError(f"FASTA record {current_id!r} has no sequence in {path}")
    if not identifiers:
        raise ValueError(f"No FASTA records found in {path}")
    return (identifiers, digest.hexdigest())


def write_atomic(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    temporary.write_text(text, encoding="utf-8")
    os.replace(temporary, path)


def choose_assembly(group_directory):
    clean = group_directory / "asm/final.contigs.clean.fa"
    original = group_directory / "asm/final.contigs.fa"
    if clean.is_file() and clean.stat().st_size > 0:
        return clean
    if original.is_file() and original.stat().st_size > 0:
        return original
    raise FileNotFoundError(
        f"No nonempty assembly found under {group_directory / 'asm'}"
    )


def prepare_group(group, project, revision, run_tag, logger):
    group_directory = project / group
    assembly = choose_assembly(group_directory)
    assembly_id_list, assembly_sha256 = scan_fasta(assembly)
    assembly_ids = set(assembly_id_list)
    if len(assembly_ids) != len(assembly_id_list):
        duplicate_count = len(assembly_id_list) - len(assembly_ids)
        raise ValueError(
            f"Assembly contains {duplicate_count} duplicate contig IDs: {assembly}"
        )
    input_directory = revision / "inputs/dastool_fixed" / group
    input_directory.mkdir(parents=True, exist_ok=True)
    source_manifest_rows = [
        "label\tbin_id\tcontig_count\tsize_bytes\tmtime_utc\tsha256\tpath"
    ]
    map_manifest_rows = [
        "label\tbin_count\tassigned_contigs\tmap_sha256\tsource_directory\tmap_path"
    ]
    result = {
        "group": group,
        "assembly_path": str(assembly),
        "assembly_contigs": len(assembly_ids),
        "assembly_sha256": assembly_sha256,
    }
    for label, relative_directory, pattern, suffix in SOURCES:
        source_directory = group_directory / relative_directory
        bin_files = sorted(
            (path for path in source_directory.glob(pattern) if path.is_file())
        )
        if not bin_files:
            raise FileNotFoundError(
                f"No {pattern} bin files found in {source_directory}"
            )
        empty_files = [path for path in bin_files if path.stat().st_size == 0]
        if empty_files:
            examples = ", ".join((str(path) for path in empty_files[:10]))
            raise ValueError(f"Empty bin files found; first examples: {examples}")
        assignments = {}
        missing_ids = []
        for bin_path in bin_files:
            bin_id = bin_path.name[: -len(suffix)]
            contig_ids, bin_sha256 = scan_fasta(bin_path)
            if len(set(contig_ids)) != len(contig_ids):
                raise ValueError(f"Duplicate contig ID inside {bin_path}")
            for contig_id in contig_ids:
                previous_bin = assignments.get(contig_id)
                if previous_bin is not None:
                    raise ValueError(
                        f"{label}: contig {contig_id!r} occurs in both {previous_bin!r} and {bin_id!r}"
                    )
                assignments[contig_id] = bin_id
                if contig_id not in assembly_ids and len(missing_ids) < 20:
                    missing_ids.append((contig_id, bin_id))
            mtime = datetime.fromtimestamp(
                bin_path.stat().st_mtime, tz=timezone.utc
            ).strftime("%Y-%m-%dT%H:%M:%SZ")
            source_manifest_rows.append(
                "\t".join(
                    (
                        label,
                        bin_id,
                        str(len(contig_ids)),
                        str(bin_path.stat().st_size),
                        mtime,
                        bin_sha256,
                        str(bin_path),
                    )
                )
            )
        if missing_ids:
            examples = ", ".join(
                (f"{contig} ({bin_id})" for contig, bin_id in missing_ids)
            )
            raise ValueError(
                f"{label}: bin contigs are absent from the assembly; first examples: {examples}"
            )
        map_path = input_directory / f"{label}_scaffolds2bin.tsv"
        map_text = "".join(
            (
                f"{contig_id}\t{assignments[contig_id]}\n"
                for contig_id in sorted(assignments)
            )
        )
        write_atomic(map_path, map_text)
        map_sha256 = sha256_file(map_path)
        map_manifest_rows.append(
            "\t".join(
                (
                    label,
                    str(len(bin_files)),
                    str(len(assignments)),
                    map_sha256,
                    str(source_directory),
                    str(map_path),
                )
            )
        )
        result[f"{label}_bins"] = len(bin_files)
        result[f"{label}_assigned_contigs"] = len(assignments)
        result[f"{label}_map_sha256"] = map_sha256
    source_manifest = input_directory / "source_bins_manifest.tsv"
    map_manifest = input_directory / "map_manifest.tsv"
    config = input_directory / "config.tsv"
    write_atomic(source_manifest, "\n".join(source_manifest_rows) + "\n")
    write_atomic(map_manifest, "\n".join(map_manifest_rows) + "\n")
    config_rows = [
        "key\tvalue",
        f"group\t{group}",
        f"assembly_path\t{assembly}",
        f"assembly_contigs\t{len(assembly_ids)}",
        f"assembly_sha256\t{assembly_sha256}",
        f"prepared_utc\t{utc_now()}",
        f"run_tag\t{run_tag}",
    ]
    write_atomic(config, "\n".join(config_rows) + "\n")
    result["source_manifest"] = str(source_manifest)
    result["source_manifest_sha256"] = sha256_file(source_manifest)
    result["map_manifest"] = str(map_manifest)
    result["map_manifest_sha256"] = sha256_file(map_manifest)
    return result


def main():
    parser = argparse.ArgumentParser(
        description="Build and validate DAS Tool contig-to-bin maps from current bin FASTAs."
    )
    parser.add_argument(
        "group", choices=(*GROUP_NAMES, "ALL"), help="One group name or ALL"
    )
    args = parser.parse_args()
    project = Path(os.environ.get("MORROW_PROJECT_ROOT", DEFAULT_PROJECT)).resolve()
    revision = Path(os.environ.get("MORROW_REVISION_ROOT", workdir())).resolve()
    groups = GROUP_NAMES if args.group == "ALL" else (args.group,)
    run_tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    summary_path = (
        revision
        / "metadata"
        / f"12_prepare_dastool_fixed_inputs_{args.group}_{run_tag}_summary.tsv"
    )
    columns = [
        "group",
        "assembly_path",
        "assembly_contigs",
        "assembly_sha256",
        "metabat2_bins",
        "metabat2_assigned_contigs",
        "metabat2_map_sha256",
        "maxbin2_fixed_bins",
        "maxbin2_fixed_assigned_contigs",
        "maxbin2_fixed_map_sha256",
        "concoct_bins",
        "concoct_assigned_contigs",
        "concoct_map_sha256",
        "source_manifest",
        "source_manifest_sha256",
        "map_manifest",
        "map_manifest_sha256",
    ]
    try:
        results = [
            prepare_group(group, project, revision, run_tag, None) for group in groups
        ]
        summary_lines = ["\t".join(columns)]
        for result in results:
            summary_lines.append("\t".join((str(result[column]) for column in columns)))
        write_atomic(summary_path, "\n".join(summary_lines) + "\n")
        return_code = 0
    except Exception:
        return_code = 1
        raise
    return return_code


if __name__ == "__main__":
    raise SystemExit(main())
