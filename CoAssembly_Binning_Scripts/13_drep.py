#!/usr/bin/env python3
"""Dereplicate the strictly quality-filtered inputs independently at 99 or 95% ANI."""

import argparse
import csv
import hashlib
import json
import os
import subprocess
from datetime import datetime, timezone
from pathlib import Path
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import configured_path, workdir


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ani", type=int, choices=(99, 95))
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=workdir()
        / configured_path("inputs/drep_checkm_fixed252_20260928T212446Z_cgt70_conlt10"),
    )
    parser.add_argument(
        "--threads", type=int, default=int(os.environ.get("THREADS", "8"))
    )
    parser.add_argument(
        "--env-prefix", type=Path, default=workdir() / "envs/morrow_drep"
    )
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    provenance = json.loads((args.input_dir / "provenance.json").read_text())
    if provenance["quality_filter"] != {
        "completeness_greater_than": 70.0,
        "contamination_less_than": 10.0,
    }:
        raise ValueError("Inputs must use completeness >70% and contamination <10%")
    info = args.input_dir / "drep_genomeInfo.csv"
    genomes = [
        Path(s)
        for s in (args.input_dir / "genome_paths.txt").read_text().splitlines()
        if s
    ]
    names = {p.name for p in genomes}
    if len(genomes) != 152 or len(names) != 152 or provenance["eligible"] != 152:
        raise ValueError("Expected 152 unique quality-eligible genomes")
    if {r["genome"] for r in rows(info)} != names:
        raise ValueError("GenomeInfo and input FASTAs do not match")
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    result = (
        workdir() / "results" / f"drep_fixed252_cgt70_conlt10_ani{args.ani}_{stamp}"
    )
    env = os.environ.copy()
    env["PATH"] = str(args.env_prefix / "bin") + os.pathsep + env.get("PATH", "")
    command = [
        str(args.env_prefix / "bin/dRep"),
        "dereplicate",
        str(result),
        "-p",
        str(args.threads),
        "-l",
        "50000",
        "-comp",
        "70",
        "-con",
        "10",
        "-pa",
        "0.90",
        "-sa",
        f"0.{args.ani}",
        "-nc",
        "0.30",
        "--S_algorithm",
        "fastANI",
        "--clusterAlg",
        "average",
        "-comW",
        "1",
        "-conW",
        "5",
        "--genomeInfo",
        str(info),
        "-g",
        *map(str, genomes),
    ]
    if args.dry_run:
        import shlex

        print(shlex.join(command))
        return
    subprocess.run(command, env=env, check=True)
    tables = result / "data_tables"
    for table in ("Bdb", "Cdb", "Sdb"):
        data = rows(tables / f"{table}.csv")
        if len(data) != 152 or {r["genome"] for r in data} != names:
            raise ValueError(f"{table} does not contain all input genomes")
    winners = {r["genome"] for r in rows(tables / "Wdb.csv")}
    representatives = result / "dereplicated_genomes"
    if not winners <= names or winners != {
        p.name for p in representatives.iterdir() if p.is_file()
    }:
        raise ValueError("Representative FASTAs and Wdb disagree")
    clusters = {r["secondary_cluster"] for r in rows(tables / "Cdb.csv")}
    if len(clusters) != len(winners):
        raise ValueError("Cluster and representative counts differ")
    metadata = workdir() / "metadata"
    metadata.mkdir(parents=True, exist_ok=True)
    prefix = f"24_run_drep_draft70_ani{args.ani}_{stamp}"
    summary = {
        "secondary_ani": f"0.{args.ani}",
        "input_genomes": 152,
        "clustered_genomes": 152,
        "scored_genomes": 152,
        "secondary_clusters": len(clusters),
        "representative_genomes": len(winners),
        "quality_min_completeness_exclusive": 70,
        "quality_max_contamination_exclusive": 10,
        "result_directory": str(result),
    }
    with (metadata / f"{prefix}_summary.tsv").open("w") as stream:
        stream.write("metric\tvalue\n")
        for key, value in summary.items():
            stream.write(f"{key}\t{value}\n")
    files = [tables / (name + ".csv") for name in ("Bdb", "Cdb", "Sdb", "Wdb")]
    files += sorted((p for p in representatives.iterdir() if p.is_file()))
    with (metadata / f"{prefix}_sha256.tsv").open("w") as stream:
        stream.write("sha256\tpath\n")
        for path in files:
            stream.write(f"{hashlib.sha256(path.read_bytes()).hexdigest()}\t{path}\n")
    print(result)


if __name__ == "__main__":
    main()
