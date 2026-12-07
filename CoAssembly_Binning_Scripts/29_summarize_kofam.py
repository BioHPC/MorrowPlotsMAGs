#!/usr/bin/env python3
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "config"))
from _study import workdir, configured_path
import csv
import hashlib
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone

REV = workdir()
GENES = REV / configured_path(
    "results/fixed252_cgt70_conlt10/functional_genes_20261013T154353493912Z"
)
KOFAM = GENES / configured_path(
    "kofam_20261014T134303057794713Z/all_152.kofam.detail.tsv"
)
EGGNOG = GENES / "eggnog/all_152.emapper.annotations"
MAPPING = GENES / "gene_to_mag.tsv"
TAG = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
OUT = GENES / f"annotation_audit_{TAG}"
TARGETS = {"K28504", "K10944"}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def table(stream, fields):
    w = csv.writer(stream, delimiter="\t", lineterminator="\n")
    w.writerow(fields)
    return w


def main():
    with MAPPING.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    gene_mag = {r["gene_id"]: r["mag_id"] for r in rows}
    totals = Counter(gene_mag.values())
    if len(rows) != len(gene_mag) or len(gene_mag) != 588414 or len(totals) != 152:
        raise ValueError("Unexpected gene-to-MAG mapping")
    egg_kos = {}
    egg_target_genes = set()
    header = None
    with EGGNOG.open() as stream:
        for line in stream:
            if line.startswith("#query\t"):
                header = line.rstrip("\r\n").lstrip("#").split("\t")
                continue
            if line.startswith("#") or not line.strip():
                continue
            if header is None:
                raise ValueError("Missing eggNOG header")
            values = line.rstrip("\r\n").split("\t")
            if len(values) != len(header):
                raise ValueError("Malformed eggNOG row")
            row = dict(zip(header, values))
            gene = row["query"]
            if gene not in gene_mag or gene in egg_kos:
                raise ValueError(f"Unknown or duplicate eggNOG gene: {gene}")
            kos = {
                x.strip().removeprefix("ko:")
                for x in row["KEGG_ko"].split(",")
                if x.strip() not in {"", "-"}
            }
            egg_kos[gene] = kos
            if kos & TARGETS:
                egg_target_genes.add(gene)
    OUT.mkdir(exist_ok=False)
    accepted = defaultdict(set)
    ko_genes = defaultdict(set)
    target_any = defaultdict(set)
    target_pass = defaultdict(set)
    target_by_gene = defaultdict(set)
    target_pass_by_gene = defaultdict(set)
    reported_genes = set()
    raw_rows = 0
    accepted_rows = 0
    no_threshold_rows = 0
    with (OUT / "kofam_accepted_assignments.tsv").open("w") as passed_stream, (
        OUT / "amoA_pmoA_all_reported_hits.tsv"
    ).open("w") as target_stream, KOFAM.open() as stream:
        columns = [
            "gene_id",
            "mag_id",
            "KO",
            "threshold",
            "score",
            "evalue",
            "definition",
        ]
        passed_writer = table(passed_stream, columns)
        target_writer = table(
            target_stream, columns + ["passes_kofam_threshold", "eggnog_KOs"]
        )
        for line_number, line in enumerate(stream, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = next(csv.reader([line], delimiter="\t"))
            if len(fields) != 7:
                raise ValueError(
                    f"KOfam line {line_number}: expected 7 tab fields, found {len(fields)}"
                )
            flag, gene, ko, threshold, score, evalue, definition = (
                value.strip() for value in fields
            )
            if flag not in {"", "*"} or gene not in gene_mag:
                raise ValueError(f"Unexpected flag/gene at line {line_number}")
            raw_rows += 1
            reported_genes.add(gene)
            passing = flag == "*"
            if threshold in {"", "-", "NA"}:
                no_threshold_rows += 1
                if passing:
                    raise ValueError("Accepted hit has no numeric threshold")
            values = [gene, gene_mag[gene], ko, threshold, score, evalue, definition]
            if passing:
                passed_writer.writerow(values)
                accepted[gene].add(ko)
                ko_genes[ko].add(gene)
                accepted_rows += 1
            if ko in TARGETS:
                target_any[ko].add(gene)
                target_by_gene[gene].add(ko)
                if passing:
                    target_pass[ko].add(gene)
                    target_pass_by_gene[gene].add(ko)
                target_writer.writerow(
                    values
                    + [
                        "YES" if passing else "NO",
                        ",".join(sorted(egg_kos.get(gene, set()))) or "-",
                    ]
                )
    if raw_rows == 0:
        raise ValueError("KOfam output contains no hit records")
    accepted_per_mag = Counter((gene_mag[g] for g in accepted))
    with (OUT / "annotation_summary_by_mag.tsv").open("w") as stream:
        w = table(
            stream,
            [
                "mag_id",
                "total_genes",
                "genes_with_accepted_KO",
                "percent_with_accepted_KO",
            ],
        )
        for mag in sorted(totals):
            n = accepted_per_mag[mag]
            w.writerow([mag, totals[mag], n, f"{100 * n / totals[mag]:.2f}"])
    with (OUT / "kofam_KO_gene_counts.tsv").open("w") as stream:
        w = table(stream, ["KO", "unique_genes"])
        for ko in sorted(ko_genes):
            w.writerow([ko, len(ko_genes[ko])])
    with (OUT / "amoA_pmoA_gene_comparison.tsv").open("w") as stream:
        w = table(
            stream,
            [
                "gene_id",
                "mag_id",
                "eggnog_KOs",
                "kofam_target_KOs_reported",
                "kofam_target_KOs_accepted",
            ],
        )
        for gene in sorted(egg_target_genes | set(target_by_gene)):
            w.writerow(
                [
                    gene,
                    gene_mag[gene],
                    ",".join(sorted(egg_kos.get(gene, set()))) or "-",
                    ",".join(sorted(target_by_gene[gene])) or "-",
                    ",".join(sorted(target_pass_by_gene[gene])) or "-",
                ]
            )
    metrics = {
        "input_genes": len(gene_mag),
        "reported_hit_rows": raw_rows,
        "genes_with_any_reported_hit": len(reported_genes),
        "hit_rows_without_threshold": no_threshold_rows,
        "accepted_hit_rows": accepted_rows,
        "genes_with_accepted_KO": len(accepted),
        "genes_without_accepted_KO": len(gene_mag) - len(accepted),
        "genes_with_multiple_accepted_KOs": sum(
            (len(kos) > 1 for kos in accepted.values())
        ),
        "distinct_accepted_KOs": len(ko_genes),
    }
    for ko in sorted(TARGETS):
        metrics[f"{ko}_reported_genes"] = len(target_any[ko])
        metrics[f"{ko}_accepted_genes"] = len(target_pass[ko])
    with (OUT / "audit_summary.tsv").open("w") as stream:
        w = table(stream, ["metric", "value"])
        for key, value in metrics.items():
            w.writerow([key, value])
    with (OUT / "output_sha256.tsv").open("w") as stream:
        w = table(stream, ["filename", "sha256"])
        for path in sorted(OUT.glob("*.tsv")):
            if path.name != "output_sha256.tsv":
                w.writerow([path.name, sha(path)])
    print(f"OUTPUT_DIRECTORY={OUT}")


if __name__ == "__main__":
    status = 0
    try:
        main()
    except Exception:
        status = 1
        raise
    sys.exit(status)
