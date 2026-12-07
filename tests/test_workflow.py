"""Small synthetic checks of filtering, file handoffs and abundance calculations.

The mock dRep executable tests table compatibility; it does not test ANI estimation.
Run: python -m unittest discover -s tests -v
"""

import csv
import hashlib
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS / "config"))


def load(name):
    spec = importlib.util.spec_from_file_location(
        name.replace(".", "_"), SCRIPTS / name
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_table(path, fields, rows, delimiter="\t"):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class WorkflowTests(unittest.TestCase):
    def test_length_weighted_coverage_and_duplicate_rejection(self):
        module = load("CoAssembly_Binning_Scripts/20_aggregate_mag_abundance.py")
        header = "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n"
        rows = "c1\t1\t100\t2\t50\t50\t2\t30\t40\nc2\t1\t300\t6\t300\t100\t4\t30\t40\n"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "coverage.tsv"
            path.write_text(header + rows)
            result, count = module.parse_coverage(
                path, {"c1": ("MAG", 100), "c2": ("MAG", 300)}, {"MAG": None}
            )
            self.assertEqual(count, 2)
            self.assertEqual(sum(result["MAG"]["depth_terms"]) / 400, 3.5)
            self.assertEqual(100 * result["MAG"]["covered"] / 400, 87.5)
            path.write_text(header + rows + rows.splitlines()[0] + "\n")
            with self.assertRaises(ValueError):
                module.parse_coverage(
                    path, {"c1": ("MAG", 100), "c2": ("MAG", 300)}, {"MAG": None}
                )

    def test_filter_drep_export_and_reference_handoff(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            checkm = root / "results/checkm_test"
            bins = checkm / "input_mags"
            bins.mkdir(parents=True)
            qa, manifest = [], []
            for i in range(252):
                name = f"CCC_Control.mag{i:03d}"
                fasta = bins / f"{name}.fa"
                fasta.write_text(
                    f">{name}_contig description with spaces\n" + "ACGT" * 32 + "\n"
                )
                comp, con = (80, 2) if i < 152 else (50, 2)
                if i == 152:
                    comp, con = 70, 2
                if i == 153:
                    comp, con = 80, 10
                qa.append(
                    {
                        "Bin Id": name,
                        "Completeness": comp,
                        "Contamination": con,
                        "Strain heterogeneity": 0,
                        "Genome size (bp)": 128,
                        "N50 (contigs)": 128,
                    }
                )
                manifest.append(
                    {
                        "group": "CCC_Control",
                        "bin_id": name,
                        "source_path": str(fasta),
                        "sha256": hashlib.sha256(fasta.read_bytes()).hexdigest(),
                    }
                )
            write_table(checkm / "qa_summary.tsv", list(qa[0]), qa)
            write_table(checkm / "bin_manifest.tsv", list(manifest[0]), manifest)
            env = dict(os.environ, MORROW_WORKDIR=str(root))

            def run(script, *args):
                subprocess.run(
                    [sys.executable, str(SCRIPTS / script), *map(str, args)],
                    env=env,
                    check=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )

            run("CoAssembly_Binning_Scripts/12_prepare_drep_inputs.py", "--checkm-run", checkm)
            inputs = root / "inputs/drep_checkm_test_cgt70_conlt10"
            eligible = read_table(inputs / "eligible_mags.tsv")
            self.assertEqual(len(eligible), 152)
            self.assertNotIn("CCC_Control.mag152", {r["mag_id"] for r in eligible})
            self.assertNotIn("CCC_Control.mag153", {r["mag_id"] for r in eligible})
            tool = root / "mock_env/bin/dRep"
            tool.parent.mkdir(parents=True)
            tool.write_text(f"#!{sys.executable}\n" + """import csv, shutil, sys
from pathlib import Path
a=sys.argv
out=Path(a[2]); tables=out/'data_tables'; tables.mkdir(parents=True)
reps=out/'dereplicated_genomes'; reps.mkdir()
genomes=[Path(s) for s in a[a.index('-g')+1:]]
n=126 if a[a.index('-sa')+1]=='0.99' else 87
for table, fields in [('Bdb',['genome']),('Cdb',['genome','secondary_cluster']),('Sdb',['genome','score']),('Wdb',['genome','cluster','score'])]:
    with (tables/(table+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for i,p in enumerate(genomes):
            r={'genome':p.name,'secondary_cluster':str(i%n),'cluster':str(i%n),'score':152-i}
            if table!='Wdb' or i<n:w.writerow({k:r[k] for k in fields})
for p in genomes[:n]:shutil.copyfile(p,reps/p.name)
""")
            tool.chmod(0o755)
            for ani in (99, 95):
                run(
                    "CoAssembly_Binning_Scripts/13_drep.py",
                    ani,
                    "--input-dir",
                    inputs,
                    "--env-prefix",
                    tool.parent.parent,
                )
            run("CoAssembly_Binning_Scripts/14_export_drep.py", "--input-dir", inputs)
            export = root / "deliverables/fixed252_cgt70_conlt10"
            self.assertEqual(len(read_table(export / "ani99/representatives.tsv")), 126)
            self.assertEqual(len(read_table(export / "ani95/representatives.tsv")), 87)
            self.assertEqual(
                len(
                    read_table(
                        export / "ani99/original_mag_to_ani99_representative.tsv"
                    )
                ),
                252,
            )
            run("CoAssembly_Binning_Scripts/16_build_mapping_reference.py", "--expected", 126)
            reference = root / "results/fixed252_cgt70_conlt10/mapping_reference_ani99"
            contigs = read_table(reference / "contig_to_mag.tsv")
            self.assertEqual(len(contigs), 126)
            self.assertEqual(sum(int(r["length_bp"]) for r in contigs), 126 * 128)
            self.assertEqual(len({r["reference_contig_id"] for r in contigs}), 126)

    def test_group_rpkm_includes_zeros_and_leaves_references_unassessed(self):
        module = load("Figure_Scripts/17_figure3_group_rpkm.py")
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            data = []
            for mag in module.TIPS:
                if mag.startswith("REF_"):
                    continue
                for group, numbers in module.GROUPS.items():
                    for number in numbers:
                        data.append(
                            {
                                "mag_id": mag,
                                "sample": f"MS{number}",
                                "sample_group": group,
                                module.FIELD: 3 if number == 1 else 0,
                            }
                        )
            source = tmp / "coverage.tsv"
            write_table(source, list(data[0]), data)
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPTS / "Figure_Scripts/17_figure3_group_rpkm.py"),
                    "--coverage",
                    str(source),
                    "--out",
                    str(tmp / "out"),
                ],
                check=True,
                stdout=subprocess.PIPE,
                text=True,
            )
            rows = read_table(tmp / "out/Figure3_mean_RPKM_by_group.tsv")
            for row in rows:
                if row["tree_tip"].startswith("REF_"):
                    self.assertEqual(row["CCC_Control"], "NA")
                else:
                    self.assertEqual(float(row["CCC_Control"]), 1)
                    self.assertEqual(float(row["CCC_IF"]), 0)
            self.assertEqual(len(rows), 31)


if __name__ == "__main__":
    unittest.main()
