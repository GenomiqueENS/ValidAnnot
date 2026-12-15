import csv
import io
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


WORKFLOW_DIR = Path(__file__).resolve().parents[1]
FAKE_SCRIPT = r"""#!/usr/bin/env python3
import os
import sys
from pathlib import Path

args = sys.argv[1:]
def value(flag):
    return args[args.index(flag) + 1]

script = Path(__file__).name
steps = {
    'retrieve_files_from_ensembl_nextflow.py': 'retrieve',
    'modify_ensembl_gff_nextflow.py': 'modify',
    'select_ensembl_fasta_from_gffid_ensembl_nextflow.py': 'fasta',
    'select_ensembl_gtfid_from_ensembl_gffid_nextflow.py': 'gtf',
    'report_annotation_summary.py': 'report',
    'query_ensembl_bioservices_nextflow.py': 'biomart',
}
step = steps[script]
organism = value('--organism') if step == 'report' else value('-o')
version = value('--ensemblversion') if step == 'report' else value('-e')
if organism == 'Bad_' + step:
    sys.exit(1)

if step == 'retrieve':
    outputs = [
        f'results/gff3/{organism}_ens{version}.gff.gz',
        f'results/gtf/{organism}_ens{version}.gtf.gz',
        f'results/dna_fasta/{organism}_ens{version}.fa.gz',
    ]
elif step == 'modify':
    outputs = [value('--output-gff')]
elif step == 'fasta':
    outputs = [value('--output-fasta')]
elif step == 'gtf':
    outputs = [value('--output-gtf')]
elif step == 'report':
    outputs = [value('--output-txt'), value('--output-json')]
else:
    outputs = [f'results/biomart/{organism}_ens{version}.tsv']

for output in outputs:
    path = Path(output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('fixture\n')
"""

SCRIPTS = (
    "retrieve_files_from_ensembl_nextflow.py",
    "modify_ensembl_gff_nextflow.py",
    "select_ensembl_fasta_from_gffid_ensembl_nextflow.py",
    "select_ensembl_gtfid_from_ensembl_gffid_nextflow.py",
    "report_annotation_summary.py",
    "query_ensembl_bioservices_nextflow.py",
)


@unittest.skipUnless(os.environ.get("RUN_NEXTFLOW_TESTS") == "1", "requires Nextflow")
class WorkflowFailureTests(unittest.TestCase):
    def run_workflow(self, species):
        self.assertIsNotNone(shutil.which("nextflow"), "Nextflow is required")
        with tempfile.TemporaryDirectory(prefix="validannot-test-") as directory:
            root = Path(directory)
            scripts = root / "scripts"
            scripts.mkdir()
            for name in SCRIPTS:
                (scripts / name).write_text(FAKE_SCRIPT)

            samples = root / "samples.tsv"
            samples.write_text(
                "organism\tensembl_version\ttype\tchronly\tfilenb\n"
                + "".join(f"{name}\t116\tgeneric\tn\t1\n" for name in species)
            )
            outdir = root / "results"
            command = [
                "nextflow", "run", str(WORKFLOW_DIR / "main.nf"),
                "-profile", "host", "-w", str(root / "work"),
                "--samples_tsv", str(samples), "--scripts_dir", str(scripts),
                "--outdir", str(outdir), "--python", sys.executable,
            ]
            completed = subprocess.run(
                command, cwd=root, text=True, capture_output=True, timeout=300,
            )
            trace_path = outdir / "nf-reports" / "trace.txt"
            self.assertTrue(trace_path.exists(), completed.stdout + completed.stderr)
            trace = list(csv.DictReader(io.StringIO(trace_path.read_text()), delimiter="\t"))
            outputs = [
                (outdir / "reports" / "annotation_summary_Good_species_ens116.txt").exists(),
                (outdir / "dna_fasta" / "sgdb_Good_species_ens116.fa").exists(),
                (outdir / "biomart" / "Good_species_ens116.tsv").exists(),
            ]
            return completed, trace, outputs

    def test_failed_tasks_do_not_stop_other_species(self):
        steps = {
            "retrieve": ("RETRIEVE_ENSEMBL", 4),
            "modify": ("MODIFY_GFF", 3),
            "fasta": ("SELECT_FASTA", 3),
            "gtf": ("SELECT_GTF", 3),
            "report": ("REPORT_ANNOTATION", 3),
            "biomart": ("QUERY_BIOMART", 5),
        }
        completed, trace, outputs = self.run_workflow(
            ["Good_species"] + [f"Bad_{step}" for step in steps]
        )
        self.assertNotEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        self.assertTrue(all(outputs), completed.stdout + completed.stderr)
        for step, (process, attempts) in steps.items():
            with self.subTest(step=step):
                records = [
                    record for record in trace
                    if record["name"] == f"{process} (Bad_{step}_ens116)"
                ]
                self.assertEqual(len(records), attempts)
                self.assertTrue(all(record["status"] == "FAILED" for record in records))

    def test_successful_run_returns_zero(self):
        completed, trace, outputs = self.run_workflow(["Good_species"])
        self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        self.assertTrue(all(outputs))
        self.assertEqual(len(trace), 6)
        self.assertTrue(all(record["status"] == "COMPLETED" for record in trace))


if __name__ == "__main__":
    unittest.main()
