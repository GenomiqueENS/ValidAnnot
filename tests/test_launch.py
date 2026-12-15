import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


SOURCE_DIR = Path(__file__).resolve().parents[1]


class LaunchTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="validannot-launch-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / "directory with spaces"
        self.root.mkdir()
        shutil.copy(SOURCE_DIR / "launch.sh", self.root)
        shutil.copy(SOURCE_DIR / "launch.config", self.root)
        (self.root / "nextflow").mkdir()
        (self.root / "nextflow" / "main.nf").touch()
        self.samples = self.root / "samples.tsv"
        self.samples.write_text("organism\tensembl_version\n")
        self.work = self.root / "travail"
        self.outdir = self.root / "resultats"
        self.env = os.environ.copy()
        self.env["NEXTFLOW_BIN"] = "/bin/echo"

    def launch(self, *args):
        return subprocess.run(
            ["bash", str(self.root / "launch.sh"), *map(str, args)],
            text=True, capture_output=True, env=self.env,
        )

    def test_passes_paths_and_options_to_nextflow(self):
        result = self.launch(self.work, self.samples, self.outdir, "-resume")
        self.assertEqual(result.returncode, 0, result.stderr)
        for expected in (
            str(self.root / "launch.config"),
            str(self.root / "nextflow" / "main.nf"),
            str(self.work / "work"),
            str(self.samples),
            str(self.outdir),
            "-resume",
        ):
            self.assertIn(expected, result.stdout)
        self.assertTrue(self.work.is_dir())
        self.assertFalse(self.outdir.exists())

    def test_rejects_missing_input_and_relative_paths(self):
        missing = self.launch(self.work, self.root / "absent.tsv", self.outdir)
        self.assertNotEqual(missing.returncode, 0)
        self.assertIn("not found", missing.stderr)
        relative = self.launch("work", self.samples, self.outdir)
        self.assertEqual(relative.returncode, 2)
        self.assertIn("not absolute", relative.stderr)
        self.assertFalse(self.work.exists())


if __name__ == "__main__":
    unittest.main()
