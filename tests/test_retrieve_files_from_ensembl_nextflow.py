import logging
import sys
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import retrieve_files_from_ensembl_nextflow as retrieve


class SelectRemoteFileTests(unittest.TestCase):
    def select(self, names, file_type, version="116"):
        return retrieve.select_remote_file(
            names, f"{version}.{file_type}.gz", "pub/release-116",
            "Caenorhabditis_elegans", file_type,
        )

    def test_selects_alternative_annotation_version(self):
        for file_type in ("gff3", "gtf"):
            with self.subTest(file_type=file_type):
                full = f"Caenorhabditis_elegans.WBcel235.63.{file_type}.gz"
                files = [
                    full,
                    f"Caenorhabditis_elegans.WBcel235.63.chromosome.1.{file_type}.gz",
                    f"Caenorhabditis_elegans.WBcel235.63.primary_assembly.1.{file_type}.gz",
                ]
                with self.assertLogs(level=logging.WARNING) as logs:
                    self.assertEqual(self.select(files, file_type), full)
                self.assertIn(full, logs.output[0])

    def test_exact_release_match_is_preferred(self):
        files = [
            "Caenorhabditis_elegans.WBcel235.63.gff3.gz",
            "Caenorhabditis_elegans.WBcel235.116.gff3.gz",
        ]
        self.assertEqual(self.select(files, "gff3"), files[1])

    def test_ambiguous_alternatives_fail(self):
        files = [
            "Caenorhabditis_elegans.WBcel235.63.gff3.gz",
            "Caenorhabditis_elegans.WBcel235.64.gff3.gz",
        ]
        with self.assertRaisesRegex(RuntimeError, "Multiple full annotation candidates"):
            self.select(files, "gff3")

    def test_partial_or_other_organism_is_not_selected(self):
        files = [
            "Caenorhabditis_elegans.WBcel235.63.chromosome.1.gff3.gz",
            "Caenorhabditis_elegans.WBcel235.63.primary_assembly.2.gff3.gz",
            "Other_species.WBcel235.63.gff3.gz",
        ]
        with self.assertRaises(FileNotFoundError):
            self.select(files, "gff3")

    def test_fasta_does_not_use_annotation_fallback(self):
        with self.assertRaises(FileNotFoundError):
            retrieve.select_remote_file(
                ["Caenorhabditis_elegans.WBcel235.63.fa.gz"],
                ".dna.toplevel.fa.gz", "remote", "Caenorhabditis_elegans", "dna_fasta",
            )

    def test_retrieve_uses_release_directory_and_preserves_output_name(self):
        for file_type in ("gff3", "gtf"):
            with self.subTest(file_type=file_type):
                remote = f"Caenorhabditis_elegans.WBcel235.63.{file_type}.gz"
                destination = f"results/Caenorhabditis_elegans_ens116.{file_type}"
                ftp = Mock()
                ftp.pwd.return_value = "/"
                with patch.object(retrieve, "list_remote_files", return_value=[remote]), \
                        patch("builtins.print") as output, self.assertLogs(level="WARNING"):
                    result = retrieve.retrieve_resource(
                        ftp, "Caenorhabditis_elegans", "116", "generic", file_type,
                        destination, dry_run=True,
                    )
                self.assertEqual(result, destination)
                ftp.cwd.assert_any_call(f"pub/release-116/{file_type}/caenorhabditis_elegans")
                output.assert_called_once_with(f"{remote}\t{destination}")


if __name__ == "__main__":
    unittest.main()
