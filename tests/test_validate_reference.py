import gzip
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).parents[1] / "bin" / "validate_reference.py"
SPEC = importlib.util.spec_from_file_location("validate_reference", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)
INDEX_SUFFIXES = (".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac")


class ReferenceIndexTests(unittest.TestCase):
    def make_inputs(self, root, suffixes=INDEX_SUFFIXES, prefix=None):
        reference = root / "dmagna_GCA_030254905.1.fa"
        reference.write_text(">chr1\n" + "ACGT" * 25 + "\n>CM058182.1\nACGT\n")
        annotation = root / "annotation.gff3.gz"
        with gzip.open(annotation, "wt") as handle:
            handle.write("##gff-version 3\nchr1\tfixture\tgene\t1\t100\t.\t+\t.\tID=gene1\n")
        index_files = []
        for suffix in suffixes:
            index_file = root / f"{prefix or reference.name}{suffix}"
            index_file.write_bytes(b"index fixture\n")
            index_files.append(index_file)
        return reference, annotation, index_files

    def test_bwa_mem2_index_without_separate_sa_file(self):
        with tempfile.TemporaryDirectory() as directory:
            reference, annotation, index_files = self.make_inputs(Path(directory))
            result = MODULE.validate_reference(reference, annotation, index_files, "CM058182.1")
            self.assertEqual(result["bwa_index_files"], sorted(path.name for path in index_files))
            self.assertEqual(result["contig_lengths"], {"chr1": 100, "CM058182.1": 4})

    def test_each_required_mem2_component_remains_mandatory(self):
        with tempfile.TemporaryDirectory() as directory:
            reference, annotation, index_files = self.make_inputs(Path(directory))
            for missing_file in index_files:
                with self.subTest(missing=missing_file.name):
                    with self.assertRaises(ValueError) as failure:
                        MODULE.validate_reference(reference, annotation,
                            [path for path in index_files if path != missing_file], "CM058182.1")
                    self.assertIn(missing_file.name, str(failure.exception))

    def test_classic_bwa_index_is_not_accepted(self):
        with tempfile.TemporaryDirectory() as directory:
            reference, annotation, index_files = self.make_inputs(
                Path(directory), suffixes=(".amb", ".ann", ".bwt", ".pac", ".sa"))
            with self.assertRaises(ValueError) as failure:
                MODULE.validate_reference(reference, annotation, index_files, "CM058182.1")
            self.assertIn(reference.name + ".0123", str(failure.exception))
            self.assertIn(reference.name + ".bwt.2bit.64", str(failure.exception))

    def test_wrong_reference_prefix_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            reference, annotation, index_files = self.make_inputs(Path(directory), prefix="other.fa")
            with self.assertRaisesRegex(ValueError, "FASTA filename as prefix"):
                MODULE.validate_reference(reference, annotation, index_files, "CM058182.1")

    def test_extra_sa_file_does_not_invalidate_mem2_index(self):
        with tempfile.TemporaryDirectory() as directory:
            reference, annotation, index_files = self.make_inputs(
                Path(directory), suffixes=(*INDEX_SUFFIXES, ".sa"))
            result = MODULE.validate_reference(reference, annotation, index_files, "CM058182.1")
            self.assertIn(reference.name + ".sa", result["bwa_index_files"])

    def test_cli_accepts_cluster_file_set_and_gzipped_annotation(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            reference, annotation, index_files = self.make_inputs(root)
            output = root / "reference_manifest.json"
            result = subprocess.run([
                sys.executable, str(SCRIPT), "--reference", str(reference),
                "--annotation", str(annotation), "--index-files", *map(str, index_files),
                "--mitochondrial-contig", "CM058182.1", "--species-name", "Daphnia magna",
                "--genome-name", "GCA_030254905.1 / UOB_LRV0_1", "--output", str(output),
            ], text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            manifest = json.loads(output.read_text())
            self.assertEqual(manifest["species_name"], "Daphnia magna")
            self.assertEqual(manifest["genome_name"], "GCA_030254905.1 / UOB_LRV0_1")
            self.assertEqual(manifest["bwa_index_files"], sorted(path.name for path in index_files))


if __name__ == "__main__":
    unittest.main()
