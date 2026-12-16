import importlib.util
from pathlib import Path
import tempfile
import unittest
import zipfile


SCRIPT = Path(__file__).parents[1] / "bin" / "make_multiqc_config.py"
SPEC = importlib.util.spec_from_file_location("make_multiqc_config", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def fastqc(directory, filename):
    directory.mkdir(parents=True, exist_ok=True)
    stem = filename.removesuffix(".fastq.gz")
    path = directory / f"{stem}_fastqc.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr(f"{stem}_fastqc/fastqc_data.txt", f"##FastQC\t0.12.1\nFilename\t{filename}\n"
                         ">>Adapter Content\tfail\n#Position\tNextera Transposase Sequence\n1\t0.0\n140\t68.0\n>>END_MODULE\n")
    return path


class MultiqcLabelTests(unittest.TestCase):
    def test_preserves_both_stages_and_mates(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for mate in ("R1", "R2"):
                fastqc(root / "control_r4.raw_fastqc", f"instrument_L001_{mate}_001.fastq.gz")
                fastqc(root / "control_r4.trimmed_fastqc", f"control_r4.trimmed.{mate}.fastq.gz")
            reports = MODULE.collect_fastqc_reports(root)
            self.assertEqual({row["label"] for row in reports}, {
                f"control_r4 | {stage} | {mate}" for stage in ("raw", "trimmed") for mate in ("R1", "R2")})
            config = MODULE.make_config(reports, {"fn_clean_exts": [".gz", ".fastq", ".trim", ".flagstat"]})
            self.assertEqual(config["fn_clean_exts"], [".gz", ".fastq", ".flagstat"])
            self.assertEqual(config["sample_names_replace"]["control_r4.trimmed.R1"], "control_r4 | trimmed | R1")
            self.assertEqual(config["sample_names_replace"]["control_r4.trimmed.R2"], "control_r4 | trimmed | R2")
            self.assertEqual(set(config), {"fn_clean_exts", "sample_names_replace",
                                           "sample_names_replace_exact", "table_sample_merge"})

    def test_staged_directory_symlinks_are_traversed(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            original = root / "work" / "sample.trimmed_fastqc"
            fastqc(original, "sample.trimmed.R1.fastq.gz")
            staged = root / "staged"
            staged.mkdir()
            (staged / original.name).symlink_to(original, target_is_directory=True)
            reports = MODULE.collect_fastqc_reports(staged)
            self.assertEqual([row["label"] for row in reports], ["sample | trimmed | R1"])

    def test_multiple_lanes_keep_distinct_names(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for lane in ("L001", "L002"):
                fastqc(root / "sample.raw_fastqc", f"instrument_{lane}_R1_001.fastq.gz")
            reports = MODULE.collect_fastqc_reports(root)
            self.assertEqual(len({row["label"] for row in reports}), 2)
            self.assertTrue(all(row["label"].startswith("sample | raw | R1 | ") for row in reports))

    def test_ambiguous_filenames_are_rejected(self):
        reports = [{"filename": "same_R1.fastq.gz", "stem": "same_R1", "label": label}
                   for label in ("sample1 | raw | R1", "sample2 | raw | R1")]
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            MODULE.make_config(reports, {"fn_clean_exts": [".trim"]})

    def test_missing_reports_or_mate_are_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            with self.assertRaisesRegex(ValueError, "No raw/trimmed"):
                MODULE.collect_fastqc_reports(root)
            fastqc(root / "sample.raw_fastqc", "unknown.fastq.gz")
            with self.assertRaisesRegex(ValueError, "Cannot identify R1/R2"):
                MODULE.collect_fastqc_reports(root)


if __name__ == "__main__":
    unittest.main()
