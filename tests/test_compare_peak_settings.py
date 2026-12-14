import importlib.util
import math
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).parents[1] / "bin" / "compare_peak_settings.py"
SPEC = importlib.util.spec_from_file_location("compare_peak_settings", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class ComparePeakSettingsTests(unittest.TestCase):
    def test_both_scores_required_and_boundary_included(self):
        for strength, (p_cutoff, q_cutoff) in MODULE.THRESHOLDS.items():
            record = dict(p=-math.log10(p_cutoff), q=-math.log10(q_cutoff))
            self.assertTrue(MODULE.passes(record, strength))
            self.assertFalse(MODULE.passes(dict(record, p=record["p"] - 0.001), strength))
            self.assertFalse(MODULE.passes(dict(record, q=-1), strength))

    def test_gapped_peak_uses_outer_interval_and_final_scores(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "strong.gappedPeak"
            path.write_text("chr1\t10\t100\tpeak\t42\t.\t0\t0\t0\t2\t1,1\t0,89\t2.4\t5.2\t1.4\n")
            records = MODULE.read_peaks(path)
            self.assertEqual(len(records), 1)
            self.assertEqual((records[0]["start"], records[0]["end"], records[0]["fe"]), (10, 100, 2.4))
            self.assertTrue(MODULE.passes(records[0], "strong"))

    def test_empty_and_malformed_files(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "candidate.broadPeak"
            path.write_text("")
            self.assertEqual(MODULE.read_peaks(path), [])
            path.write_text("chr1\t10\t20\tpeak\t0\t.\tNaN\t5\t2\n")
            with self.assertRaises(ValueError):
                MODULE.read_peaks(path)

    def test_union_merges_overlaps_without_splitting_broad_regions(self):
        records = [dict(chrom="chr1", start=10, end=100), dict(chrom="chr1", start=20, end=50),
                   dict(chrom="chr1", start=200, end=250)]
        self.assertEqual(MODULE.merged_union({("sample", "setting"): records}), [["chr1", 10, 100], ["chr1", 200, 250]])


if __name__ == "__main__":
    unittest.main()
