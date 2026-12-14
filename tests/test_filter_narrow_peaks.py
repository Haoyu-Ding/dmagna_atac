import csv
import importlib.util
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).parents[1] / "bin" / "filter_narrow_peaks.py"
SPEC = importlib.util.spec_from_file_location("filter_narrow_peaks", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def peak(name, p_score, q_score, start=10):
    return f"chr1\t{start}\t{start + 100}\t{name}\t50\t.\t2.5\t{p_score}\t{q_score}\t20\n"


def summit(name, start=10):
    return f"chr1\t{start + 20}\t{start + 21}\t{name}\t42.5\n"


class NarrowPeakTests(unittest.TestCase):
    def run_selection(self, directory, records, strength="both", summits=None, cutoffs=None):
        source = directory / "candidate.narrowPeak"
        source.write_text("".join(records))
        summit_path = directory / "candidate.summits.bed"
        summit_path.write_text(summits if summits is not None else "".join(
            summit(record.split("\t")[3], int(record.split("\t")[1])) for record in records
        ))
        output = directory / "selected"
        MODULE.select_peaks(source, summit_path, output, strength, *(cutoffs or (1e-4, 1e-5, 0.1, 0.05)))
        return output

    def test_and_boundaries_nested_sets_coordinates_and_matching_summits(self):
        records = [peak("weak_boundary", 4, 1),
                   peak("strong_boundary", 5, -math.log10(0.05), start=200),
                   peak("p_only", 6, 0.9), peak("q_only", 3.9, 3),
                   peak("strong_p_only", 5.1, 1.2), peak("strong_q_only", 4.9, 2),
                   peak("unavailable_q", 10, -1), peak("unavailable_p", -1, 10)]
        with tempfile.TemporaryDirectory() as temporary:
            output = self.run_selection(Path(temporary), records)
            expected_weak = [records[index] for index in (0, 1, 4, 5)]
            self.assertEqual((output / "weak.narrowPeak").read_text(), "".join(expected_weak))
            self.assertEqual((output / "strong.narrowPeak").read_text(), records[1])
            self.assertEqual((output / "strong.summits.bed").read_text(), summit("strong_boundary", 200))
            self.assertEqual(set((output / "strong.narrowPeak").read_text().splitlines()) -
                             set((output / "weak.narrowPeak").read_text().splitlines()), set())
            with (output / "pq_filter_metrics.tsv").open() as handle:
                metrics = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["retained_peaks"] for row in metrics], ["4", "1"])
            for row in metrics:
                self.assertEqual(int(row["candidate_peaks"]), int(row["retained_peaks"]) + int(row["removed_peaks"]))

    def test_empty_and_no_retained_peaks_produce_valid_empty_outputs(self):
        for records in ([], [peak("fails", 0, 0)]):
            with self.subTest(records=records), tempfile.TemporaryDirectory() as temporary:
                output = self.run_selection(Path(temporary), records)
                for level in ("weak", "strong"):
                    self.assertEqual((output / f"{level}.narrowPeak").read_text(), "")
                    self.assertEqual((output / f"{level}.summits.bed").read_text(), "")

    def test_single_strength_and_custom_thresholds(self):
        for strength in ("weak", "strong"):
            with self.subTest(strength=strength), tempfile.TemporaryDirectory() as temporary:
                output = self.run_selection(Path(temporary), [peak("custom", 3, 2)], strength,
                                            cutoffs=(0.01, 0.001, 0.2, 0.1))
                self.assertIn("custom", (output / f"{strength}.narrowPeak").read_text())
                other = "weak" if strength == "strong" else "strong"
                self.assertFalse((output / f"{other}.narrowPeak").exists())

    def test_rejects_missing_or_inconsistent_retained_summits(self):
        for summits in ("", "chr1\t40\t41\tretained\t1\n", "chr2\t30\t31\tretained\t1\n"):
            with self.subTest(summits=summits), tempfile.TemporaryDirectory() as temporary:
                with self.assertRaises(ValueError):
                    self.run_selection(Path(temporary), [peak("retained", 6, 2)], summits=summits)

    def test_rejects_invalid_scores_records_and_thresholds(self):
        cases = ["chr1\t1\t2\n", peak("nan", "nan", 2), peak("infinite", 6, "inf"),
                 peak("negative_start", 6, 2, -1), peak("offset", 6, 2).replace("\t20\n", "\t100\n"),
                 peak("duplicate", 6, 2) * 2]
        for record in cases:
            with self.subTest(record=record), tempfile.TemporaryDirectory() as temporary:
                with self.assertRaises(ValueError):
                    self.run_selection(Path(temporary), [record], summits="")
        for cutoffs in ((0, 1e-5, 0.1, 0.05), (1e-4, 1e-3, 0.1, 0.05), (1e-4, 1e-5, 0.1, 0.2)):
            with self.subTest(cutoffs=cutoffs), tempfile.TemporaryDirectory() as temporary:
                with self.assertRaises(ValueError):
                    self.run_selection(Path(temporary), [], cutoffs=cutoffs)

    def test_cli_with_default_thresholds(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            source, summits, output = directory / "input.narrowPeak", directory / "summits.bed", directory / "output"
            source.write_text(peak("weak", 4, 1) + peak("strong", 5, 1.30103))
            summits.write_text(summit("weak") + summit("strong"))
            result = subprocess.run([sys.executable, str(SCRIPT), "--peaks", str(source),
                                     "--summits", str(summits), "--output", str(output)],
                                    capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual((output / "strong.narrowPeak").read_text(), peak("strong", 5, 1.30103))


if __name__ == "__main__":
    unittest.main()
