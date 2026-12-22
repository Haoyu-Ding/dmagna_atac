import csv
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pysam


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).parents[1] / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


FILTER = load_script("make_filtering_report")
FRAGMENT = load_script("make_fragment_qc")


def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def metrics(root, sample, seen, retained):
    path = root / f"{sample}.filter_metrics.tsv"
    path.write_text(f"metric\tvalue\npairs_seen\t{seen}\npairs_retained\t{retained}\n")
    return str(path)


def filtering_sample(root, sample, seen=10, retained=6):
    path = root / f"{sample}.filter_steps.tsv"
    FILTER.write_table(path, ["order", "step", "status", "input_pairs", "removed_pairs", "remaining_pairs",
                              "removed_pct_of_input", "retained_pct_of_initial", "criterion"], [
        [1, "unmapped", "applied", seen, seen - retained, retained, "0", "0", "unmapped"],
        [2, "blacklist", "not_applied", retained, "NA", retained, "NA", "0", "no blacklist supplied"],
    ])
    return {"sample_id": sample, "steps": str(path), "metrics": metrics(root, sample, seen, retained)}


def fragment_sample(root, sample, fragments, peaks):
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [
        {"SN": "chr1", "LN": 10000}, {"SN": "chr2", "LN": 10000}]})
    path = root / f"{sample}.filtered.bam"
    with pysam.AlignmentFile(path, "wb", header=header) as output:
        for index, (chromosome, start, length) in enumerate(fragments):
            for flag, position, mate, template in [(99, start, start + length - 25, length),
                                                   (147, start + length - 25, start, -length)]:
                read = pysam.AlignedSegment(header)
                read.query_name = f"pair_{index}"
                read.flag = flag
                read.reference_id = chromosome
                read.reference_start = position
                read.next_reference_id = chromosome
                read.next_reference_start = mate
                read.template_length = template
                read.mapping_quality = 60
                read.cigarstring = "25M"
                read.query_sequence = "A" * 25
                output.write(read)
    peak_path = root / f"{sample}.strong.narrowPeak"
    peak_path.write_text("".join(f"chr1\t{start}\t{end}\n" for start, end in peaks))
    return {"sample_id": sample, "bam": str(path),
            "metrics": metrics(root, sample, len(fragments), len(fragments)), "peaks": str(peak_path)}


class FilteringReportTests(unittest.TestCase):
    def test_sequential_tables_and_zero_input(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            samples = [filtering_sample(root, "alpha"), filtering_sample(root, "empty", 0, 0)]
            FILTER.make_report({"samples": samples, "settings": {"adapter_r1": "ACGT"}}, root / "report")
            remaining = table(root / "report/remaining_pairs.tsv")
            self.assertEqual(remaining[-1]["alpha"], "12")
            self.assertEqual(remaining[-2]["alpha"], "60.00")
            self.assertEqual(remaining[-2]["empty"], "NA")
            self.assertEqual(table(root / "report/removed_pairs.tsv")[-1]["alpha"], "NA")
            self.assertTrue((root / "report/filtering_summary.pdf").stat().st_size > 1000)
            self.assertTrue((root / "report/sequential_filtering.png").exists())

    def test_invalid_sequential_counts_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample = filtering_sample(root, "alpha")
            Path(sample["metrics"]).write_text("metric\tvalue\npairs_seen\t11\npairs_retained\t6\n")
            with self.assertRaisesRegex(ValueError, "Broken sequential counts"):
                FILTER.load_samples([sample])

    def test_many_samples_are_paginated(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            samples = [filtering_sample(root, f"sample_{index}") for index in range(7)]
            FILTER.make_report({"samples": samples}, root / "report")
            self.assertEqual(len(list((root / "report").glob("*.png"))), 4)
            self.assertEqual(table(root / "report/remaining_pairs.tsv")[0]["sample_6"], "10")


class FragmentReportTests(unittest.TestCase):
    def test_union_and_half_open_overlap(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = root / "first.bed"
            second = root / "second.bed"
            first.write_text("chr1\t100\t150\nchr1\t140\t200\n")
            second.write_text("chr1\t300\t350\n")
            lookup, count = FRAGMENT.region_lookup(FRAGMENT.merge_peaks([first, second]))
            self.assertEqual(count, 2)
            self.assertEqual(list(FRAGMENT.hits(lookup, "chr1", 200, 300)), [])
            self.assertEqual(list(FRAGMENT.hits(lookup, "chr1", 150, 350)), [0, 1])

    def test_one_fragment_can_count_in_two_regions_but_once_in_frip(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            samples = [
                fragment_sample(root, "alpha", [(0, 100, 100), (0, 260, 200), (1, 0, 100), (0, 120, 50)], [(100, 200)]),
                fragment_sample(root, "beta", [(0, 200, 100), (0, 150, 200)], [(300, 350)]),
            ]
            FRAGMENT.make_report({"samples": samples}, root / "report")
            summary = table(root / "report/bam_quality_summary.tsv")
            self.assertEqual(float(summary[0]["frip_union_strong_pct"]), 75)
            self.assertEqual(float(summary[1]["frip_union_strong_pct"]), 50)
            matrix = table(root / "report/union_strong_fragment_counts.tsv")
            self.assertEqual([row["beta"] for row in matrix], ["1", "1"])
            lengths = table(root / "report/fragment_length_counts.tsv")
            self.assertEqual(sum(int(row["alpha"]) for row in lengths), 4)
            self.assertEqual(table(root / "report/peak_count_correlations.tsv")[1]["beta"], "NA")
            self.assertTrue((root / "report/filtered_bam_qc.png").stat().st_size > 1000)

    def test_missing_peak_mode_zero_fragments_and_single_sample(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample = fragment_sample(root, "empty", [], [])
            sample["peaks"] = None
            FRAGMENT.make_report({"samples": [sample]}, root / "report")
            summary = table(root / "report/bam_quality_summary.tsv")[0]
            self.assertEqual(summary["frip_union_strong_pct"], "NA")
            self.assertEqual(table(root / "report/pca_coordinates.tsv")[0]["PC1"], "NA")
            metadata = json.loads((root / "report/analysis_metadata.json").read_text())
            self.assertEqual(metadata["zero_fragment_samples"], ["empty"])
            self.assertIn("not requested", metadata["peak_unavailable_reason"])

    def test_empty_requested_peaks_are_unavailable_not_zero_frip(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample = fragment_sample(root, "alpha", [(0, 100, 100)], [])
            FRAGMENT.make_report({"samples": [sample]}, root / "report")
            self.assertEqual(table(root / "report/bam_quality_summary.tsv")[0]["frip_union_strong_pct"], "NA")

    def test_bam_metric_mismatch_and_missing_requested_peaks_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample = fragment_sample(root, "alpha", [(0, 100, 100)], [(100, 200)])
            Path(sample["metrics"]).write_text("metric\tvalue\npairs_seen\t2\npairs_retained\t2\n")
            with self.assertRaisesRegex(ValueError, "disagree"):
                FRAGMENT.make_report({"samples": [sample]}, root / "report")
            Path(sample["peaks"]).unlink()
            with self.assertRaises(FileNotFoundError):
                FRAGMENT.make_report({"samples": [sample]}, root / "report")

    def test_partially_supplied_peak_sets_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = fragment_sample(root, "alpha", [(0, 100, 100)], [(100, 200)])
            second = fragment_sample(root, "beta", [(0, 100, 100)], [(100, 200)])
            second["peaks"] = None
            with self.assertRaisesRegex(ValueError, "every sample"):
                FRAGMENT.make_report({"samples": [first, second]}, root / "report")

    def test_cpm_denominator_and_pca_use_total_fragments(self):
        matrix = np.array([[3, 0, 2], [0, 2, 1], [1, 1, 1]])
        depth = np.array([8, 4, 5])
        correlations, coordinates, explained, reason = FRAGMENT.sample_similarity(matrix, depth)
        transformed = np.log2(1 + matrix * 1e6 / depth)
        np.testing.assert_allclose(correlations, np.corrcoef(transformed.T))
        centered = transformed - transformed.mean(axis=1, keepdims=True)
        np.testing.assert_allclose(coordinates @ coordinates.T, centered.T @ centered, atol=1e-8)
        self.assertAlmostEqual(sum(explained), 1)
        self.assertIsNone(reason)

    def test_pca_degenerate_cases(self):
        for matrix, depth, message in [
            (np.array([[1], [2]]), np.array([3]), "at least two"),
            (np.ones((2, 2)), np.array([2, 2]), "no between-sample"),
            (np.array([[1, 0], [2, 0]]), np.array([3, 0]), "zero fragments"),
        ]:
            with self.subTest(message=message):
                correlations, coordinates, explained, reason = FRAGMENT.sample_similarity(matrix, depth)
                self.assertIsNone(coordinates)
                self.assertIn(message, reason)


@unittest.skipUnless(os.environ.get("ATAC_NEXTFLOW_JAR"), "Set ATAC_NEXTFLOW_JAR to run Nextflow staging checks")
class NextflowReportTests(unittest.TestCase):
    def test_report_processes_stage_single_and_multiple_samples(self):
        repository = Path(__file__).parents[1]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            samples = []
            for name, fragments in [("alpha", [(0, 100, 100), (0, 300, 100)]),
                                    ("beta", [(0, 100, 100)])]:
                sample = filtering_sample(root, name, len(fragments), len(fragments))
                sample.update(fragment_sample(root, name, fragments, [(100, 200), (300, 400)]))
                peak_dir = root / f"{name}.narrow.both.pq.peak_results"
                peak_dir.mkdir()
                Path(sample["peaks"]).rename(peak_dir / "strong.narrowPeak")
                sample["peaks"] = str(peak_dir / "strong.narrowPeak")
                samples.append(sample)
            for count, mode, strength in [(2, "narrow", "both"), (1, "narrow", "strong"),
                                           (1, "broad", "both"), (1, "narrow", "weak")]:
                with self.subTest(count=count, mode=mode, strength=strength):
                    fixture = root / "manifest.json"
                    fixture.write_text(json.dumps({"samples": samples[:count]}))
                    run_dir = root / f"run_{count}_{mode}_{strength}"
                    run_dir.mkdir()
                    environment = dict(os.environ)
                    environment["PATH"] = str(Path(sys.executable).parent) + os.pathsep + environment["PATH"]
                    environment["NXF_HOME"] = str(root / "nxf_home")
                    command = [os.environ.get("ATAC_JAVA", "java"), "-jar", os.environ["ATAC_NEXTFLOW_JAR"],
                               "-log", str(run_dir / "nextflow.log"), "run", str(repository / "tests/report_smoke.nf"),
                               "-offline", "-ansi-log", "false", "-c", str(repository / "nextflow.config"),
                               "--manifest", str(fixture), "--outdir", str(run_dir / "results"),
                               "--peak_mode", mode, "--peak_strength", strength]
                    result = subprocess.run(command, cwd=run_dir, env=environment, capture_output=True, text=True, timeout=120)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertTrue((run_dir / "results/qc/filtering/filtering_summary.pdf").exists())
                    metadata = json.loads((run_dir / "results/qc/fragment_qc/analysis_metadata.json").read_text())
                    self.assertEqual(metadata["samples"], [sample["sample_id"] for sample in samples[:count]])
                    self.assertEqual(metadata["peak_unavailable_reason"] is None, mode == "narrow" and strength != "weak")


if __name__ == "__main__":
    unittest.main()
