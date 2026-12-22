import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pysam

sys.path.insert(0, str(Path(__file__).parents[1] / "bin"))
import make_fragment_qc
import make_library_qc
import make_tss_qc


def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fixture(root, name, starts=(496, 696), prefilter=True):
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [
        {"SN": "chr1", "LN": 10000}, {"SN": "chrM", "LN": 10000}]})
    unsorted = root / f"{name}.unsorted.bam"
    with pysam.AlignmentFile(unsorted, "wb", header=header) as output:
        for index, start in enumerate(starts):
            for flag, position, mate, length in [(99, start, start + 75, 100), (147, start + 75, start, -100)]:
                read = pysam.AlignedSegment(header)
                read.query_name = f"pair_{index}"
                read.flag = flag
                read.reference_id = read.next_reference_id = 0
                read.reference_start, read.next_reference_start = position, mate
                read.template_length = length
                read.mapping_quality = 60
                read.cigarstring = "25M"
                read.query_sequence = "A" * 25
                output.write(read)
    bam = root / f"{name}.filtered.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    metrics = root / f"{name}.filter_metrics.tsv"
    text = f"metric\tvalue\npairs_retained\t{len(starts)}\n"
    if prefilter:
        text += "prefilter_complete_mapped_pairs\t10\nprefilter_mitochondrial_pairs\t2\n"
    metrics.write_text(text)
    peaks = root / f"{name}.narrow.both.pq.peak_results"
    peaks.mkdir()
    (peaks / "strong.narrowPeak").write_text("chr1\t480\t610\nchr1\t680\t810\n")
    return {"sample_id": name, "bam": str(bam), "metrics": str(metrics), "peaks": str(peaks / "strong.narrowPeak")}


def annotation(root):
    path = root / "genes.gff3"
    path.write_text("##gff-version 3\n"
                    "chr1\tfixture\tgene\t501\t600\t.\t+\t.\tID=plus\n"
                    "chr1\tfixture\tgene\t601\t701\t.\t-\t.\tID=minus\n"
                    "chr1\tfixture\tgene\t501\t650\t.\t+\t.\tID=duplicate\n"
                    "chr1\tfixture\tgene\t1\t50\t.\t+\t.\tID=edge\n"
                    "chrM\tfixture\tgene\t501\t600\t.\t+\t.\tID=mito\n")
    return path


class TSSQCTests(unittest.TestCase):
    def test_insertion_shift_coordinates(self):
        read = pysam.AlignedSegment()
        read.reference_start = 100
        read.cigarstring = "10S25M"
        self.assertEqual(make_tss_qc.insertion_site(read), 104)
        read.is_reverse = True
        self.assertEqual(make_tss_qc.insertion_site(read), 120)

    def test_stranded_aggregation_includes_both_window_boundaries(self):
        cuts = np.array([90, 98, 100, 110, 111])
        plus = make_tss_qc.aggregate_cuts(cuts, [(100, "+")], 10)
        minus = make_tss_qc.aggregate_cuts(cuts, [(100, "-")], 10)
        np.testing.assert_array_equal(plus, minus[::-1])
        self.assertEqual(plus.sum(), 4)
        self.assertEqual((plus[0], plus[-1], plus[8], plus[10]), (1, 1, 1, 1))

    def test_score_uses_unsmoothed_center_mean_and_zero_background_is_undefined(self):
        profile = np.ones(201, dtype=int)
        profile[95:106] = 3
        score, background, center, normalized = make_tss_qc.score_profile(profile, 100, 10, 5)
        self.assertEqual((score, background, center), (3, 1, 3))
        self.assertEqual(normalized[100], 3)
        score, background, center, normalized = make_tss_qc.score_profile(np.zeros(201), 100, 10, 5)
        self.assertIsNone(score)
        self.assertTrue(np.isnan(normalized).all())

    def test_common_tss_deduplicates_excludes_edges_mito_and_honors_strands(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample = fixture(root, "alpha")
            make_tss_qc.prepare_regions(annotation(root), Path(sample["bam"]), root / "regions", "chrM", 100, 10, 5)
            lines = (root / "regions/tss.bed").read_text().splitlines()
            self.assertEqual([line.split("\t")[1] for line in lines], ["500", "700"])
            metadata = json.loads((root / "regions/regions_metadata.json").read_text())
            self.assertEqual(metadata["eligible_tss"], 2)
            self.assertEqual(set(metadata["excluded_gene_rows"].values()), {1})
            make_tss_qc.sample_metrics("alpha", Path(sample["bam"]), Path(sample["metrics"]), root / "regions", root / "tss")
            summary = json.loads((root / "tss/summary.json").read_text())
            self.assertEqual(summary["mitochondrial_mapped_pair_pct"], 20)
            self.assertEqual(summary["insertions_considered_on_tss_contigs"], 4)
            self.assertAlmostEqual(summary["tss_enrichment_score"], 20 / 11)
            profile = table(root / "tss/tss_profile.tsv")
            self.assertEqual([int(row["insertions"]) for row in profile][100], 2)

    def test_old_metrics_show_unavailable_instead_of_using_sequential_mito_losses(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample = fixture(root, "alpha", prefilter=False)
            make_tss_qc.prepare_regions(annotation(root), Path(sample["bam"]), root / "regions", "chrM", 100, 10, 5)
            make_tss_qc.sample_metrics("alpha", Path(sample["bam"]), Path(sample["metrics"]), root / "regions", root / "tss")
            summary = json.loads((root / "tss/summary.json").read_text())
            self.assertIsNone(summary["mitochondrial_mapped_pair_pct"])
            self.assertIn("rerun filtering", summary["mitochondrial_status"])

    def test_invalid_windows_no_eligible_tss_and_mismatched_reference_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample = fixture(root, "alpha")
            genes = annotation(root)
            with self.assertRaises(ValueError):
                make_tss_qc.prepare_regions(genes, Path(sample["bam"]), root / "regions", "chrM", 100, 99, 5)
            with self.assertRaisesRegex(ValueError, "No nuclear TSS"):
                make_tss_qc.prepare_regions(genes, Path(sample["bam"]), root / "regions", "chrM", 9000, 100, 50)
            make_tss_qc.prepare_regions(genes, Path(sample["bam"]), root / "regions", "chrM", 100, 10, 5)
            path = root / "regions/regions_metadata.json"
            metadata = json.loads(path.read_text())
            metadata["references"]["chr1"] = 10001
            path.write_text(json.dumps(metadata))
            with self.assertRaisesRegex(ValueError, "reference lengths differ"):
                make_tss_qc.sample_metrics("alpha", Path(sample["bam"]), Path(sample["metrics"]), root / "regions", root / "tss")


class LibraryReportTests(unittest.TestCase):
    def test_five_panel_report_and_similarity_reuse_counts(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            samples = [fixture(root, "alpha"), fixture(root, "beta", (496,), prefilter=False)]
            make_tss_qc.prepare_regions(annotation(root), Path(samples[0]["bam"]), root / "regions", "chrM", 100, 10, 5)
            for sample in samples:
                output = root / f"{sample['sample_id']}.tss_qc"
                make_tss_qc.sample_metrics(sample["sample_id"], Path(sample["bam"]), Path(sample["metrics"]), root / "regions", output)
                sample["tss_qc"] = str(output)
            make_fragment_qc.make_report({"samples": samples}, root / "fragment")
            manifest = {"samples": samples, "fragment_qc": str(root / "fragment")}
            make_library_qc.make_report(manifest, root / "report")
            rows = table(root / "report/library_qc_summary.tsv")
            self.assertEqual(rows[0]["mitochondrial_mapped_pair_pct"], "20.0")
            self.assertEqual(rows[1]["mitochondrial_mapped_pair_pct"], "NA")
            self.assertEqual(rows[0]["median_fragment_bp"], "100.0")
            for name in ("library_qc_overview", "sample_similarity"):
                for extension in ("png", "pdf"):
                    self.assertGreater((root / f"report/{name}.{extension}").stat().st_size, 1000)
            manifest["tss_plot_smoothing"] = 2
            with self.assertRaisesRegex(ValueError, "positive odd"):
                make_library_qc.make_report(manifest, root / "invalid")

    def test_empty_library_and_unavailable_peaks_have_explicit_statuses(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample = fixture(root, "empty", (), prefilter=False)
            make_tss_qc.prepare_regions(annotation(root), Path(sample["bam"]), root / "regions", "chrM", 100, 10, 5)
            make_tss_qc.sample_metrics("empty", Path(sample["bam"]), Path(sample["metrics"]), root / "regions", root / "tss")
            sample.update(peaks=None, tss_qc=str(root / "tss"))
            make_fragment_qc.make_report({"samples": [sample]}, root / "fragment")
            make_library_qc.make_report({"samples": [sample], "fragment_qc": str(root / "fragment")}, root / "report")
            row = table(root / "report/library_qc_summary.tsv")[0]
            self.assertEqual([row[key] for key in ("tss_enrichment_score", "median_fragment_bp", "frip_union_strong_pct")], ["NA"] * 3)


@unittest.skipUnless(os.environ.get("ATAC_NEXTFLOW_JAR"), "Set ATAC_NEXTFLOW_JAR to run Nextflow library QC checks")
class NextflowLibraryTests(unittest.TestCase):
    def test_all_samples_share_regions_and_publish_library_report(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            samples = [fixture(root, "alpha"), fixture(root, "beta", (496,))]
            genes = annotation(root)
            fixture_path = root / "manifest.json"
            fixture_path.write_text(json.dumps({"samples": samples}))
            repository = Path(__file__).parents[1]
            for count, mode in [(2, "narrow"), (1, "broad")]:
                with self.subTest(count=count, mode=mode):
                    fixture_path.write_text(json.dumps({"samples": samples[:count]}))
                    run_dir = root / f"run_{mode}"
                    run_dir.mkdir()
                    environment = dict(os.environ)
                    environment["PATH"] = str(Path(sys.executable).parent) + os.pathsep + environment["PATH"]
                    environment["NXF_HOME"] = str(root / "nxf_home")
                    command = [os.environ.get("ATAC_JAVA", "java"), "-jar", os.environ["ATAC_NEXTFLOW_JAR"],
                               "run", str(repository / "tests/library_qc_smoke.nf"), "-offline", "-ansi-log", "false",
                               "-c", str(repository / "nextflow.config"), "--manifest", str(fixture_path),
                               "--gene_annotation", str(genes), "--outdir", str(run_dir / "results"),
                               "--mitochondrial_contig", "chrM", "--tss_flank", "100", "--tss_background_width", "10",
                               "--tss_center_half_width", "5", "--peak_mode", mode]
                    result = subprocess.run(command, cwd=run_dir, env=environment, capture_output=True, text=True, timeout=120)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    output = run_dir / "results/qc/library_qc"
                    self.assertEqual(len(table(output / "library_qc_summary.tsv")), count)
                    self.assertTrue((output / "library_qc_overview.pdf").exists())
                    self.assertTrue((output / "sample_similarity.png").exists())


if __name__ == "__main__":
    unittest.main()
