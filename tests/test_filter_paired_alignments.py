import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import pysam


SCRIPT = Path(__file__).parents[1] / "bin" / "filter_paired_alignments.py"
SPEC = importlib.util.spec_from_file_location("filter_paired_alignments", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)
HEADER = pysam.AlignmentHeader.from_dict({
    "HD": {"VN": "1.6", "SO": "queryname"},
    "SQ": [{"SN": "chr1", "LN": 10000}, {"SN": "chrM", "LN": 10000}],
})


def make_pair(name="pair", cigar1="100M", cigar2="100M", nm1=0, nm2=0):
    reads = []
    for flag, start, mate_start, template_length, cigar, distance in (
        (99, 100, 300, 300, cigar1, nm1), (147, 300, 100, -300, cigar2, nm2)
    ):
        read = pysam.AlignedSegment(HEADER)
        read.query_name = name
        read.flag = flag
        read.reference_id = 0
        read.reference_start = start
        read.mapping_quality = 60
        read.cigarstring = cigar
        if cigar:
            read.query_sequence = "A" * sum(length for operation, length in read.cigartuples
                                            if operation in (0, 1, 4, 7, 8))
        read.next_reference_id = 0
        read.next_reference_start = mate_start
        read.template_length = template_length
        if distance is not None:
            read.set_tag("NM", distance)
        reads.append(read)
    return reads


def failures(pair, maximum=6, minimum=50):
    return MODULE._pair_failures(*pair, "chrM", maximum, 2000, minimum)


def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class PairBehaviorTests(unittest.TestCase):
    def test_clipping_and_aligned_length_boundaries(self):
        self.assertEqual(failures(make_pair(cigar1="101S50M", cigar2="50M101S")), [])
        for mate in ("cigar1", "cigar2"):
            with self.subTest(mate=mate):
                self.assertIn("aligned_length_below_minimum", failures(make_pair(**{mate: "102S49M"})))
        self.assertIn("aligned_length_below_minimum", failures(make_pair(cigar1="50M"), minimum=51))

    def test_nm_boundaries_and_missing(self):
        self.assertEqual(failures(make_pair(nm1=6, nm2=6)), [])
        self.assertIn("NM_over_limit", failures(make_pair(nm2=7)))
        self.assertEqual(failures(make_pair(nm1=4), maximum=4), [])
        self.assertIn("NM_over_limit", failures(make_pair(nm1=5), maximum=4))
        self.assertEqual(failures(make_pair(nm1=None)), ["missing_NM"])
        self.assertEqual(failures(make_pair(nm1=None, nm2=7)), ["missing_NM", "NM_over_limit"])

    def test_cigar_lengths_include_insertion_but_exclude_deletion_skip_and_hard_clips(self):
        read = make_pair(cigar1="10H3S40M2I5D10=1X8N4S5H")[0]
        self.assertEqual(MODULE._lengths(read), (60, 53, 7))
        self.assertEqual(failures([read, make_pair()[1]]), [])
        self.assertEqual(failures(make_pair(cigar1="48M2I")), [])
        self.assertIn("aligned_length_below_minimum", failures(make_pair(cigar1="49M10D")))

    def test_invalid_and_missing_cigar(self):
        self.assertIn("missing_or_invalid_CIGAR", failures(make_pair(cigar1=None)))
        for cigar in ([(9, 10)], [(0, 0)], [(0, -1)]):
            self.assertEqual(MODULE._cigar_status(SimpleNamespace(cigartuples=cigar, query_length=10)), "invalid")
        self.assertEqual(MODULE._cigar_status(SimpleNamespace(cigartuples=[(0, 50)], query_length=60)), "invalid")

    def test_other_rules_and_order_are_preserved(self):
        pair = make_pair(nm1=7, cigar2="49M")
        pair[0].is_duplicate = True
        pair[0].is_qcfail = True
        pair[1].mapping_quality = 0
        self.assertEqual(failures(pair), ["duplicate", "qc_fail", "multi_mapped", "NM_over_limit",
                                         "aligned_length_below_minimum"])
        for reason, change in (
            ("multi_mapped", lambda read: read.set_tag("NH", 2)),
            ("insert_size_over_limit", lambda read: setattr(read, "template_length", 2001)),
            ("different_chromosomes", lambda read: setattr(read, "reference_id", 1)),
            ("not_FR_orientation", lambda read: setattr(read, "is_reverse", True)),
            ("mitochondrial", lambda read: setattr(read, "next_reference_id", 1)),
            ("unmapped", lambda read: setattr(read, "mate_is_unmapped", True)),
        ):
            pair = make_pair()
            change(pair[0])
            self.assertIn(reason, failures(pair))
        self.assertEqual(failures(make_pair(cigar1="50M", cigar2="50M")), [])
        pair = make_pair()
        pair[0].template_length = 2000
        self.assertEqual(failures(pair), [])


class BamIntegrationTests(unittest.TestCase):
    def run_filter(self, records, directory, maximum=6):
        source = directory / "input.bam"
        with pysam.AlignmentFile(source, "wb", header=HEADER) as handle:
            for read in records:
                handle.write(read)
        result = subprocess.run([
            sys.executable, str(SCRIPT), "--input", str(source),
            "--output", str(directory / "filtered.bam"), "--metrics", str(directory / "overlap.tsv"),
            "--steps", str(directory / "steps.tsv"), "--record-metrics", str(directory / "records.tsv"),
            "--diagnostics-prefix", str(directory / "sample.prefilter"),
            "--mitochondrial-contig", "chrM", "--max-nm", str(maximum),
        ], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        with pysam.AlignmentFile(directory / "filtered.bam", "rb") as handle:
            output = list(handle)
        return output

    def test_real_bam_diagnostics_overlap_sequential_and_nonprimary(self):
        kept = make_pair("a_kept", "101S50M", "10H3S40M2I5D10=1X4S5H", 6, 4)
        secondary = make_pair("a_kept")[0]
        secondary.is_secondary = True
        supplementary = make_pair("a_kept")[1]
        supplementary.is_supplementary = True
        duplicate = make_pair("b_overlap", "49M102S", nm1=7)
        duplicate[0].is_duplicate = True
        missing = make_pair("c_missing", nm1=None)
        excessive = make_pair("d_excessive", nm2=7)
        short = make_pair("e_short", cigar2="49M102S")
        orphan = make_pair("f_orphan")[0]
        only_secondary = make_pair("g_secondary")[0]
        only_secondary.is_secondary = True
        ambiguous = make_pair("h_ambiguous") + [make_pair("h_ambiguous")[0]]
        records = kept + [secondary, supplementary] + duplicate + missing + excessive + short + [orphan, only_secondary] + ambiguous
        expected_primary = [read for read in records if not read.is_secondary and not read.is_supplementary]
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            output = self.run_filter(records, directory)
            self.assertEqual([(read.query_name, read.is_read1) for read in output], [("a_kept", True), ("a_kept", False)])
            self.assertEqual([read.cigarstring for read in output], [read.cigarstring for read in kept])
            overlap = {row["metric"]: int(row["value"]) for row in table(directory / "overlap.tsv")}
            self.assertEqual((overlap["pairs_seen"], overlap["pairs_removed"], overlap["pairs_retained"]), (7, 6, 1))
            self.assertEqual(overlap["pairs_failed_NM_over_limit"], 2)
            self.assertEqual(overlap["pairs_failed_aligned_length_below_minimum"], 2)
            self.assertNotIn("pairs_failed_soft_clipped", overlap)
            steps = table(directory / "steps.tsv")
            previous = 7
            total_removed = 0
            for row in steps[:-1]:
                self.assertEqual(int(row["input_pairs"]), previous)
                removed, remaining = int(row["removed_pairs"]), int(row["remaining_pairs"])
                self.assertEqual(previous, removed + remaining)
                total_removed += removed
                previous = remaining
            self.assertEqual((total_removed, previous), (6, 1))
            self.assertEqual(steps[-1]["status"], "not_applied")
            self.assertEqual(steps[-1]["removed_pairs"], "NA")
            step_counts = {row["step"]: row["removed_pairs"] for row in steps}
            self.assertEqual(step_counts["NM_over_limit"], "1")
            self.assertEqual(step_counts["aligned_length_below_minimum"], "1")
            self.assertEqual(step_counts["qc_fail"], "0")
            summary = {row["metric"]: row for row in table(directory / "sample.prefilter.summary.tsv")}
            self.assertEqual(int(summary["mapped_primary_reads"]["read_count"]), len(expected_primary))
            self.assertEqual(summary["duplicate_reads"]["read_count"], "1")
            self.assertEqual(summary["NM_missing_reads"]["read_count"], "1")
            self.assertEqual(summary["reads_with_soft_clipping"]["read_count"], "4")
            for threshold in range(2, 7):
                expected = sum(read.has_tag("NM") and read.get_tag("NM") > threshold for read in expected_primary)
                row = summary[f"NM_gt_{threshold}_reads"]
                self.assertEqual(int(row["read_count"]), expected)
                self.assertEqual(int(row["denominator_mapped_primary_reads"]), len(expected_primary))
                self.assertAlmostEqual(float(row["pct_of_mapped_primary_reads"]), 100 * expected / len(expected_primary), places=5)
            counts = table(directory / "sample.prefilter.counts.tsv")
            zero_clips = next(row for row in counts if row["metric"] == "soft_clipped_bases" and row["value"] == "0")
            self.assertEqual(int(zero_clips["read_count"]), len(expected_primary) - 4)
            record_counts = {row["metric"]: row for row in table(directory / "records.tsv")}
            self.assertEqual(record_counts["non_primary_alignments_removed"]["value"], "3")
            self.assertEqual(record_counts["non_primary_alignments_removed"]["unit"], "alignment_records")
            self.assertEqual(record_counts["query_groups_without_primary"]["value"], "1")
            for extension in ("png", "pdf"):
                self.assertGreater((directory / f"sample.prefilter.{extension}").stat().st_size, 1000)

    def test_empty_and_no_mapped_primary_reads(self):
        unmapped = make_pair("unmapped")
        for read in unmapped:
            read.is_unmapped = True
            read.mate_is_unmapped = True
        for records in ([], unmapped):
            with self.subTest(records=len(records)), tempfile.TemporaryDirectory() as temporary:
                directory = Path(temporary)
                self.assertEqual(self.run_filter(records, directory), [])
                self.assertEqual(table(directory / "sample.prefilter.counts.tsv"), [])
                for row in table(directory / "sample.prefilter.summary.tsv"):
                    self.assertEqual(row["denominator_mapped_primary_reads"], "0")
                    self.assertEqual(float(row["pct_of_mapped_primary_reads"]), 0)
                self.assertTrue((directory / "sample.prefilter.png").exists())

    def test_prefilter_mitochondrial_pairs_include_duplicates_but_exclude_unmapped_and_incomplete(self):
        nuclear = make_pair("a_nuclear")
        duplicate = make_pair("b_duplicate")
        mitochondrial = make_pair("c_mitochondrial")
        for read in duplicate + mitochondrial:
            read.is_duplicate = True
        for read in mitochondrial:
            read.reference_id = read.next_reference_id = 1
        unmapped = make_pair("d_unmapped")
        unmapped[0].is_unmapped = True
        orphan = make_pair("e_orphan")[0]
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            self.run_filter(nuclear + duplicate + mitochondrial + unmapped + [orphan], directory)
            metrics = {row["metric"]: int(row["value"]) for row in table(directory / "overlap.tsv")}
            self.assertEqual(metrics["prefilter_complete_mapped_pairs"], 3)
            self.assertEqual(metrics["prefilter_mitochondrial_pairs"], 1)
            mitochondrial_step = next(row for row in table(directory / "steps.tsv") if row["step"] == "mitochondrial")
            self.assertEqual(mitochondrial_step["removed_pairs"], "0")

    def test_nm_four_removes_both_mates_and_missing_cigar_is_counted(self):
        records = make_pair("a_pass", nm1=4) + make_pair("b_fail", nm2=5) + make_pair("c_cigar", cigar1=None)
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            output = self.run_filter(records, directory, maximum=4)
            self.assertEqual([read.query_name for read in output], ["a_pass", "a_pass"])
            summary = {row["metric"]: row["read_count"] for row in table(directory / "sample.prefilter.summary.tsv")}
            self.assertEqual(summary["mapped_primary_reads"], "6")
            self.assertEqual(summary["CIGAR_missing_reads"], "1")
            self.assertEqual(summary["CIGAR_available_reads"], "5")


if __name__ == "__main__":
    unittest.main()
