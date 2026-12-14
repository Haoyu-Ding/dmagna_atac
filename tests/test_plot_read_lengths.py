import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace


SCRIPT = Path(__file__).parents[1] / "bin" / "plot_read_lengths.py"
SPEC = importlib.util.spec_from_file_location("plot_read_lengths", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def make_read(cigar, **flags):
    values = dict(is_unmapped=False, is_secondary=False, is_supplementary=False,
                  is_duplicate=False, cigartuples=cigar)
    values.update(flags)
    return SimpleNamespace(**values)


class ReadLengthTests(unittest.TestCase):
    def test_insertions_deletions_and_both_clipped_ends(self):
        read = make_read([(5, 10), (4, 3), (0, 40), (1, 2), (2, 5), (7, 10), (8, 1), (4, 4)])
        result = MODULE.count_lengths([read])
        self.assertEqual(result["read_length"], {60: 1})
        self.assertEqual(result["aligned_query_length"], {53: 1})
        self.assertEqual(result["soft_clipped_bases"], {7: 1})

    def test_excludes_nonprimary_and_unmapped_but_keeps_duplicates(self):
        records = [make_read([(0, 100)], **{flag: True}) for flag in
                   ("is_unmapped", "is_secondary", "is_supplementary", "is_duplicate")]
        records.append(make_read(None))
        result = MODULE.count_lengths(records)
        self.assertEqual(result["read_length"], {100: 1})
        self.assertEqual(result["soft_clipped_bases"], {0: 1})

    def test_clipping_summary_boundaries(self):
        records = [make_read([(0, 100), (4, length)]) for length in (0, 1, 5, 6, 10, 11)]
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            MODULE.write_tables(output, {"sample": MODULE.count_lengths(records)})
            rows = (output / "soft_clipping_summary.tsv").read_text().splitlines()
            self.assertEqual([row.split("\t")[2] for row in rows[1:]], ["1", "2", "2", "1"])


if __name__ == "__main__":
    unittest.main()
