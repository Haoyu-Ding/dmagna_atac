#!/usr/bin/env python3
"""Write filtered paired-end fragments with Tn5-adjusted fragment bounds."""

import argparse
import gzip
from pathlib import Path
import subprocess
import tempfile

import pysam


def export_fragments(input_bam, output, sample, plus_shift=4, minus_shift=5):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    records_written = 0
    with tempfile.TemporaryDirectory(prefix="tn5-fragments-") as temporary:
        unsorted = Path(temporary) / "fragments.unsorted.tsv"
        sorted_path = Path(temporary) / "fragments.sorted.tsv"
        with pysam.AlignmentFile(input_bam, "rb") as alignments, unsorted.open("w") as handle:
            for read in alignments.fetch(until_eof=True):
                if (not read.is_read1 or read.is_unmapped or read.mate_is_unmapped or
                        read.is_secondary or read.is_supplementary or read.template_length == 0):
                    continue
                if read.next_reference_id != read.reference_id:
                    raise ValueError(f"Interchromosomal pair reached fragment export: {read.query_name}")
                if read.template_length > 0:
                    fragment_start = read.reference_start
                    fragment_end = fragment_start + read.template_length
                else:
                    fragment_end = read.reference_end
                    fragment_start = fragment_end + read.template_length
                shifted_start = fragment_start + plus_shift
                shifted_end = fragment_end - minus_shift
                if shifted_start >= shifted_end:
                    continue
                handle.write(
                    f"{read.reference_name}\t{shifted_start}\t{shifted_end}\t{sample}\t1\n"
                )
                records_written += 1
        subprocess.run(
            ["sort", "-k1,1", "-k2,2n", "-k3,3n", "-o", str(sorted_path), str(unsorted)],
            check=True,
        )
        pysam.tabix_compress(str(sorted_path), str(output), force=True)
        try:
            pysam.tabix_index(str(output), preset="bed", force=True)
        except (OSError, ValueError):
            if records_written:
                raise
            with gzip.open(output, "wt") as handle:
                pass
    return records_written


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--tn5-shift-plus", type=int, default=4)
    parser.add_argument("--tn5-shift-minus", type=int, default=5)
    args = parser.parse_args()
    if args.tn5_shift_plus < 0 or args.tn5_shift_minus < 0:
        parser.error("Tn5 shifts must be nonnegative")
    export_fragments(args.input, args.output, args.sample,
                     args.tn5_shift_plus, args.tn5_shift_minus)


if __name__ == "__main__":
    main()
