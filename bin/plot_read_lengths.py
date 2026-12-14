#!/usr/bin/env python3
"""Plot mapped-primary read lengths before pair filtering."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


METRICS = ("read_length", "aligned_query_length", "soft_clipped_bases")


def count_lengths(records):
    histograms = {metric: Counter() for metric in METRICS}
    for read in records:
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if not read.cigartuples:
            continue
        read_length = sum(length for operation, length in read.cigartuples
                          if operation in (0, 1, 4, 7, 8))
        aligned_length = sum(length for operation, length in read.cigartuples
                             if operation in (0, 1, 7, 8))
        clipped_length = sum(length for operation, length in read.cigartuples
                             if operation == 4)
        for metric, value in zip(METRICS, (read_length, aligned_length, clipped_length)):
            histograms[metric][value] += 1
    return histograms


def write_tables(output, samples):
    with (output / "length_counts.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample", "metric", "length_bp", "read_count"])
        for sample, histograms in samples.items():
            for metric, counts in histograms.items():
                for length, count in sorted(counts.items()):
                    writer.writerow([sample, metric, length, count])
    with (output / "soft_clipping_summary.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample", "category", "read_count", "pct_of_mapped_primary_reads"])
        for sample, histograms in samples.items():
            counts = histograms["soft_clipped_bases"]
            total = sum(counts.values())
            categories = {
                "0_bp": counts[0],
                "1_to_5_bp": sum(count for length, count in counts.items() if 1 <= length <= 5),
                "6_to_10_bp": sum(count for length, count in counts.items() if 6 <= length <= 10),
                "over_10_bp": sum(count for length, count in counts.items() if length > 10),
            }
            for category, count in categories.items():
                writer.writerow([sample, category, count, f"{100 * count / total:.4f}"])


def plot_lengths(output, samples):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42, "svg.fonttype": "none"})
    titles = ("Read length (excluding hard clips)", "Aligned query length", "Soft-clipped bases (both ends)")
    figure, axes = plt.subplots(1, 3, figsize=(14, 4.5))
    for axis, metric, title in zip(axes, METRICS, titles):
        maximum = max(max(histograms[metric]) for histograms in samples.values())
        lengths = list(range(maximum + 1))
        for index, (sample, histograms) in enumerate(samples.items()):
            counts = histograms[metric]
            total = sum(counts.values())
            axis.step(lengths, [100 * counts[length] / total for length in lengths],
                      where="mid", color="black" if index == 0 else "0.45",
                      linestyle="-" if index == 0 else "--", linewidth=1.3, label=sample)
        axis.set(title=title, xlabel="Length (bp)", ylabel="Mapped primary reads (%)")
        axis.set_xlim(-1, maximum + 1)
        axis.set_ylim(bottom=0)
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False)
    figure.suptitle("Before pair filtering; duplicates included; R1 and R2 counted separately", fontsize=11)
    figure.tight_layout()
    for extension in ("png", "pdf"):
        figure.savefig(output / f"read_length_distributions.{extension}", dpi=300)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--control", type=Path, required=True, help="Unfiltered control sorted BAM")
    parser.add_argument("--fish", type=Path, required=True, help="Unfiltered fish sorted BAM")
    parser.add_argument("--outdir", type=Path, default=Path("read_length_qc"))
    args = parser.parse_args()
    import pysam

    samples = {}
    for name, path in (("control_r4", args.control), ("fish_r4", args.fish)):
        print(f"Scanning {name}: {path}", flush=True)
        with pysam.AlignmentFile(path, "rb") as source:
            histograms = count_lengths(source.fetch(until_eof=True))
        total = sum(histograms["read_length"].values())
        if not total:
            raise ValueError(f"No mapped primary reads with CIGAR found in {path}")
        samples[name] = histograms
        print(f"{name}: {total:,} mapped primary reads", flush=True)
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tables(args.outdir, samples)
    plot_lengths(args.outdir, samples)
    print(f"Saved figures and tables to {args.outdir}", flush=True)


if __name__ == "__main__":
    main()
