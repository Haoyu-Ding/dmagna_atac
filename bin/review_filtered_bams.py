#!/usr/bin/env python3
"""Inspect paired fragments, peak overlap and sample similarity in local BAMs."""

import argparse
import bisect
import collections
import concurrent.futures
import csv
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/atac-qc-matplotlib")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pysam


SAMPLES = ("control_r1", "control_r4", "fish_r4", "fish_r5")


def read_regions(path):
    regions = collections.defaultdict(list)
    with path.open() as handle:
        for line in handle:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                fields = line.split("\t")
                regions[fields[0]].append((int(fields[1]), int(fields[2])))
    return regions


def merge_regions(region_sets):
    pooled = collections.defaultdict(list)
    for regions in region_sets:
        for chromosome, intervals in regions.items():
            pooled[chromosome].extend(intervals)
    merged = {}
    for chromosome, intervals in sorted(pooled.items()):
        combined = []
        for start, end in sorted(intervals):
            if combined and start <= combined[-1][1]:
                combined[-1] = (combined[-1][0], max(end, combined[-1][1]))
            else:
                combined.append((start, end))
        merged[chromosome] = combined
    return merged


def region_lookup(regions):
    lookup = {}
    offset = 0
    for chromosome, intervals in regions.items():
        lookup[chromosome] = ([start for start, end in intervals],
                              [end for start, end in intervals], offset)
        offset += len(intervals)
    return lookup, offset


def hits(lookup, chromosome, start, end):
    entry = lookup.get(chromosome)
    if entry is None:
        return range(0)
    starts, ends, offset = entry
    first = bisect.bisect_right(ends, start)
    last = bisect.bisect_left(starts, end)
    return range(first + offset, last + offset)


def inspect_sample(arguments):
    root, sample, shared_regions = arguments
    bam_path = root / "filtered_bam" / f"{sample}.filtered.bam"
    initial_stat = bam_path.stat()
    lookups = {}
    for strength in ("strong", "weak"):
        own = read_regions(root / "peaks" / f"{sample}.narrow.both.pq.peak_results" / f"{strength}.narrowPeak")
        lookups[f"own_{strength}"] = region_lookup(merge_regions([own]))[0]
    shared_lookup, region_count = region_lookup(shared_regions)
    lookups["union_strong"] = shared_lookup
    counts = np.zeros(region_count, dtype=np.int64)
    lengths = np.zeros(2001, dtype=np.int64)
    totals = collections.Counter()
    overlap_counts = collections.Counter()
    with pysam.AlignmentFile(str(bam_path), "rb", threads=1) as alignments:
        references = alignments.references
        for read in alignments.fetch(until_eof=True):
            totals["alignment_records"] += 1
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                totals["non_primary_or_unmapped"] += 1
                continue
            totals["primary_mapped_reads"] += 1
            totals["duplicate_reads"] += int(read.is_duplicate)
            totals["qc_failed_reads"] += int(read.is_qcfail)
            totals["read1"] += int(read.is_read1)
            totals["read2"] += int(read.is_read2)
            soft_clipped = sum(length for operation, length in (read.cigartuples or []) if operation == 4)
            totals["soft_clipped_reads"] += int(soft_clipped > 0)
            totals["soft_clipped_over_100bp_reads"] += int(soft_clipped > 100)
            if not read.is_read1:
                continue
            if (not read.is_paired or read.mate_is_unmapped
                    or read.reference_id != read.next_reference_id or read.template_length == 0):
                totals["invalid_fragment_read1"] += 1
                continue
            length = abs(read.template_length)
            if length > 2000:
                totals["fragment_over_2000bp"] += 1
                continue
            start = min(read.reference_start, read.next_reference_start)
            end = start + length
            chromosome = references[read.reference_id]
            totals["fragments"] += 1
            lengths[length] += 1
            for label, lookup in lookups.items():
                region_hits = hits(lookup, chromosome, start, end)
                if region_hits:
                    overlap_counts[label] += 1
                    if label == "union_strong":
                        for region_index in region_hits:
                            counts[region_index] += 1
    if (bam_path.stat().st_size, bam_path.stat().st_mtime_ns) != (initial_stat.st_size, initial_stat.st_mtime_ns):
        raise RuntimeError(f"BAM changed while reading: {bam_path}")
    with (root / "filtered_bam" / f"{sample}.filter_metrics.tsv").open() as handle:
        expected = {row["metric"]: int(row["value"]) for row in csv.DictReader(handle, delimiter="\t")}
    if totals["fragments"] != expected["pairs_retained"] or totals["alignment_records"] != 2 * expected["pairs_retained"]:
        raise RuntimeError(f"BAM counts disagree with filter metrics: {sample}: {dict(totals)}")
    fragment_count = totals["fragments"]
    cumulative = np.cumsum(lengths)
    summary = dict(totals)
    summary["sample"] = sample
    summary["median_fragment_bp"] = float(np.mean([
        np.searchsorted(cumulative, (fragment_count + 1) // 2),
        np.searchsorted(cumulative, (fragment_count + 2) // 2),
    ]))
    summary["mode_fragment_bp"] = int(np.argmax(lengths))
    for label in lookups:
        summary[f"frip_{label}_pct"] = 100 * overlap_counts[label] / fragment_count
    for label, lower, upper in [("under100", 1, 100), ("100to179", 100, 180),
                                 ("180to247", 180, 248), ("248to314", 248, 315),
                                 ("315to473", 315, 474), ("474plus", 474, 2001)]:
        summary[f"fragment_{label}_pct"] = 100 * int(lengths[lower:upper].sum()) / fragment_count
    print(json.dumps(summary), flush=True)
    return summary, counts, lengths


def write_table(path, fieldnames, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore", restval=0)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    strong_sets = [read_regions(args.root / "peaks" / f"{sample}.narrow.both.pq.peak_results/strong.narrowPeak") for sample in SAMPLES]
    shared_regions = merge_regions(strong_sets)
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as executor:
        results = list(executor.map(inspect_sample, [(args.root, sample, shared_regions) for sample in SAMPLES]))
    summaries = [result[0] for result in results]
    fields = ["sample"] + sorted(set().union(*(summary.keys() for summary in summaries)) - {"sample"})
    write_table(args.output / "bam_quality_summary.tsv", fields, summaries)
    matrix = np.column_stack([result[1] for result in results])
    depth = np.array([summary["fragments"] for summary in summaries])
    transformed = np.log2(1 + matrix * 1e6 / depth)
    correlations = np.corrcoef(transformed.T)
    correlation_rows = [{"sample": sample, **dict(zip(SAMPLES, correlations[index]))} for index, sample in enumerate(SAMPLES)]
    write_table(args.output / "peak_count_correlations.tsv", ["sample", *SAMPLES], correlation_rows)
    centered = transformed - transformed.mean(axis=1, keepdims=True)
    left_vectors, singular_values, right_vectors = np.linalg.svd(centered.T, full_matrices=False)
    coordinates = left_vectors * singular_values
    explained = singular_values ** 2 / np.sum(singular_values ** 2)
    write_table(args.output / "pca_coordinates.tsv", ["sample", "PC1", "PC2"],
                [{"sample": sample, "PC1": coordinates[index, 0], "PC2": coordinates[index, 1]} for index, sample in enumerate(SAMPLES)])
    with (args.output / "union_strong_fragment_counts.tsv").open("w") as handle:
        handle.write("chrom\tstart\tend\t" + "\t".join(SAMPLES) + "\n")
        row_index = 0
        for chromosome, intervals in shared_regions.items():
            for start, end in intervals:
                handle.write(f"{chromosome}\t{start}\t{end}\t" + "\t".join(map(str, matrix[row_index])) + "\n")
                row_index += 1
    write_table(args.output / "fragment_length_counts.tsv", ["length_bp", *SAMPLES],
                [{"length_bp": length, **{sample: int(results[index][2][length]) for index, sample in enumerate(SAMPLES)}} for length in range(1, 2001)])
    colors = ["#0072B2", "#56B4E9", "#D55E00", "#E69F00"]
    figure, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
    for index, sample in enumerate(SAMPLES):
        axes[0, 0].plot(np.arange(1, 1001), 100 * results[index][2][1:1001] / depth[index], color=colors[index], label=sample, linewidth=1)
    axes[0, 0].set(xlabel="Fragment length (bp)", ylabel="Fragments per 1-bp bin (%)", title="Fragment length: one count per read pair")
    axes[0, 0].legend(fontsize=8)
    axes[0, 1].bar(SAMPLES, [summary["frip_union_strong_pct"] for summary in summaries], color=colors)
    axes[0, 1].set(ylabel="Fragments overlapping union peaks (%)", title="FRiP: common union of strong narrow peaks")
    image = axes[1, 0].imshow(correlations, vmin=0, vmax=1, cmap="Blues")
    axes[1, 0].set(xticks=range(4), yticks=range(4), xticklabels=SAMPLES, yticklabels=SAMPLES, title="Pearson correlation: log2(1 + fragment CPM)")
    for row in range(4):
        for column in range(4):
            axes[1, 0].text(column, row, f"{correlations[row, column]:.3f}", ha="center", va="center", color="white" if correlations[row, column] > 0.6 else "black")
    figure.colorbar(image, ax=axes[1, 0], fraction=0.05)
    for index, sample in enumerate(SAMPLES):
        axes[1, 1].scatter(coordinates[index, 0], coordinates[index, 1], color=colors[index], s=65)
        axes[1, 1].annotate(sample, coordinates[index, :2], xytext=(6, 6), textcoords="offset points", fontsize=9)
    axes[1, 1].margins(0.25)
    axes[1, 1].set(xlabel=f"PC1 ({100 * explained[0]:.1f}%)", ylabel=f"PC2 ({100 * explained[1]:.1f}%)", title="PCA on common peak fragment counts")
    for axis in axes.flat:
        axis.spines[["top", "right"]].set_visible(False)
    figure.savefig(args.output / "filtered_bam_qc.png", dpi=180)
    figure.savefig(args.output / "filtered_bam_qc.pdf")
    metadata = {"union_strong_regions": len(matrix), "union_strong_bp": sum(end - start for intervals in shared_regions.values() for start, end in intervals),
                "pca_explained_variance": explained.tolist(), "versions": {"pysam": pysam.__version__, "numpy": np.__version__, "matplotlib": matplotlib.__version__},
                "frip_definition": "One primary read1 per mapped same-reference pair; fragment spans min(read start, mate start) through abs(TLEN). Any half-open overlap counts once in FRiP. All valid fragments are denominator. No Tn5 shift.",
                "count_definition": "Merged union of all four strong narrowPeak sets. Each fragment counted once in each region overlapped; a fragment can overlap multiple regions. CPM uses total valid fragments, log2(1+CPM); Pearson and gene-centered, unscaled PCA use all union regions.",
                "caveat": "Peaks were discovered from these same samples; FRiP and similarity are descriptive, affected by depth and peak selection, and are not independent validation, IDR or differential testing."}
    (args.output / "analysis_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print("CORRELATIONS", correlations.tolist(), flush=True)
    print("PCA_VARIANCE", explained.tolist(), flush=True)
    print("OUTPUT", args.output, flush=True)


if __name__ == "__main__":
    main()
