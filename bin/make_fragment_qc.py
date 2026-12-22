#!/usr/bin/env python3
"""Generate fragment length, union-peak FRiP, correlation and PCA QC panels."""

import argparse
import bisect
import collections
import csv
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path.cwd() / ".matplotlib"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pysam


def write_table(path, header, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def merge_peaks(paths):
    pooled = collections.defaultdict(list)
    for path in paths:
        with Path(path).open() as handle:
            for line in handle:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                chromosome, start, end, *_fields = line.rstrip().split("\t")
                start, end = int(start), int(end)
                if start < 0 or end <= start:
                    raise ValueError(f"Invalid peak interval in {path}")
                pooled[chromosome].append((start, end))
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
    if chromosome not in lookup:
        return range(0)
    starts, ends, offset = lookup[chromosome]
    return range(bisect.bisect_right(ends, start) + offset,
                 bisect.bisect_left(starts, end) + offset)


def inspect_sample(sample, lookup, region_count, maximum):
    lengths = np.zeros(maximum + 1, dtype=np.int64)
    counts = np.zeros(region_count, dtype=np.int64)
    records = fragments = overlaps = 0
    with pysam.AlignmentFile(sample["bam"], "rb") as alignments:
        for read in alignments.fetch(until_eof=True):
            records += 1
            if (read.is_unmapped or read.is_secondary or read.is_supplementary
                    or not read.is_read1 or not read.is_paired or read.mate_is_unmapped
                    or read.reference_id != read.next_reference_id):
                continue
            length = abs(read.template_length)
            if not 0 < length <= maximum:
                continue
            fragments += 1
            lengths[length] += 1
            start = min(read.reference_start, read.next_reference_start)
            region_hits = hits(lookup, read.reference_name, start, start + length)
            if region_hits:
                overlaps += 1
                for region_index in region_hits:
                    counts[region_index] += 1
    with Path(sample["metrics"]).open() as handle:
        metrics = {row["metric"]: int(row["value"]) for row in csv.DictReader(handle, delimiter="\t")}
    if fragments != metrics["pairs_retained"] or records != 2 * fragments:
        raise ValueError(f"BAM fragment/record counts disagree with filtering metrics: {sample['sample_id']}")
    return fragments, overlaps, lengths, counts


def sample_similarity(matrix, depth):
    correlations = np.full((len(depth), len(depth)), np.nan)
    if not len(matrix):
        return correlations, None, None, "No common peak regions"
    transformed = np.full(matrix.shape, np.nan, dtype=float)
    valid = depth > 0
    transformed[:, valid] = np.log2(1 + matrix[:, valid] * 1e6 / depth[valid])
    variable = valid & (np.ptp(transformed, axis=0) > 0)
    indices = np.flatnonzero(variable)
    if len(indices):
        correlations[np.ix_(indices, indices)] = np.atleast_2d(np.corrcoef(transformed[:, indices].T))
    if not valid.all():
        return correlations, None, None, "PCA unavailable: a sample has zero fragments"
    if len(depth) < 2:
        return correlations, None, None, "PCA requires at least two samples"
    centered = transformed - transformed.mean(axis=1, keepdims=True)
    left_vectors, singular_values, _right_vectors = np.linalg.svd(centered.T, full_matrices=False)
    if not len(singular_values) or np.allclose(singular_values, 0):
        return correlations, None, None, "PCA unavailable: no between-sample variation"
    coordinates = np.zeros((len(depth), 2))
    explained = np.zeros(2)
    components = min(2, len(singular_values))
    coordinates[:, :components] = left_vectors[:, :components] * singular_values[:components]
    explained[:components] = singular_values[:components] ** 2 / np.sum(singular_values ** 2)
    return correlations, coordinates, explained, None


def unavailable(axis, reason):
    axis.text(0.5, 0.5, reason, ha="center", va="center", wrap=True, transform=axis.transAxes)
    axis.set_xticks([])
    axis.set_yticks([])


def make_report(manifest, output):
    samples = manifest["samples"]
    names = [sample["sample_id"] for sample in samples]
    if not names or len(set(names)) != len(names):
        raise ValueError("Expected a nonempty list of unique samples")
    maximum = int(manifest.get("max_insert_size", 2000))
    if maximum < 1:
        raise ValueError("max_insert_size must be positive")
    peak_paths = [sample.get("peaks") for sample in samples]
    peak_reason = manifest.get("peak_unavailable_reason")
    if any(peak_paths) and not all(peak_paths):
        raise ValueError("Strong narrow peaks must be supplied for every sample or disabled for all samples")
    if not all(peak_paths):
        peak_reason = peak_reason or "Strong narrow peaks were not requested"
    regions = merge_peaks(peak_paths) if all(peak_paths) else {}
    lookup, region_count = region_lookup(regions)
    if not region_count and peak_reason is None:
        peak_reason = "All strong narrow peak sets are empty"
    results = [inspect_sample(sample, lookup, region_count, maximum) for sample in samples]
    depth = np.array([result[0] for result in results])
    matrix = np.column_stack([result[3] for result in results])
    correlations, coordinates, explained, pca_reason = sample_similarity(matrix, depth)
    frip = [100 * result[1] / result[0] if result[0] and not peak_reason else None for result in results]
    output.mkdir(parents=True, exist_ok=True)
    region_rows = [(chromosome, start, end) for chromosome, intervals in regions.items() for start, end in intervals]
    with (output / "union_strong_peaks.bed").open("w") as handle:
        for chromosome, start, end in region_rows:
            handle.write(f"{chromosome}\t{start}\t{end}\n")
    write_table(output / "union_strong_fragment_counts.tsv", ["chrom", "start", "end", *names],
                [[*region, *matrix[index].tolist()] for index, region in enumerate(region_rows)])
    write_table(output / "fragment_length_counts.tsv", ["length_bp", *names],
                [[length, *[int(result[2][length]) for result in results]] for length in range(1, maximum + 1)])
    write_table(output / "bam_quality_summary.tsv",
                ["sample", "fragments", "fragments_in_union_strong_peaks", "frip_union_strong_pct", "peak_status"],
                [[name, result[0], result[1] if not peak_reason else "NA",
                  value if value is not None else "NA", peak_reason or "available"]
                 for name, result, value in zip(names, results, frip)])
    write_table(output / "peak_count_correlations.tsv", ["sample", *names],
                [[name, *[float(value) if np.isfinite(value) else "NA" for value in correlations[index]]]
                 for index, name in enumerate(names)])
    write_table(output / "pca_coordinates.tsv", ["sample", "PC1", "PC2"],
                [[name, *coordinates[index].tolist()] if coordinates is not None else [name, "NA", "NA"]
                 for index, name in enumerate(names)])
    palette = ["#0072B2", "#56B4E9", "#D55E00", "#E69F00"] if len(names) <= 4 else [
        plt.get_cmap("turbo")(index / max(1, len(names) - 1)) for index in range(len(names))]
    figure, axes = plt.subplots(2, 2, figsize=(max(13, 0.6 * len(names) + 9), 9), constrained_layout=True)
    axes[0, 0].set(xlabel="Fragment length (bp)", ylabel="Fragments per 1-bp bin (%)",
                    title="Fragment length: one count per read pair")
    for index, name in enumerate(names):
        if depth[index]:
            displayed = min(1000, maximum)
            axes[0, 0].plot(np.arange(1, displayed + 1), 100 * results[index][2][1:displayed + 1] / depth[index],
                            color=palette[index], label=name, linewidth=1)
    if depth.any():
        axes[0, 0].legend(fontsize=8)
    else:
        unavailable(axes[0, 0], "No retained fragments")
    axes[0, 1].set(ylabel="Fragments overlapping union peaks (%)", title="FRiP: common union of strong narrow peaks")
    if peak_reason:
        unavailable(axes[0, 1], peak_reason)
    else:
        axes[0, 1].bar(np.arange(len(names)), [value if value is not None else 0 for value in frip], color=palette)
        axes[0, 1].set_xticks(range(len(names)), names, rotation=45 if len(names) > 4 else 0, ha="right" if len(names) > 4 else "center")
        for index, value in enumerate(frip):
            if value is None:
                axes[0, 1].text(index, 0, "N/A", ha="center")
    axes[1, 0].set_title("Pearson correlation: log2(1 + fragment CPM)")
    if np.isfinite(correlations).any():
        minimum = -1 if np.nanmin(correlations) < 0 else 0
        image = axes[1, 0].imshow(np.ma.masked_invalid(correlations), vmin=minimum, vmax=1, cmap="Blues")
        axes[1, 0].set(xticks=range(len(names)), yticks=range(len(names)), xticklabels=names, yticklabels=names)
        if len(names) > 4:
            axes[1, 0].tick_params(axis="x", labelrotation=45)
        if len(names) <= 16:
            for row_index in range(len(names)):
                for column_index in range(len(names)):
                    value = correlations[row_index, column_index]
                    axes[1, 0].text(column_index, row_index, f"{value:.3f}" if np.isfinite(value) else "N/A",
                                    ha="center", va="center", fontsize=max(5, 10 - len(names) // 4),
                                    color="white" if value > 0.6 else "black")
        figure.colorbar(image, ax=axes[1, 0], fraction=0.05)
    else:
        unavailable(axes[1, 0], peak_reason or "Correlation unavailable: zero depth or constant profiles")
    axes[1, 1].set_title("PCA on common peak fragment counts")
    if coordinates is None:
        unavailable(axes[1, 1], peak_reason or pca_reason)
    else:
        for index, name in enumerate(names):
            axes[1, 1].scatter(*coordinates[index], color=palette[index], s=65)
            axes[1, 1].annotate(name, coordinates[index], xytext=(6, 6), textcoords="offset points", fontsize=9)
        axes[1, 1].margins(0.25)
        axes[1, 1].set(xlabel=f"PC1 ({100 * explained[0]:.1f}%)", ylabel=f"PC2 ({100 * explained[1]:.1f}%)")
    for axis in axes.flat:
        axis.spines[["top", "right"]].set_visible(False)
    figure.savefig(output / "filtered_bam_qc.png", dpi=180)
    figure.savefig(output / "filtered_bam_qc.pdf")
    plt.close(figure)
    metadata = {
        "samples": names, "sources": samples, "settings": manifest.get("settings", {}),
        "max_insert_size": maximum, "displayed_fragment_length_max": min(1000, maximum),
        "union_strong_regions": region_count, "union_strong_bp": sum(end - start for chromosome, start, end in region_rows),
        "peak_unavailable_reason": peak_reason, "pca_unavailable_reason": pca_reason,
        "zero_fragment_samples": [name for name, count in zip(names, depth) if not count],
        "pca_explained_variance": explained.tolist() if explained is not None else None,
        "versions": {"pysam": pysam.__version__, "numpy": np.__version__, "matplotlib": matplotlib.__version__},
        "frip_definition": "One primary read1 per filtered same-reference pair. Fragment spans min(read start, mate start) through abs(TLEN). Any half-open overlap counts once in FRiP. All valid retained fragments are denominator. No Tn5 shift.",
        "count_definition": "Merged union of all requested samples' strong narrow peaks. Each fragment counts once in each region overlapped and can overlap multiple regions. CPM denominator is total valid retained fragments. Pearson and region-centered, unscaled PCA use log2(1+CPM) over all union regions. Undefined values are NA.",
        "caveat": "Peaks are discovered from these same samples. FRiP and similarity are descriptive; this union is not a reproducibility-filtered consensus, IDR or differential testing.",
    }
    (output / "analysis_metadata.json").write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    make_report(json.loads(args.manifest.read_text()), args.output)


if __name__ == "__main__":
    main()
