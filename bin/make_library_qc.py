#!/usr/bin/env python3
"""Combine library QC curves and scores into a five-panel overview."""

import argparse
import csv
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path.cwd() / ".matplotlib"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_table(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def number(value):
    return float(value) if value not in (None, "NA", "") else None


def display(value):
    return "N/A" if value is None else f"{value:.2f}"


def unavailable(axis, text):
    axis.text(0.5, 0.5, text, ha="center", va="center", wrap=True, transform=axis.transAxes)
    axis.set_xticks([])
    axis.set_yticks([])


def bars(axis, names, values, colors, title, ylabel):
    axis.set(title=title, ylabel=ylabel)
    if all(value is None for value in values):
        unavailable(axis, "Unavailable; see per-sample status in library_qc_summary.tsv")
        return
    axis.bar(range(len(names)), [value if value is not None else 0 for value in values], color=colors)
    axis.set_xticks(range(len(names)), names, rotation=45 if len(names) > 4 else 0,
                    ha="right" if len(names) > 4 else "center")
    for index, value in enumerate(values):
        axis.annotate(display(value), (index, value or 0), xytext=(0, 4), textcoords="offset points", ha="center", fontsize=8)
    axis.set_ylim(0, max(value for value in values if value is not None) * 1.18 + 0.1)


def plot_similarity(fragment, names, colors, output):
    correlation_rows = read_table(fragment / "peak_count_correlations.tsv")
    correlation_map = {row["sample"]: row for row in correlation_rows}
    matrix = np.array([[number(correlation_map[name][other]) for other in names] for name in names], dtype=float)
    coordinates = {row["sample"]: row for row in read_table(fragment / "pca_coordinates.tsv")}
    metadata = json.loads((fragment / "analysis_metadata.json").read_text())
    figure, axes = plt.subplots(1, 2, figsize=(max(12, len(names) * 0.5 + 8), 5.5), constrained_layout=True)
    axes[0].set_title("Pearson correlation: log2(1 + fragment CPM)")
    if np.isfinite(matrix).any():
        image = axes[0].imshow(np.ma.masked_invalid(matrix), vmin=-1 if np.nanmin(matrix) < 0 else 0, vmax=1, cmap="Blues")
        axes[0].set(xticks=range(len(names)), yticks=range(len(names)), xticklabels=names, yticklabels=names)
        axes[0].tick_params(axis="x", labelrotation=45)
        if len(names) <= 16:
            for row_index in range(len(names)):
                for column_index in range(len(names)):
                    value = matrix[row_index, column_index]
                    axes[0].text(column_index, row_index, f"{value:.3f}" if np.isfinite(value) else "N/A",
                                 ha="center", va="center", color="white" if value > 0.6 else "black", fontsize=8)
        figure.colorbar(image, ax=axes[0], fraction=0.05)
    else:
        unavailable(axes[0], metadata.get("peak_unavailable_reason") or "Constant profiles or zero fragments")
    axes[1].set_title("PCA on common peak fragment counts")
    explained = metadata.get("pca_explained_variance")
    if explained is None:
        unavailable(axes[1], metadata.get("peak_unavailable_reason") or metadata.get("pca_unavailable_reason"))
    else:
        for index, name in enumerate(names):
            position = [number(coordinates[name]["PC1"]), number(coordinates[name]["PC2"])]
            axes[1].scatter(*position, color=colors[index], s=65)
            axes[1].annotate(name, position, xytext=(6, 6), textcoords="offset points", fontsize=9)
        axes[1].margins(0.25)
        axes[1].set(xlabel=f"PC1 ({100 * explained[0]:.1f}%)", ylabel=f"PC2 ({100 * explained[1]:.1f}%)")
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
    for extension in ("png", "pdf"):
        figure.savefig(output / f"sample_similarity.{extension}", dpi=180)
    plt.close(figure)


def make_report(manifest, output):
    samples = manifest["samples"]
    names = [sample["sample_id"] for sample in samples]
    if not names or len(set(names)) != len(names):
        raise ValueError("Expected unique, nonempty samples")
    fragment = Path(manifest["fragment_qc"])
    fragment_metadata = json.loads((fragment / "analysis_metadata.json").read_text())
    if set(fragment_metadata["samples"]) != set(names):
        raise ValueError("TSS and fragment QC sample sets differ")
    smoothing = int(manifest.get("tss_plot_smoothing", 11))
    if smoothing < 1 or smoothing % 2 != 1:
        raise ValueError("TSS plot smoothing must be a positive odd integer")
    fragment_rows = {row["sample"]: row for row in read_table(fragment / "bam_quality_summary.tsv")}
    lengths = read_table(fragment / "fragment_length_counts.tsv")
    lengths_bp = np.array([int(row["length_bp"]) for row in lengths])
    colors = ["#0072B2", "#56B4E9", "#D55E00", "#E69F00"][:len(names)] if len(names) <= 4 else [
        plt.get_cmap("turbo")(index / (len(names) - 1)) for index in range(len(names))]
    summaries, profiles, tss_metadata = [], [], []
    for sample in samples:
        name = sample["sample_id"]
        source = Path(sample["tss_qc"])
        tss = json.loads((source / "summary.json").read_text())
        if tss["sample_id"] != name:
            raise ValueError("TSS summary sample identifier mismatch")
        tss_metadata.append(tss)
        if tss["tss_regions"] != tss_metadata[0]["tss_regions"]:
            raise ValueError("Samples use different TSS sets or scoring settings")
        profile = read_table(source / "tss_profile.tsv")
        expected_distances = list(range(-tss["tss_regions"]["flank"], tss["tss_regions"]["flank"] + 1))
        if [int(row["distance_bp"]) for row in profile] != expected_distances or smoothing > len(profile):
            raise ValueError("TSS profile coordinates or smoothing window are invalid")
        profiles.append(profile)
        counts = np.array([int(row[name]) for row in lengths])
        depth = int(fragment_rows[name]["fragments"])
        if counts.sum() != depth or tss["retained_fragments"] != depth:
            raise ValueError("TSS, fragment length and fragment QC counts disagree")
        cumulative = np.cumsum(counts)
        median = float(np.mean(lengths_bp[np.searchsorted(cumulative, [(depth + 1) // 2, (depth + 2) // 2])])) if depth else None
        fraction_100_250 = 100 * counts[(lengths_bp >= 100) & (lengths_bp < 250)].sum() / depth if depth else None
        fraction_250_500 = 100 * counts[(lengths_bp >= 250) & (lengths_bp < 500)].sum() / depth if depth else None
        summaries.append({
            "sample_id": name, "clone": sample.get("clone", ""),
            "treatment": sample.get("treatment", ""), "replicate": sample.get("replicate", ""),
            "batch": sample.get("batch", ""),
            "retained_fragments": depth,
            "prefilter_complete_mapped_pairs": tss["prefilter_complete_mapped_pairs"],
            "prefilter_mitochondrial_pairs": tss["prefilter_mitochondrial_pairs"],
            "mitochondrial_mapped_pair_pct": tss["mitochondrial_mapped_pair_pct"], "mitochondrial_status": tss["mitochondrial_status"],
            "prefilter_duplicate_pairs": tss["prefilter_duplicate_pairs"],
            "duplicate_pair_pct": tss["duplicate_pair_pct"], "duplicate_status": tss["duplicate_status"],
            "tss_enrichment_score": tss["tss_enrichment_score"], "tss_status": tss["tss_status"],
            "tss_background_mean": tss["tss_background_mean"], "tss_center_mean": tss["tss_center_mean"],
            "eligible_tss": tss["tss_regions"]["eligible_tss"], "median_fragment_bp": median,
            "fragment_under100_pct": 100 * counts[lengths_bp < 100].sum() / depth if depth else None,
            "fragment_100_250_pct": fraction_100_250, "fragment_250_500_pct": fraction_250_500,
            "frip_union_strong_pct": number(fragment_rows[name]["frip_union_strong_pct"]), "frip_status": fragment_rows[name]["peak_status"],
        })
    output.mkdir(parents=True, exist_ok=True)
    with (output / "library_qc_summary.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows({key: "NA" if value is None else value for key, value in summary.items()} for summary in summaries)
    with (output / "atac_qc_summary_mqc.tsv").open("w", newline="") as handle:
        fields = ["Sample", "clone", "treatment", "replicate", "batch",
                  "mitochondrial_mapped_pair_pct", "duplicate_pair_pct", "retained_fragments",
                  "median_fragment_bp", "fragment_under100_pct", "fragment_100_250_pct",
                  "fragment_250_500_pct", "tss_enrichment_score", "frip_union_strong_pct"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows({**summary, "Sample": summary["sample_id"],
                          **{key: "NA" if value is None else value for key, value in summary.items()}}
                         for summary in summaries)
    with (output / "tss_profiles.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "distance_bp", "insertions", "normalized_insertions"])
        writer.writerows([name, row["distance_bp"], row["insertions"], row["normalized_insertions"]]
                         for name, profile in zip(names, profiles) for row in profile)
    figure, axes = plt.subplots(3, 2, figsize=(max(14, len(names) * 0.55 + 10), 13), constrained_layout=True)
    bars(axes[0, 0], names, [row["mitochondrial_mapped_pair_pct"] for row in summaries], colors,
         "A  Mitochondrial fraction before pair filtering", "Mapped pairs with a mitochondrial mate (%)")
    axes[0, 1].set(title="B  Fragment length ladder", xlabel="Fragment length (bp)", ylabel="Fragments per 1-bp bin (%)")
    for index, name in enumerate(names):
        depth = summaries[index]["retained_fragments"]
        if depth:
            selected = lengths_bp <= 1000
            axes[0, 1].plot(lengths_bp[selected], 100 * np.array([int(row[name]) for row in lengths])[selected] / depth,
                            color=colors[index], label=name, linewidth=1)
    if any(row["retained_fragments"] for row in summaries):
        axes[0, 1].legend(fontsize=8)
    else:
        unavailable(axes[0, 1], "No retained fragments")
    bars(axes[1, 0], names, [row["duplicate_pair_pct"] for row in summaries], colors,
         "C  Duplicate fraction before pair filtering", "Duplicate complete mapped pairs (%)")
    bars(axes[1, 1], names, [row["tss_enrichment_score"] for row in summaries], colors,
         "D  TSS enrichment scores", "Center mean / flank mean")
    axes[2, 0].set(title="E  Background-normalized TSS insertions", xlabel="Position relative to TSS (bp)", ylabel="Insertions / flank mean")
    available = False
    for index, profile in enumerate(profiles):
        if summaries[index]["tss_enrichment_score"] is not None:
            values = np.array([float(row["normalized_insertions"]) for row in profile])
            if smoothing > 1:
                values = np.convolve(np.pad(values, smoothing // 2, mode="edge"), np.ones(smoothing) / smoothing, mode="valid")
            axes[2, 0].plot([int(row["distance_bp"]) for row in profile], values,
                            color=colors[index], label=f"{names[index]} ({display(summaries[index]['tss_enrichment_score'])})", linewidth=1)
            available = True
    if available:
        axes[2, 0].axvline(0, linestyle="--", color="grey", linewidth=0.8)
        axes[2, 0].axhline(1, linestyle=":", color="grey", linewidth=0.8)
        axes[2, 0].legend(fontsize=8)
    else:
        unavailable(axes[2, 0], "No flank insertions; enrichment is undefined")
    bars(axes[2, 1], names, [row["frip_union_strong_pct"] for row in summaries], colors,
         "F  FRiP in common union of strong narrow peaks", "Retained fragments overlapping union peaks (%)")
    settings = tss_metadata[0]["tss_regions"]
    note = (f"TSS: {settings['eligible_tss']:,} shared sites; center +/-{settings['center_half_width']} bp; "
            f"outer {settings['background_width']} bp per flank. Curves: {smoothing}-bp smoothing; scores: unsmoothed.\n"
            "Mito: complete mapped primary pairs before pair filtering, including duplicates.\n"
            "N/A: unavailable or undefined; see TSV status columns. Fragment bins are descriptive, not pass/fail cutoffs.")
    figure.text(0.015, 0.006, note, ha="left", va="bottom", fontsize=8, wrap=True)
    for axis in axes.flat:
        axis.spines[["top", "right"]].set_visible(False)
    for extension in ("png", "pdf"):
        figure.savefig(output / f"library_qc_overview.{extension}", dpi=180)
    plt.close(figure)
    plot_similarity(fragment, names, colors, output)
    (output / "analysis_metadata.json").write_text(json.dumps({
        "samples": samples, "fragment_qc_source": str(fragment), "tss_plot_smoothing": smoothing,
        "tss_regions": settings, "tss_score_definition": tss_metadata[0]["score_definition"],
        "tss_insertion_definition": tss_metadata[0]["insertion_definition"],
        "mitochondrial_definition": tss_metadata[0]["mitochondrial_definition"],
        "duplicate_definition": "Complete mapped primary pairs marked duplicate after samtools markdup, divided by all complete mapped primary pairs before pair filtering.",
        "frip_definition": fragment_metadata["frip_definition"], "caveat": fragment_metadata["caveat"],
        "versions": {"numpy": np.__version__, "matplotlib": matplotlib.__version__},
    }, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    make_report(json.loads(args.manifest.read_text()), args.output)


if __name__ == "__main__":
    main()
