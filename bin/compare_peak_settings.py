#!/usr/bin/env python3
"""Compare p-AND-q MACS3 peak settings without applying an FE exclusion."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
from pathlib import Path


SETTINGS = ("narrow.weak", "narrow.strong", "broad.weak", "broad.strong")
THRESHOLDS = {"weak": (1e-4, 0.10), "strong": (1e-5, 0.05)}


def read_peaks(path):
    gapped = path.suffix == ".gappedPeak"
    expected = 15 if gapped else 10 if path.suffix == ".narrowPeak" else 9
    score_start = 12 if gapped else 6
    records = []
    for number, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        fields = line.split("\t")
        if len(fields) != expected:
            raise ValueError(f"{path}:{number}: expected {expected} fields")
        start, end = int(fields[1]), int(fields[2])
        fold, p_score, q_score = map(float, fields[score_start:score_start + 3])
        if start < 0 or end <= start or not all(map(math.isfinite, (fold, p_score, q_score))):
            raise ValueError(f"{path}:{number}: invalid interval or score")
        if fold < 0:
            raise ValueError(f"{path}:{number}: negative FE")
        records.append(dict(chrom=fields[0], start=start, end=end, name=fields[3],
                            fe=fold, p=p_score, q=q_score, line=line))
    return records


def passes(record, strength):
    p_cutoff, q_cutoff = THRESHOLDS[strength]
    return record["p"] >= -math.log10(p_cutoff) and record["q"] >= -math.log10(q_cutoff)


def source_path(root, sample, setting):
    mode, strength = setting.split(".")
    directory = f"{sample}.{mode}.{'both' if mode == 'broad' else strength}.p.peak_results"
    filename = ("strong.gappedPeak" if strength == "strong" else "candidate.broadPeak") if mode == "broad" else "candidate.narrowPeak"
    return root / "peaks" / directory / filename


def write_tsv(path, rows, fields):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def merged_union(peak_sets):
    intervals = sorted({(record["chrom"], record["start"], record["end"])
                        for records in peak_sets.values() for record in records})
    merged = []
    for chrom, start, end in intervals:
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            merged[-1][2] = max(end, merged[-1][2])
        else:
            merged.append([chrom, start, end])
    return merged


def choose_windows(peak_sets, chromosomes, width=20000):
    import numpy as np

    candidates = [region for region in merged_union(peak_sets) if region[0] in chromosomes]
    if not candidates:
        raise ValueError("No retained peaks on contigs shared by the bigWigs")
    lengths = [end - start for chrom, start, end in candidates]
    windows = []
    for quantile in (0.25, 0.5, 0.75):
        target = float(np.quantile(lengths, quantile))
        for chrom, start, end in sorted(candidates, key=lambda region: (abs(region[2] - region[1] - target), *region)):
            window_width = min(width, chromosomes[chrom])
            window_start = max(0, min((start + end - window_width) // 2, chromosomes[chrom] - window_width))
            window_end = window_start + window_width
            if any(chrom == previous["chrom"] and window_start < previous["end"] and window_end > previous["start"] for previous in windows):
                continue
            windows.append(dict(chrom=chrom, start=window_start, end=window_end,
                                union_start=start, union_end=end, width_quantile=quantile))
            break
    return windows


def make_figures(output, peak_sets, samples, tracks, windows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "pdf.fonttype": 42, "svg.fonttype": "none"})
    colors = ("#256D85", "#C16A32", "#6C5797", "#648339")
    signals = {}
    for index, window in enumerate(windows):
        for sample in samples:
            values = np.asarray(tracks[sample].stats(window["chrom"], window["start"], window["end"],
                                nBins=min(1000, window["end"] - window["start"]), type="mean", exact=True), dtype=float)
            signals[index, sample] = np.nan_to_num(values, nan=0.0)
    ymax = max(float(values.max()) for values in signals.values()) * 1.08 or 1.0
    for setting in SETTINGS:
        figure, axes = plt.subplots(len(samples) * 2, len(windows), figsize=(15, 2.2 * len(samples) + 1.4),
                                    squeeze=False, gridspec_kw={"height_ratios": [3, 1] * len(samples)}, sharex="col")
        for column, window in enumerate(windows):
            for sample_index, sample in enumerate(samples):
                signal_axis, peak_axis = axes[sample_index * 2:sample_index * 2 + 2, column]
                values = signals[column, sample]
                edges = np.linspace(window["start"], window["end"], len(values) + 1)
                signal_axis.stairs(values, edges, fill=True, color=colors[sample_index % len(colors)], linewidth=0.3)
                signal_axis.set_ylim(0, ymax)
                if column == 0:
                    signal_axis.set_ylabel(f"{sample}\nCPM")
                    peak_axis.set_ylabel("Peaks", rotation=0, labelpad=25, va="center")
                if sample_index == 0:
                    signal_axis.set_title(f"{window['chrom']}:{window['start']:,}–{window['end']:,}\nUnion width Q{int(window['width_quantile'] * 100)}", fontsize=10)
                visible = [record for record in peak_sets[sample, setting] if record["chrom"] == window["chrom"]
                           and record["start"] < window["end"] and record["end"] > window["start"]]
                lanes = []
                for record in sorted(visible, key=lambda item: (item["start"], item["end"])):
                    lane = next((index for index, last_end in enumerate(lanes) if last_end <= record["start"]), len(lanes))
                    if lane == len(lanes):
                        lanes.append(record["end"])
                    else:
                        lanes[lane] = record["end"]
                    peak_axis.broken_barh([(max(record["start"], window["start"]),
                                           min(record["end"], window["end"]) - max(record["start"], window["start"]))],
                                         (lane, 0.65), facecolors=colors[sample_index % len(colors)])
                peak_axis.set_ylim(-0.3, max(1, len(lanes)))
                peak_axis.set_yticks([])
                peak_axis.set_xlim(window["start"], window["end"])
                peak_axis.ticklabel_format(style="plain", axis="x", useOffset=False)
                peak_axis.locator_params(axis="x", nbins=3)
                if sample_index == len(samples) - 1:
                    peak_axis.set_xlabel("Genomic position (bp; BED coordinates)")
                for axis in (signal_axis, peak_axis):
                    axis.spines[["top", "right"]].set_visible(False)
        mode, strength = setting.split(".")
        p_cutoff, q_cutoff = THRESHOLDS[strength]
        figure.suptitle(f"{mode.capitalize()} {strength} | p ≤ {p_cutoff:g} AND q ≤ {q_cutoff:g} | No FE exclusion", fontsize=14)
        figure.text(0.5, 0.015, "Same windows and CPM scale in all four figures; broad peaks use full outer intervals. Missing bigWig bins shown as zero.", ha="center", fontsize=9)
        figure.tight_layout(rect=(0, 0.04, 1, 0.94))
        for extension in ("png", "pdf"):
            figure.savefig(output / "figures" / f"{setting}.{extension}", dpi=220)
        plt.close(figure)
    return ymax


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--samples", nargs="+", default=["control_r4", "fish_r4"])
    args = parser.parse_args()
    import matplotlib
    import numpy as np
    import pyBigWig

    if len(set(args.samples)) != len(args.samples):
        parser.error("Sample names must be unique")
    if args.output.exists():
        parser.error("Output directory already exists; choose a new directory")
    peak_sets, summary, sensitivity, sources = {}, [], [], {}
    for sample in args.samples:
        for setting in SETTINGS:
            source = source_path(args.results, sample, setting)
            candidates = read_peaks(source)
            strength = setting.split(".")[1]
            retained = [record for record in candidates if passes(record, strength)]
            peak_sets[sample, setting] = retained
            sources[f"{sample}.{setting}"] = dict(path=str(source.resolve()), sha256=hashlib.sha256(source.read_bytes()).hexdigest())
            row = dict(sample=sample, setting=setting, p_cutoff=THRESHOLDS[strength][0], q_cutoff=THRESHOLDS[strength][1],
                       source_count=len(candidates), and_count=len(retained))
            for metric, values in (("fe", [record["fe"] for record in retained]),
                                   ("width_bp", [record["end"] - record["start"] for record in retained])):
                for label, quantile in (("q25", 0.25), ("median", 0.5), ("q75", 0.75)):
                    row[f"{metric}_{label}"] = float(np.quantile(values, quantile)) if values else "NA"
            summary.append(row)
            for cutoff in (2, 3, 5, 10):
                count = sum(record["fe"] >= cutoff for record in retained)
                sensitivity.append(dict(sample=sample, setting=setting, hypothetical_fe_min=cutoff, retained_count=count,
                                        retained_percent=100 * count / len(retained) if retained else "NA"))
    tracks = {}
    try:
        for sample in args.samples:
            path = args.results / "bigwig" / f"{sample}.CPM.bw"
            tracks[sample] = pyBigWig.open(str(path))
            sources[f"{sample}.bigwig"] = dict(path=str(path.resolve()), sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        chromosomes = tracks[args.samples[0]].chroms()
        for track in tracks.values():
            chromosomes = {chrom: length for chrom, length in chromosomes.items() if track.chroms().get(chrom) == length}
        windows = choose_windows(peak_sets, chromosomes)
        args.output.mkdir(parents=True)
        for subdirectory in ("peaks", "figures"):
            (args.output / subdirectory).mkdir()
        for (sample, setting), records in peak_sets.items():
            source = source_path(args.results, sample, setting)
            stem = args.output / "peaks" / f"{sample}.{setting}.and"
            Path(f"{stem}{source.suffix}").write_text("".join(record["line"] + "\n" for record in records))
            Path(f"{stem}.bed").write_text("".join(f"{record['chrom']}\t{record['start']}\t{record['end']}\t{record['name']}\n" for record in records))
        write_tsv(args.output / "summary.tsv", summary, list(summary[0]))
        write_tsv(args.output / "fe_sensitivity.tsv", sensitivity, list(sensitivity[0]))
        write_tsv(args.output / "windows.tsv", windows, list(windows[0]))
        ymax = make_figures(args.output, peak_sets, args.samples, tracks, windows)
    finally:
        for track in tracks.values():
            track.close()
    manifest = dict(sources=sources, thresholds=THRESHOLDS, fe_exclusion=None, broad_interpretation="full outer interval",
                    window_rule="Merge union of all eight retained sets; choose nearest width to Q25/Q50/Q75, lexical ties, non-overlapping 20 kb windows on shared equal-length bigWig contigs.",
                    quantile_method="numpy linear", signal="exact mean in up to 1000 bins; missing bins zero", cpm_ymax=ymax,
                    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    versions=dict(python=platform.python_version(), numpy=np.__version__, matplotlib=matplotlib.__version__, pyBigWig=pyBigWig.__version__))
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
