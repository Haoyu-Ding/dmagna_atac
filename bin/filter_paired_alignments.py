#!/usr/bin/env python3
"""Filter paired-end BAM alignments as complete fragments."""

from __future__ import annotations

import argparse
import csv
import itertools
import sys
from collections import Counter
from pathlib import Path

import pysam


def _edit_distance(read: pysam.AlignedSegment) -> int | None:
    try:
        return int(read.get_tag("NM"))
    except KeyError:
        return None


def _is_multimapped(read: pysam.AlignedSegment) -> bool:
    try:
        return int(read.get_tag("NH")) > 1
    except KeyError:
        return False


PAIR_STEPS = (
    "incomplete_or_ambiguous", "unmapped", "duplicate", "qc_fail", "multi_mapped",
    "mapping_quality_unavailable", "mapping_quality_below_minimum",
    "missing_NM", "NM_over_limit", "missing_or_invalid_CIGAR", "aligned_length_below_minimum",
    "insert_size_over_limit", "different_chromosomes", "not_FR_orientation", "mitochondrial",
)
LENGTH_METRICS = ("read_length", "aligned_query_length", "soft_clipped_bases")


def _cigar_status(read: pysam.AlignedSegment) -> str:
    cigar = read.cigartuples
    if not cigar:
        return "missing"
    if any(operation not in range(9) or length <= 0 for operation, length in cigar):
        return "invalid"
    query_length = sum(length for operation, length in cigar if operation in (0, 1, 4, 7, 8))
    if read.query_length and read.query_length != query_length:
        return "invalid"
    return "available"


def _lengths(read: pysam.AlignedSegment) -> tuple[int, int, int]:
    cigar = read.cigartuples
    return (
        sum(length for operation, length in cigar if operation in (0, 1, 4, 7, 8)),
        sum(length for operation, length in cigar if operation in (0, 1, 7, 8)),
        sum(length for operation, length in cigar if operation == 4),
    )


def _collect_diagnostics(read, summary, histograms):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        return
    summary["mapped_primary_reads"] += 1
    summary["duplicate_reads"] += int(read.is_duplicate)
    summary["MAPQ_unavailable_reads"] += int(read.mapping_quality == 255)
    histograms["mapping_quality"][read.mapping_quality] += 1
    summary["reads_with_soft_clipping"] += int(
        any(operation == 4 for operation, _length in (read.cigartuples or []))
    )
    status = _cigar_status(read)
    summary[f"CIGAR_{status}_reads"] += 1
    if status == "available":
        for metric, length in zip(LENGTH_METRICS, _lengths(read)):
            histograms[metric][length] += 1
    distance = _edit_distance(read)
    if distance is None:
        summary["NM_missing_reads"] += 1
    else:
        summary["NM_available_reads"] += 1
        histograms["NM_edit_distance"][distance] += 1
        for threshold in range(2, 7):
            summary[f"NM_gt_{threshold}_reads"] += int(distance > threshold)


def _percent(count, total):
    return 100 * count / total if total else 0.0


def _write_tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _write_diagnostics(prefix, summary, histograms, mapq_eligible_pairs, min_mapq):
    total = summary["mapped_primary_reads"]
    summary["MAPQ_below_minimum_reads"] = sum(
        count for quality, count in histograms["mapping_quality"].items() if quality < min_mapq
    )
    metrics = (
        "mapped_primary_reads", "duplicate_reads", "reads_with_soft_clipping",
        "MAPQ_unavailable_reads", "MAPQ_below_minimum_reads",
        "CIGAR_available_reads", "CIGAR_missing_reads", "CIGAR_invalid_reads",
        "NM_available_reads", "NM_missing_reads",
        *(f"NM_gt_{threshold}_reads" for threshold in range(2, 7)),
    )
    _write_tsv(Path(f"{prefix}.summary.tsv"),
               ["metric", "read_count", "denominator_mapped_primary_reads", "pct_of_mapped_primary_reads"],
               ((metric, summary[metric], total, f"{_percent(summary[metric], total):.6f}")
                for metric in metrics))
    _write_tsv(Path(f"{prefix}.counts.tsv"),
               ["metric", "value", "read_count", "denominator_mapped_primary_reads", "pct_of_mapped_primary_reads"],
               ((metric, value, count, total, f"{_percent(count, total):.6f}")
                for metric, histogram in histograms.items() for value, count in sorted(histogram.items())))
    eligible_pair_count = sum(mapq_eligible_pairs.values())
    sweep_thresholds = sorted({0, 1, 10, 20, 30, 40, 50, 60, min_mapq})
    sweep_rows = []
    for threshold in sweep_thresholds:
        retained = sum(count for quality, count in mapq_eligible_pairs.items() if quality >= threshold)
        sweep_rows.append((threshold, retained, eligible_pair_count,
                           f"{_percent(retained, eligible_pair_count):.6f}"))
    _write_tsv(Path(f"{prefix}.mapq_sensitivity.tsv"),
               ["min_mapq", "pairs_retained_at_threshold", "otherwise_retainable_pairs_with_available_mapq",
                "pct_of_otherwise_retainable_pairs_with_available_mapq"], sweep_rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(2, 3, figsize=(15, 8))
    titles = ("Read length (excluding hard clips)", "Aligned query length (M+I+=+X)",
              "Soft-clipped bases (both ends)", "NM edit distance (substitutions + indels)",
              "Mapping quality before filtering")
    for axis, (metric, histogram), title in zip(axes.flat, histograms.items(), titles):
        values = sorted(histogram)
        if values:
            if metric == "mapping_quality":
                display_values = list(range(61))
                display_counts = [sum(count for quality, count in histogram.items() if quality == value)
                                  for value in display_values]
                display_values.extend((62, 64))
                display_counts.extend((sum(count for quality, count in histogram.items() if 60 < quality < 255),
                                       histogram.get(255, 0)))
                axis.bar(display_values, [_percent(count, total) for count in display_counts], color="0.35")
                if 0 <= min_mapq <= 60:
                    axis.axvline(min_mapq, color="#c0392b", linestyle="--", linewidth=1.5,
                                 label=f"selected minimum = {min_mapq}")
                    axis.legend(fontsize=8)
                axis.set_xticks([0, 10, 20, 30, 40, 50, 60, 62, 64],
                                ["0", "10", "20", "30", "40", "50", "60", ">60", "255\nunavailable"])
                axis.set_xlim(-1, 66)
                axis.set_xlabel("MAPQ (255 = unavailable)")
                axis.text(0.99, 0.96, f"selected minimum = {min_mapq}", ha="right", va="top",
                          transform=axis.transAxes, fontsize=8)
            else:
                axis.bar(values, [_percent(histogram[value], total) for value in values], color="0.35")
        else:
            axis.text(0.5, 0.5, "No available observations", ha="center", transform=axis.transAxes)
        if metric != "mapping_quality":
            axis.set_xlabel("Edit distance" if metric == "NM_edit_distance" else "Length (bp)")
        axis.set(title=title, ylabel="Mapped primary reads (%)")
        axis.set_ylim(bottom=0)
        axis.spines[["top", "right"]].set_visible(False)
    sweep_axis = axes.flat[-1]
    if eligible_pair_count:
        retained = [
            sum(count for quality, count in mapq_eligible_pairs.items() if quality >= threshold)
            for threshold in sweep_thresholds
        ]
        sweep_axis.plot(sweep_thresholds,
                        [100 * count / eligible_pair_count for count in retained],
                        marker="o", color="#0072B2")
        sweep_axis.axvline(min_mapq, color="#c0392b", linestyle="--", linewidth=1.5)
        sweep_axis.set(title="Expected retention by MAPQ threshold",
                       xlabel="Minimum MAPQ", ylabel="Otherwise-retainable pairs with MAPQ available (%)")
        sweep_axis.set_ylim(bottom=0, top=100)
        sweep_axis.spines[["top", "right"]].set_visible(False)
    else:
        sweep_axis.text(0.5, 0.5, "No pairs pass the other filters", ha="center", transform=sweep_axis.transAxes)
        sweep_axis.set_axis_off()
    figure.suptitle(f"{prefix.name}\nBefore pair filtering; duplicates included; R1/R2 counted separately\n"
                   f"Denominator: {total:,} mapped primary reads; MAPQ 255 means unavailable; "
                   "missing/invalid values excluded from bars",
                   fontsize=10)
    figure.tight_layout(rect=(0, 0, 1, 0.92))
    for extension in ("png", "pdf"):
        figure.savefig(f"{prefix}.{extension}", dpi=200)
    plt.close(figure)


def _is_fr_pair(read1: pysam.AlignedSegment, read2: pysam.AlignedSegment) -> bool:
    if read1.is_unmapped or read2.is_unmapped:
        return False
    if read1.reference_start < read2.reference_start:
        left, right = read1, read2
    elif read2.reference_start < read1.reference_start:
        left, right = read2, read1
    elif read1.template_length > 0:
        left, right = read1, read2
    elif read2.template_length > 0:
        left, right = read2, read1
    else:
        left, right = (read1, read2) if read1.is_read1 else (read2, read1)
    return not left.is_reverse and right.is_reverse


def _pair_failures(
    read1: pysam.AlignedSegment,
    read2: pysam.AlignedSegment,
    mitochondrial_contig: str,
    max_mismatches: int,
    max_insert_size: int,
    min_aligned_length: int = 50,
    min_mapq: int = 1,
) -> list[str]:
    failures: list[str] = []
    pair = (read1, read2)

    if any(read.is_unmapped or read.mate_is_unmapped for read in pair):
        failures.append("unmapped")
    if any(read.is_duplicate for read in pair):
        failures.append("duplicate")
    if any(read.is_qcfail for read in pair):
        failures.append("qc_fail")
    if any(_is_multimapped(read) for read in pair):
        failures.append("multi_mapped")
    if any(read.mapping_quality == 255 for read in pair):
        failures.append("mapping_quality_unavailable")
    if any(read.mapping_quality < min_mapq for read in pair):
        failures.append("mapping_quality_below_minimum")
    distances = [_edit_distance(read) for read in pair]
    if any(distance is None for distance in distances):
        failures.append("missing_NM")
    if any(distance is not None and distance > max_mismatches for distance in distances):
        failures.append("NM_over_limit")
    cigar_statuses = [_cigar_status(read) for read in pair]
    if any(status != "available" for status in cigar_statuses):
        failures.append("missing_or_invalid_CIGAR")
    if any(status == "available" and _lengths(read)[1] < min_aligned_length
           for read, status in zip(pair, cigar_statuses)):
        failures.append("aligned_length_below_minimum")
    if max(abs(read1.template_length), abs(read2.template_length)) > max_insert_size:
        failures.append("insert_size_over_limit")
    if read1.reference_id != read2.reference_id:
        failures.append("different_chromosomes")
    if not _is_fr_pair(read1, read2):
        failures.append("not_FR_orientation")
    if any(
        read.reference_name == mitochondrial_contig
        or read.next_reference_name == mitochondrial_contig
        for read in pair
    ):
        failures.append("mitochondrial")
    return failures


def filter_bam(
    input_bam: Path,
    output_bam: Path,
    metrics_path: Path,
    mitochondrial_contig: str,
    max_mismatches: int,
    max_insert_size: int,
    min_aligned_length: int = 50,
    steps_path: Path | None = None,
    record_metrics_path: Path | None = None,
    diagnostics_prefix: Path | None = None,
    min_mapq: int = 1,
) -> None:
    if min_aligned_length < 1 or max_mismatches < 0 or max_insert_size < 1 or min_mapq < 0:
        raise ValueError("Minimum aligned length and maximum insert size must be positive; maximum NM and minimum MAPQ must be nonnegative")
    steps_path = steps_path or metrics_path.with_suffix(".steps.tsv")
    record_metrics_path = record_metrics_path or metrics_path.with_suffix(".records.tsv")
    diagnostics_prefix = diagnostics_prefix or metrics_path.with_suffix(".diagnostics")
    counts = Counter(dict.fromkeys(("pairs_seen", "pairs_removed", "pairs_retained", "pairs_incomplete_or_ambiguous",
                                   "prefilter_complete_mapped_pairs", "prefilter_mitochondrial_pairs",
                                   "prefilter_duplicate_pairs",
                                   *(f"pairs_failed_{step}" for step in PAIR_STEPS[1:])), 0))
    record_counts = Counter(dict.fromkeys(("alignment_records_seen", "non_primary_alignments_removed",
                                          "query_groups_without_primary"), 0))
    first_failures = Counter()
    mapq_eligible_pairs = Counter()
    summary = Counter()
    histograms = {metric: Counter() for metric in (*LENGTH_METRICS, "NM_edit_distance", "mapping_quality")}
    output_bam.parent.mkdir(parents=True, exist_ok=True)
    metrics_path.parent.mkdir(parents=True, exist_ok=True)

    with pysam.AlignmentFile(input_bam, "rb") as source, pysam.AlignmentFile(
        output_bam, "wb", template=source
    ) as destination:
        alignments = source.fetch(until_eof=True)
        for _query_name, group in itertools.groupby(alignments, key=lambda read: read.query_name):
            records = list(group)
            record_counts["alignment_records_seen"] += len(records)
            record_counts["non_primary_alignments_removed"] += sum(
                read.is_secondary or read.is_supplementary for read in records
            )
            for read in records:
                _collect_diagnostics(read, summary, histograms)

            primary = [
                read for read in records if not read.is_secondary and not read.is_supplementary
            ]
            if not primary:
                record_counts["query_groups_without_primary"] += 1
                continue
            counts["pairs_seen"] += 1
            read1s = [read for read in primary if read.is_paired and read.is_read1 and not read.is_read2]
            read2s = [read for read in primary if read.is_paired and read.is_read2 and not read.is_read1]
            if len(primary) != 2 or len(read1s) != 1 or len(read2s) != 1:
                counts["pairs_incomplete_or_ambiguous"] += 1
                counts["pairs_removed"] += 1
                first_failures["incomplete_or_ambiguous"] += 1
                continue

            first, second = read1s[0], read2s[0]
            if not first.is_unmapped and not second.is_unmapped:
                counts["prefilter_complete_mapped_pairs"] += 1
                if first.is_duplicate or second.is_duplicate:
                    counts["prefilter_duplicate_pairs"] += 1
                if mitochondrial_contig in (first.reference_name, second.reference_name):
                    counts["prefilter_mitochondrial_pairs"] += 1
            failures = _pair_failures(
                first,
                second,
                mitochondrial_contig,
                max_mismatches,
                max_insert_size,
                min_aligned_length,
                min_mapq,
            )
            for reason in failures:
                counts[f"pairs_failed_{reason}"] += 1
            if (not any(reason not in {"mapping_quality_below_minimum"} for reason in failures)
                    and first.mapping_quality != 255 and second.mapping_quality != 255):
                mapq_eligible_pairs[min(first.mapping_quality, second.mapping_quality)] += 1
            if failures:
                counts["pairs_removed"] += 1
                first_failures[failures[0]] += 1
                continue

            destination.write(first)
            destination.write(second)
            counts["pairs_retained"] += 1

    _write_tsv(metrics_path, ["metric", "value"], sorted(counts.items()))
    _write_tsv(record_metrics_path, ["metric", "value", "unit"],
               ((metric, value, "query_name_groups" if metric == "query_groups_without_primary" else "alignment_records")
                for metric, value in record_counts.items()))
    remaining = counts["pairs_seen"]
    rows = []
    criteria = {
        "NM_over_limit": f"any mate NM > {max_mismatches}",
        "aligned_length_below_minimum": f"any mate M+I+=+X < {min_aligned_length} bp",
        "insert_size_over_limit": f"max absolute TLEN > {max_insert_size} bp",
        "mapping_quality_below_minimum": f"either mate MAPQ < {min_mapq}",
        "mapping_quality_unavailable": "either mate MAPQ is 255 (unavailable)",
        "mitochondrial": f"read or mate reference is {mitochondrial_contig}",
    }
    for order, step in enumerate(PAIR_STEPS, 1):
        removed = first_failures[step]
        rows.append((order, step, "applied", remaining, removed, remaining - removed,
                     f"{_percent(removed, remaining):.6f}",
                     f"{_percent(remaining - removed, counts['pairs_seen']):.6f}",
                     criteria.get(step, step)))
        remaining -= removed
    rows.append((len(PAIR_STEPS) + 1, "blacklist", "not_applied", remaining, "NA", remaining,
                 "NA", f"{_percent(remaining, counts['pairs_seen']):.6f}", "no blacklist supplied"))
    _write_tsv(steps_path, ["order", "step", "status", "input_pairs", "removed_pairs", "remaining_pairs",
                            "removed_pct_of_input", "retained_pct_of_initial", "criterion"], rows)
    _write_diagnostics(diagnostics_prefix, summary, histograms, mapq_eligible_pairs, min_mapq)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--metrics", required=True, type=Path)
    parser.add_argument("--mitochondrial-contig", required=True)
    parser.add_argument("--max-nm", "--max-mismatches", dest="max_nm", type=int, default=6,
                        help="Maximum per-mate NM edit distance (substitutions + inserted/deleted bases; default: 6)")
    parser.add_argument("--min-aligned-length", type=int, default=50,
                        help="Minimum M+I+=+X query bases per mate (default: 50)")
    parser.add_argument("--min-mapq", type=int, default=1,
                        help="Minimum mapping quality for both mates (default: 1; MAPQ 255 is treated as unavailable in diagnostics)")
    parser.add_argument("--max-insert-size", type=int, default=2000,
                        help="Maximum absolute TLEN per pair (default: 2000)")
    parser.add_argument("--steps", type=Path)
    parser.add_argument("--record-metrics", type=Path)
    parser.add_argument("--diagnostics-prefix", type=Path)
    args = parser.parse_args()

    try:
        filter_bam(
            args.input,
            args.output,
            args.metrics,
            args.mitochondrial_contig,
            args.max_nm,
            args.max_insert_size,
            args.min_aligned_length,
            args.steps,
            args.record_metrics,
            args.diagnostics_prefix,
            args.min_mapq,
        )
    except (OSError, ValueError) as exc:
        print(f"ERROR: paired-alignment filtering failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
