#!/usr/bin/env python3
"""Prepare common stranded TSS regions and calculate insertion-based library QC."""

import argparse
from array import array
import collections
import csv
import json
from pathlib import Path

import numpy as np
import pysam

from make_deeptools_regions import write_regions


def prepare_regions(annotation, bam, output, mitochondrial_contig, flank=2000, background_width=100, center_half_width=50):
    if flank < 1 or not 1 <= background_width <= flank or not 0 <= center_half_width < flank - background_width:
        raise ValueError("TSS center and background windows must be positive, nonoverlapping and inside the flank")
    output.mkdir(parents=True, exist_ok=True)
    write_regions(annotation, bam, output / "gene_body.bed")
    with pysam.AlignmentFile(bam, "rb") as alignments:
        references = dict(zip(alignments.references, alignments.lengths))
    if mitochondrial_contig not in references:
        raise ValueError("Mitochondrial contig is absent from the BAM reference")
    rejected = collections.Counter()
    sites = set()
    with (output / "gene_body.bed").open() as handle:
        for line in handle:
            chromosome, start, end, name, score, strand = line.rstrip().split("\t")
            position = int(start) if strand == "+" else int(end) - 1
            if chromosome == mitochondrial_contig:
                rejected["mitochondrial_gene_rows"] += 1
            elif position < flank or position + flank >= references[chromosome]:
                rejected["incomplete_window_gene_rows"] += 1
            elif (chromosome, position, strand) in sites:
                rejected["duplicate_tss_gene_rows"] += 1
            else:
                sites.add((chromosome, position, strand))
    if not sites:
        raise ValueError("No nuclear TSS has a complete flanking window; check the annotation and TSS flank")
    with (output / "tss.bed").open("w") as handle:
        for index, (chromosome, position, strand) in enumerate(sorted(sites), 1):
            handle.write(f"{chromosome}\t{position}\t{position + 1}\ttss_{index}\t0\t{strand}\n")
    metadata = {
        "references": references, "mitochondrial_contig": mitochondrial_contig,
        "flank": flank, "background_width": background_width, "center_half_width": center_half_width,
        "eligible_tss": len(sites), "excluded_gene_rows": dict(rejected),
        "annotation_source": str(annotation),
        "tss_definition": "Gene-level TSS from gene features, with the existing transcript fallback when gene features are absent. Zero-based start on +; end-1 on -. Deduplicate by chromosome, position and strand. Exclude mitochondrial and incomplete-window TSS.",
    }
    (output / "regions_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


def insertion_site(read, plus_shift=4, minus_shift=5):
    return read.reference_end - minus_shift if read.is_reverse else read.reference_start + plus_shift


def aggregate_cuts(cuts, sites, flank):
    profile = np.zeros(2 * flank + 1, dtype=np.int64)
    cuts = np.sort(cuts)
    for position, strand in sites:
        first, last = np.searchsorted(cuts, [position - flank, position + flank + 1])
        relative = cuts[first:last] - position
        if strand == "-":
            relative = -relative
        profile += np.bincount(relative + flank, minlength=len(profile))
    return profile


def score_profile(profile, flank, background_width, center_half_width):
    background = float(np.mean(np.concatenate((profile[:background_width], profile[-background_width:]))))
    center = float(np.mean(profile[flank - center_half_width:flank + center_half_width + 1]))
    score = center / background if background else None
    normalized = profile / background if background else np.full(len(profile), np.nan)
    return score, background, center, normalized


def sample_metrics(sample, bam, filter_metrics, regions, output, plus_shift=4, minus_shift=5):
    metadata = json.loads((regions / "regions_metadata.json").read_text())
    flank = metadata["flank"]
    sites = collections.defaultdict(list)
    with (regions / "tss.bed").open() as handle:
        for line in handle:
            chromosome, start, end, name, score, strand = line.rstrip().split("\t")
            sites[chromosome].append((int(start), strand))
    profile = np.zeros(2 * flank + 1, dtype=np.int64)
    considered = out_of_bounds = 0
    with pysam.AlignmentFile(bam, "rb") as alignments:
        if dict(zip(alignments.references, alignments.lengths)) != metadata["references"]:
            raise ValueError("Sample BAM reference lengths differ from the common TSS reference")
        for chromosome, chromosome_sites in sites.items():
            cuts = array("q")
            for read in alignments.fetch(chromosome):
                if read.is_unmapped or read.is_secondary or read.is_supplementary:
                    continue
                site = insertion_site(read, plus_shift, minus_shift)
                if 0 <= site < metadata["references"][chromosome]:
                    cuts.append(site)
                else:
                    out_of_bounds += 1
            considered += len(cuts)
            profile += aggregate_cuts(np.frombuffer(cuts, dtype=np.int64), chromosome_sites, flank)
    score, background, center, normalized = score_profile(
        profile, flank, metadata["background_width"], metadata["center_half_width"])
    with filter_metrics.open() as handle:
        metrics = {row["metric"]: int(row["value"]) for row in csv.DictReader(handle, delimiter="\t")}
    mapped = metrics.get("prefilter_complete_mapped_pairs")
    mitochondrial = metrics.get("prefilter_mitochondrial_pairs")
    duplicates = metrics.get("prefilter_duplicate_pairs")
    if mapped is not None and mitochondrial is not None and not 0 <= mitochondrial <= mapped:
        raise ValueError("Invalid prefilter mitochondrial pair counts")
    mitochondrial_pct = 100 * mitochondrial / mapped if mapped and mitochondrial is not None else None
    if mapped is not None and duplicates is not None and not 0 <= duplicates <= mapped:
        raise ValueError("Invalid prefilter duplicate pair counts")
    duplicate_pct = 100 * duplicates / mapped if mapped and duplicates is not None else None
    output.mkdir(parents=True, exist_ok=True)
    with (output / "tss_profile.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["distance_bp", "insertions", "normalized_insertions"])
        writer.writerows((offset - flank, int(count), float(value) if np.isfinite(value) else "NA")
                         for offset, (count, value) in enumerate(zip(profile, normalized)))
    summary = {
        "sample_id": sample, "tss_enrichment_score": score,
        "tss_background_mean": background, "tss_center_mean": center,
        "tss_status": "available" if score is not None else "No flank insertions; enrichment is undefined",
        "tss_regions": metadata, "insertions_considered_on_tss_contigs": considered,
        "shifted_insertions_out_of_bounds": out_of_bounds,
        "prefilter_complete_mapped_pairs": mapped, "prefilter_mitochondrial_pairs": mitochondrial,
        "prefilter_duplicate_pairs": duplicates,
        "mitochondrial_mapped_pair_pct": mitochondrial_pct,
        "duplicate_pair_pct": duplicate_pct,
        "duplicate_status": "available" if duplicate_pct is not None else
            "No mapped pairs" if mapped == 0 else "Prefilter pair counts unavailable; rerun filtering",
        "mitochondrial_status": "available" if mitochondrial_pct is not None else
            "No mapped pairs" if mapped == 0 else "Prefilter pair counts unavailable; rerun filtering",
        "retained_fragments": metrics["pairs_retained"],
        "tn5_shift_plus": plus_shift, "tn5_shift_minus": minus_shift,
        "insertion_definition": f"Zero-based cut site: reference_start+{plus_shift} for forward reads; reference_end-{minus_shift} for reverse reads (exclusive reference_end). Both mates contribute, using unchanged filtered BAMs. Shift is applied only in memory for TSS QC.",
        "score_definition": "Mean aggregate insertions across the inclusive center window divided by mean insertions across the two outer background windows. No pseudocount or smoothing in the score. This is a project-defined metric, not an ENCODE-equivalent score.",
        "mitochondrial_definition": "Complete primary read1/read2 pairs with both records mapped, counted after duplicate marking before any pair filter. Numerator: either record maps to the mitochondrial contig. Duplicates and interchromosomal pairs are included; incomplete/ambiguous, nonprimary and any-unmapped pairs are excluded.",
        "sources": {"bam": str(bam), "filter_metrics": str(filter_metrics), "regions": str(regions)},
        "versions": {"numpy": np.__version__, "pysam": pysam.__version__},
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare")
    prepare.add_argument("--annotation", type=Path, required=True)
    prepare.add_argument("--bam", type=Path, required=True)
    prepare.add_argument("--mitochondrial-contig", required=True)
    prepare.add_argument("--flank", type=int, default=2000)
    prepare.add_argument("--background-width", type=int, default=100)
    prepare.add_argument("--center-half-width", type=int, default=50)
    calculate = commands.add_parser("sample")
    calculate.add_argument("--sample", required=True)
    calculate.add_argument("--bam", type=Path, required=True)
    calculate.add_argument("--filter-metrics", type=Path, required=True)
    calculate.add_argument("--regions", type=Path, required=True)
    calculate.add_argument("--tn5-shift-plus", type=int, default=4)
    calculate.add_argument("--tn5-shift-minus", type=int, default=5)
    for command in (prepare, calculate):
        command.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare_regions(args.annotation, args.bam, args.output, args.mitochondrial_contig,
                        args.flank, args.background_width, args.center_half_width)
    else:
        sample_metrics(args.sample, args.bam, args.filter_metrics, args.regions, args.output,
                       args.tn5_shift_plus, args.tn5_shift_minus)


if __name__ == "__main__":
    main()
