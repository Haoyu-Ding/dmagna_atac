#!/usr/bin/env python3
"""Render run-level sequential filtering tables from staged per-sample metrics."""

import argparse
import csv
import json
import os
import textwrap
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path.cwd() / ".matplotlib"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


LABELS = {
    "incomplete_or_ambiguous": "incomplete / ambiguous",
    "unmapped": "unmapped",
    "duplicate": "duplicate",
    "qc_fail": "QC-fail",
    "multi_mapped": "multi-mapping",
    "mapping_quality_unavailable": "MAPQ unavailable",
    "mapping_quality_below_minimum": "below minimum MAPQ",
    "missing_NM": "missing-NM",
    "missing_or_invalid_CIGAR": "invalid-CIGAR",
    "different_chromosomes": "interchromosomal",
    "not_FR_orientation": "non-FR",
    "mitochondrial": "mitochondrial",
}


def read_table(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_table(path, header, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def load_samples(samples):
    if not samples or len({sample["sample_id"] for sample in samples}) != len(samples):
        raise ValueError("Expected a nonempty list of unique samples")
    loaded = []
    expected_steps = None
    for sample in samples:
        rows = read_table(sample["steps"])
        metrics = {row["metric"]: int(row["value"]) for row in read_table(sample["metrics"])}
        if not rows:
            raise ValueError(f"Empty filtering steps: {sample['sample_id']}")
        steps = [(row["order"], row["step"], row["criterion"]) for row in rows]
        if expected_steps is not None and steps != expected_steps:
            raise ValueError("Samples have inconsistent filtering steps or criteria")
        expected_steps = steps
        remaining = metrics["pairs_seen"]
        for order, row in enumerate(rows, 1):
            if int(row["order"]) != order or int(row["input_pairs"]) != remaining:
                raise ValueError(f"Broken sequential counts: {sample['sample_id']}")
            if row["status"] == "applied":
                removed = int(row["removed_pairs"])
                if removed < 0 or removed > remaining:
                    raise ValueError("Invalid removed-pair count")
                remaining -= removed
            elif row["status"] != "not_applied" or row["removed_pairs"] != "NA":
                raise ValueError("Invalid filtering status")
            if int(row["remaining_pairs"]) != remaining:
                raise ValueError(f"Broken remaining-pair count: {sample['sample_id']}")
        if remaining != metrics["pairs_retained"] or remaining < 0:
            raise ValueError(f"Filtering metrics disagree: {sample['sample_id']}")
        loaded.append((sample["sample_id"], rows, metrics))
    return loaded


def step_label(row):
    if row["step"] == "blacklist":
        return "Blacklist"
    return LABELS.get(row["step"], row["criterion"])


def render_table(title, subtitle, header, rows, highlights, note):
    figure, axis = plt.subplots(figsize=(14, 10))
    axis.axis("off")
    figure.subplots_adjust(left=0.035, right=0.97, top=0.85, bottom=0.20)
    figure.text(0.04, 0.94, title, fontsize=21, color="#183b56")
    figure.text(0.04, 0.90, subtitle, fontsize=10, color="#435366")
    formatted = [[textwrap.fill(str(row[0]), 48), *row[1:]] for row in rows]
    widths = [0.42] + [0.58 / (len(header) - 1)] * (len(header) - 1)
    table = axis.table(cellText=formatted, colLabels=header, colWidths=widths,
                       cellLoc="right", loc="center", bbox=[0, 0, 1, 1])
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    for (row_index, column_index), cell in table.get_celld().items():
        cell.set_edgecolor("white")
        if row_index == 0:
            cell.set_facecolor("#183b56")
            cell.get_text().set_color("white")
            cell.get_text().set_weight("bold")
        else:
            cell.set_facecolor("#dceee7" if row_index - 1 in highlights else
                               ("#f0f4f8" if row_index % 2 else "white"))
        if column_index == 0:
            cell.get_text().set_ha("left")
        elif row_index == 0:
            cell.get_text().set_text(textwrap.fill(header[column_index], 18))
    figure.text(0.04, 0.10, textwrap.fill(note, 145), fontsize=10,
                color="#435366", va="top")
    return figure


def make_report(manifest, output):
    samples = load_samples(manifest["samples"])
    output.mkdir(parents=True, exist_ok=True)
    names = [sample[0] for sample in samples]
    first_steps = samples[0][1]
    remaining = [["Input pairs", *[sample[2]["pairs_seen"] for sample in samples]]]
    removed = []
    for index, row in enumerate(first_steps):
        statuses = [sample[1][index]["status"] for sample in samples]
        label = step_label(row)
        if all(status == "not_applied" for status in statuses):
            label += ": not applied"
        remaining.append([f"After {label}" if "not applied" not in label else label,
                          *[int(sample[1][index]["remaining_pairs"]) for sample in samples]])
        removed.append([label, *[sample[1][index]["removed_pairs"] for sample in samples]])
    percentages = [100 * sample[2]["pairs_retained"] / sample[2]["pairs_seen"]
                   if sample[2]["pairs_seen"] else None for sample in samples]
    remaining.extend([
        ["Final retained / input pairs (%)", *[f"{value:.2f}" if value is not None else "NA" for value in percentages]],
        ["Final reads (= 2 x retained pairs)", *[2 * sample[2]["pairs_retained"] for sample in samples]],
    ])
    write_table(output / "remaining_pairs.tsv", ["Filtering stage", *names], remaining)
    write_table(output / "removed_pairs.tsv", ["Filtering criterion", *names], removed)
    fields = list(first_steps[0])
    write_table(output / "filter_steps.tsv", ["sample_id", *fields],
                [[name, *[row[field] for field in fields]] for name, rows, metrics in samples for row in rows])
    settings = manifest.get("settings", {})
    mqc_fields = ["Sample", "input_pairs", "retained_pairs", "retained_pct", "min_mapq",
                  "pairs_removed_at_mapq_step"]
    write_table(output / "filtering_qc_summary_mqc.tsv", mqc_fields,
                [[name, metrics["pairs_seen"], metrics["pairs_retained"],
                  f"{100 * metrics['pairs_retained'] / metrics['pairs_seen']:.6f}" if metrics["pairs_seen"] else "NA",
                  settings.get("min_mapq", "NA"),
                  next((row["removed_pairs"] for row in rows if row["step"] == "mapping_quality_below_minimum"), "NA")]
                 for name, rows, metrics in samples])
    last_applied = [index + 1 for index, row in enumerate(first_steps) if row["status"] == "applied"]
    subtitle = f"Adapters R1 / R2: {settings.get('adapter_r1', 'unspecified')} / {settings.get('adapter_r2', 'unspecified')}"
    with PdfPages(output / "filtering_summary.pdf") as pdf:
        for start in range(0, len(names), 6):
            selected = list(range(start + 1, min(start + 6, len(names)) + 1))
            header = ["Filtering stage", *names[start:start + 6]]
            suffix = f"_{start // 6 + 1:02d}" if len(names) > 6 else ""
            for filename, title, data, highlights, note in [
                ("sequential_filtering", "Sequential filtering", remaining,
                 last_applied[-1:] + [len(remaining) - 2, len(remaining) - 1],
                 "Remaining read pairs after each step. One pair = two reads. Input pairs are query-name groups with at least one primary record entering BAM filtering, not raw FASTQ pairs. N/A indicates an unavailable value."),
                ("pairs_removed", "Pairs removed at each step", removed, [],
                 "Sequential losses depend on filter order: each pair is assigned to its first failing step. N/A means the filter was not applied. NM: edit distance; TLEN: template length; FR: forward-reverse orientation."),
            ]:
                formatted = []
                for row in data:
                    values = [row[column] for column in selected]
                    formatted.append([row[0], *["N/A" if value == "NA" else
                                      f"{int(value):,}" if str(value).isdigit() else value for value in values]])
                header[0] = "Filtering criterion" if filename == "pairs_removed" else "Filtering stage"
                figure = render_table(title, subtitle, header, formatted, highlights, note)
                pdf.savefig(figure)
                figure.savefig(output / f"{filename}{suffix}.png", dpi=180)
                plt.close(figure)
    (output / "report_metadata.json").write_text(json.dumps({
        "samples": names, "settings": settings, "matplotlib": matplotlib.__version__,
        "input_definition": "Query-name groups with at least one primary record entering BAM filtering.",
        "loss_definition": "Sequential first-failure pair counts, not overlapping failure totals.",
        "sources": manifest["samples"],
    }, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    make_report(json.loads(args.manifest.read_text()), args.output)


if __name__ == "__main__":
    main()
