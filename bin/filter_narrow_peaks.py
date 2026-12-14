#!/usr/bin/env python3
"""Select nested weak/strong narrow peaks using joint p/q score thresholds."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


def select_peaks(peaks, summits, output, strength, p_weak, p_strong, q_weak, q_strong):
    if not all(math.isfinite(value) and 0 < value < 1
               for value in (p_weak, p_strong, q_weak, q_strong)):
        raise ValueError("All p/q cutoffs must be finite and between 0 and 1")
    if not (p_strong < p_weak and q_strong < q_weak):
        raise ValueError("Strong cutoffs must be lower than weak cutoffs")
    thresholds = {"weak": (p_weak, q_weak), "strong": (p_strong, q_strong)}
    selected = {level: [] for level in thresholds}
    seen = set()
    candidates = 0
    with peaks.open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 10:
                raise ValueError(f"{peaks}:{number}: expected 10 narrowPeak fields")
            start, end, offset = int(fields[1]), int(fields[2]), int(fields[9])
            p_score, q_score = float(fields[7]), float(fields[8])
            if start < 0 or end <= start or not 0 <= offset < end - start:
                raise ValueError(f"{peaks}:{number}: invalid interval or summit offset")
            if not all(math.isfinite(value) for value in (p_score, q_score)):
                raise ValueError(f"{peaks}:{number}: nonfinite p/q score")
            if fields[3] in seen:
                raise ValueError(f"{peaks}:{number}: duplicate peak name {fields[3]}")
            seen.add(fields[3])
            candidates += 1
            for level, (p_cutoff, q_cutoff) in thresholds.items():
                if p_score >= -math.log10(p_cutoff) and q_score >= -math.log10(q_cutoff):
                    selected[level].append((fields, line.rstrip("\n")))
    summit_rows = {}
    with summits.open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 5 or fields[3] in summit_rows:
                raise ValueError(f"{summits}:{number}: invalid or duplicate BED5 summit")
            summit_rows[fields[3]] = (fields, line.rstrip("\n"))
    levels = list(thresholds) if strength == "both" else [strength]
    for level in levels:
        for fields, _line in selected[level]:
            summit = summit_rows.get(fields[3])
            if summit is None:
                raise ValueError(f"No summit for retained peak {fields[3]}")
            summit_fields = summit[0]
            position = int(fields[1]) + int(fields[9])
            if (summit_fields[0] != fields[0] or int(summit_fields[1]) != position
                    or int(summit_fields[2]) != position + 1):
                raise ValueError(f"Summit disagrees with narrowPeak offset for {fields[3]}")
    output.mkdir(parents=True, exist_ok=True)
    for level in levels:
        with (output / f"{level}.narrowPeak").open("w") as peak_output, (
            output / f"{level}.summits.bed"
        ).open("w") as summit_output:
            for fields, line in selected[level]:
                peak_output.write(line + "\n")
                summit_output.write(summit_rows[fields[3]][1] + "\n")
    with (output / "pq_filter_metrics.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["strength", "p_cutoff", "q_cutoff", "candidate_peaks", "retained_peaks", "removed_peaks"])
        for level in levels:
            retained = len(selected[level])
            writer.writerow([level, *thresholds[level], candidates, retained, candidates - retained])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peaks", type=Path, required=True)
    parser.add_argument("--summits", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--strength", choices=("weak", "strong", "both"), default="both")
    parser.add_argument("--p-weak", type=float, default=1e-4)
    parser.add_argument("--p-strong", type=float, default=1e-5)
    parser.add_argument("--q-weak", type=float, default=0.10)
    parser.add_argument("--q-strong", type=float, default=0.05)
    args = parser.parse_args()
    try:
        select_peaks(args.peaks, args.summits, args.output, args.strength,
                     args.p_weak, args.p_strong, args.q_weak, args.q_strong)
    except (OSError, ValueError) as error:
        parser.exit(1, f"ERROR: narrow peak filtering failed: {error}\n")


if __name__ == "__main__":
    main()
