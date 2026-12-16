#!/usr/bin/env python3
"""Keep FastQC stage and read-mate labels distinct in MultiQC reports."""

import argparse
from collections import Counter
import csv
from importlib.resources import files
import json
from pathlib import Path
import re
import zipfile

import yaml


def collect_fastqc_reports(root):
    reports = []
    directories = sorted(path for path in root.rglob("*")
                         if path.name.endswith((".raw_fastqc", ".trimmed_fastqc")) and path.is_dir())
    paths = (path for directory in directories for path in sorted(directory.rglob("*_fastqc.zip")))
    for path in paths:
        directory = next((parent for parent in path.parents
                          if parent.name.endswith((".raw_fastqc", ".trimmed_fastqc"))), None)
        if directory is None:
            continue
        stage = "raw" if directory.name.endswith(".raw_fastqc") else "trimmed"
        sample = directory.name.removesuffix(f".{stage}_fastqc")
        with zipfile.ZipFile(path) as archive:
            member = next(name for name in archive.namelist() if name.endswith("/fastqc_data.txt"))
            text = archive.read(member).decode()
        filename_match = re.search(r"^Filename\t(.+)$", text, re.MULTILINE)
        if filename_match is None:
            raise ValueError(f"Missing Filename in {path}")
        filename = filename_match.group(1).strip()
        mate_match = re.search(r"(?:^|[._-])R([12])(?:[._-]|$)", filename)
        if mate_match is None:
            raise ValueError(f"Cannot identify R1/R2 in {filename}")
        stem = re.sub(r"\.(?:fastq|fq)(?:\.gz)?$", "", filename)
        reports.append({"sample": sample, "stage": stage, "mate": f"R{mate_match.group(1)}",
                        "filename": filename, "stem": stem, "source": str(path)})
    if not reports:
        raise ValueError(f"No raw/trimmed FastQC ZIP reports found under {root}")
    group_counts = Counter((row["sample"], row["stage"], row["mate"]) for row in reports)
    for row in reports:
        row["label"] = f"{row['sample']} | {row['stage']} | {row['mate']}"
        if group_counts[row["sample"], row["stage"], row["mate"]] > 1:
            row["label"] += f" | {row['stem']}"
    return reports


def make_config(reports, defaults):
    replacements = {}
    for row in reports:
        for alias in (row["filename"], row["stem"]):
            if alias in replacements and replacements[alias] != row["label"]:
                raise ValueError(f"Ambiguous FastQC filename: {alias}")
            replacements[alias] = row["label"]
    return {
        "fn_clean_exts": [entry for entry in defaults["fn_clean_exts"] if entry != ".trim"],
        "sample_names_replace": replacements,
        "sample_names_replace_exact": True,
        "table_sample_merge": {},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    args = parser.parse_args()
    defaults = yaml.safe_load(files("multiqc").joinpath("config_defaults.yaml").read_text())
    reports = collect_fastqc_reports(args.root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(make_config(reports, defaults), indent=2) + "\n")
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    with args.manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["label", "sample", "stage", "mate", "filename", "source"], delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(reports)
    print(f"Prepared {len(reports)} distinct FastQC labels")


if __name__ == "__main__":
    main()
