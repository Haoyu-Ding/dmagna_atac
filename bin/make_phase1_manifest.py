#!/usr/bin/env python3
"""Record Phase 1 inputs and write a matching human-approval template."""

import argparse
import csv
import hashlib
import json
from pathlib import Path


def file_sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def make_manifest(sample_sheet, reference_manifest, multiqc_report, software_versions, settings,
                  pipeline_version, artifacts=None):
    with Path(sample_sheet).open(newline="", encoding="utf-8-sig") as handle:
        sample_metadata_by_id = {}
        for row in csv.DictReader(handle):
            sample_id = (row.get("sample_id") or "").strip()
            if sample_id:
                sample_metadata_by_id.setdefault(sample_id, {
                    "sample_id": sample_id,
                    **{column: (row.get(column) or "").strip()
                       for column in ("clone", "treatment", "replicate", "batch")},
                })
        samples = sorted(sample_metadata_by_id)
        sample_metadata = [sample_metadata_by_id[sample_id] for sample_id in samples]
    if not samples:
        raise ValueError("Validated sample sheet contains no samples")
    reference = json.loads(Path(reference_manifest).read_text())
    report_sha256 = file_sha256(multiqc_report)
    software_versions_sha256 = file_sha256(software_versions)
    identity = {
        "pipeline_version": pipeline_version,
        "species_name": reference["species_name"],
        "genome_name": reference["genome_name"],
        "samplesheet_sha256": file_sha256(sample_sheet),
        "reference_sha256": reference["reference_sha256"],
        "annotation_sha256": reference["annotation_sha256"],
        "bwa_index_files": reference["bwa_index_files"],
        "settings": settings,
        "multiqc_report_sha256": report_sha256,
        "software_versions_sha256": software_versions_sha256,
        "samples": samples,
        "sample_metadata": sample_metadata,
    }
    if artifacts is not None:
        artifacts = sorted(artifacts, key=lambda item: item['sample_id'])
        if [item['sample_id'] for item in artifacts] != samples:
            raise ValueError('Artifact inventory must contain exactly one entry for every validated sample')
        identity["artifacts"] = artifacts
    run_id = hashlib.sha256(json.dumps(identity, sort_keys=True, separators=(",", ":")).encode()).hexdigest()[:20]
    return {
        "phase1_run_id": run_id,
        "pipeline_version": pipeline_version,
        "species_name": reference["species_name"],
        "genome_name": reference["genome_name"],
        "reference": reference,
        "samplesheet_sha256": identity["samplesheet_sha256"],
        "samples": samples,
        "sample_metadata": sample_metadata,
        "settings": settings,
        "multiqc_report": str(multiqc_report),
        "multiqc_report_sha256": report_sha256,
        "software_versions": str(software_versions),
        "software_versions_sha256": software_versions_sha256,
        **({"artifacts": artifacts} if artifacts is not None else {}),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample-sheet", type=Path, required=True)
    parser.add_argument("--reference-manifest", type=Path, required=True)
    parser.add_argument("--multiqc-report", type=Path, required=True)
    parser.add_argument("--software-versions", type=Path, required=True)
    parser.add_argument("--settings", type=Path, required=True)
    parser.add_argument("--output-manifest", type=Path, required=True)
    parser.add_argument("--approval-template", type=Path, required=True)
    parser.add_argument("--pipeline-version", required=True)
    parser.add_argument("--artifact-spec", type=Path)
    parser.add_argument("--published-root", type=Path)
    args = parser.parse_args()
    try:
        settings = json.loads(args.settings.read_text())
        artifacts = None
        if args.artifact_spec:
            if not args.published_root or not args.published_root.is_absolute():
                raise ValueError("An absolute published-root is required for artifact inventory")
            artifacts = []
            spec = json.loads(args.artifact_spec.read_text())
            for sample in spec:
                record = {"sample_id": sample["sample_id"], "peaks": {}}
                for key in ("bam", "bai"):
                    source = Path(sample[key])
                    record[key] = {"path": str(args.published_root / "filtered_bam" / source.name),
                                   "sha256": file_sha256(source)}
                for directory in sample["peak_dirs"]:
                    for strength in ("strong", "weak"):
                        source = Path(directory) / f"{strength}.narrowPeak"
                        if source.is_file():
                            record["peaks"][strength] = {
                                "path": str(args.published_root / "peaks" / Path(directory).name / source.name),
                                "sha256": file_sha256(source)}
                artifacts.append(record)
        manifest = make_manifest(args.sample_sheet, args.reference_manifest, args.multiqc_report,
                                 args.software_versions, settings, args.pipeline_version, artifacts)
    except (OSError, json.JSONDecodeError, KeyError, ValueError) as exc:
        parser.error(str(exc))
    args.output_manifest.write_text(json.dumps(manifest, indent=2) + "\n")
    template = {
        "phase1_run_id": manifest["phase1_run_id"],
        "phase1_manifest_sha256": file_sha256(args.output_manifest),
        "approved": False,
        "reviewer": "",
        "approved_on": "",
        "comments": "",
    }
    args.approval_template.write_text(json.dumps(template, indent=2) + "\n")


if __name__ == "__main__":
    main()
