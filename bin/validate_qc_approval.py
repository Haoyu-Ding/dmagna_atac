#!/usr/bin/env python3
"""Require an explicit approval for the exact Phase 1 input set."""

import argparse
import hashlib
from datetime import date
import json
from pathlib import Path


def validate_approval(approval_path, manifest_path):
    approval = json.loads(Path(approval_path).read_text())
    manifest = json.loads(Path(manifest_path).read_text())
    if not manifest.get("phase1_run_id") or approval.get("phase1_run_id") != manifest.get("phase1_run_id"):
        raise ValueError("Approval does not match this Phase 1 run; use its approval template")
    if manifest.get("artifacts") is not None:
        checksum = hashlib.sha256(Path(manifest_path).read_bytes()).hexdigest()
        if approval.get("phase1_manifest_sha256") != checksum:
            raise ValueError("Approval manifest checksum does not match this Phase 1 manifest")
    if approval.get("approved") is not True:
        raise ValueError("Phase 1 is not approved; set approved to true after reviewing the QC report")
    if not str(approval.get("reviewer", "")).strip():
        raise ValueError("Approval must name a reviewer")
    approved_on = str(approval.get("approved_on", "")).strip()
    try:
        parsed_date = date.fromisoformat(approved_on)
    except ValueError as exc:
        raise ValueError("approved_on must be an ISO date (YYYY-MM-DD)") from exc
    if parsed_date.isoformat() != approved_on:
        raise ValueError("approved_on must be an ISO date (YYYY-MM-DD)")
    return {
        "phase1_run_id": manifest["phase1_run_id"],
        "approved": True,
        "reviewer": approval["reviewer"].strip(),
        "approved_on": approved_on,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--approval", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = validate_approval(args.approval, args.manifest)
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        parser.error(str(exc))
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
