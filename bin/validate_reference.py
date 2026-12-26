#!/usr/bin/env python3
"""Validate that the selected annotation and BWA index match a reference FASTA."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path


def open_text(path):
    with Path(path).open("rb") as handle:
        compressed = handle.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if compressed else Path(path).open("rt")


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_fasta(path):
    lengths = {}
    name = None
    length = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = length
                name = line[1:].split()[0]
                if name in lengths:
                    raise ValueError(f"Duplicate FASTA sequence ID: {name}")
                length = 0
            elif name is not None:
                length += len(line.strip())
    if name is not None:
        lengths[name] = length
    if not lengths or any(length < 1 for length in lengths.values()):
        raise ValueError("Reference FASTA is empty or contains an empty sequence")
    return lengths


def validate_reference(reference, annotation, index_files, mitochondrial_contig):
    lengths = read_fasta(reference)
    if mitochondrial_contig not in lengths:
        raise ValueError(f"Mitochondrial contig {mitochondrial_contig!r} is absent from the FASTA")
    annotation_contigs = set()
    invalid_coordinates = []
    with open_text(annotation) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                raise ValueError(f"Annotation line {line_number} has fewer than nine tab-separated fields")
            contig = fields[0]
            annotation_contigs.add(contig)
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError as exc:
                raise ValueError(f"Annotation line {line_number} has non-integer coordinates") from exc
            if start < 1 or end < start or (contig in lengths and end > lengths[contig]):
                invalid_coordinates.append(line_number)
                if len(invalid_coordinates) == 10:
                    break
    if not annotation_contigs:
        raise ValueError("Annotation contains no feature records")
    missing_contigs = sorted(annotation_contigs - lengths.keys())
    if missing_contigs:
        raise ValueError("Annotation sequence IDs are absent from the FASTA: " + ", ".join(missing_contigs[:10]))
    if invalid_coordinates:
        raise ValueError("Annotation coordinates exceed or fall outside reference bounds at line(s): " +
                         ", ".join(map(str, invalid_coordinates)))
    required_suffixes = (".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac", ".sa")
    index_names = {Path(item).name for item in index_files}
    missing_index = [f"{Path(reference).name}{suffix}" for suffix in required_suffixes
                     if f"{Path(reference).name}{suffix}" not in index_names]
    if missing_index:
        raise ValueError("BWA-MEM2 index is incomplete or does not use the FASTA filename as prefix; missing: " +
                         ", ".join(missing_index))
    return {
        "reference_fasta": Path(reference).name,
        "reference_sha256": sha256(reference),
        "contig_lengths": lengths,
        "sequence_count": len(lengths),
        "total_bases": sum(lengths.values()),
        "mitochondrial_contig": mitochondrial_contig,
        "annotation": Path(annotation).name,
        "annotation_sha256": sha256(annotation),
        "annotation_sequence_count": len(annotation_contigs),
        "bwa_index_files": sorted(index_names),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--annotation", type=Path, required=True)
    parser.add_argument("--index-files", nargs="+", type=Path, required=True)
    parser.add_argument("--mitochondrial-contig", required=True)
    parser.add_argument("--species-name", required=True)
    parser.add_argument("--genome-name", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = validate_reference(args.reference, args.annotation, args.index_files,
                                    args.mitochondrial_contig)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    result["species_name"] = args.species_name
    result["genome_name"] = args.genome_name
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
