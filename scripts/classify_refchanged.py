#!/usr/bin/env python3
"""Write one FASTA-validated HG38_REF classification per REF-changed source ID."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

if __package__:
    from .inspect_refchanged import IndexedFasta, classification_rows, read_vcf
else:
    from inspect_refchanged import IndexedFasta, classification_rows, read_vcf


def read_flagged_ids(path):
    flagged_by = defaultdict(set)
    with open(path) as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 2 or not all(fields):
                raise ValueError(f"Expected ID and tool columns at {path}:{number}")
            flagged_by[fields[0]].add(fields[1])
    if not flagged_by:
        raise ValueError(f"No REF-changed IDs found in {path}")
    return flagged_by


def keyed_paths(items, option):
    result = {}
    for item in items:
        if "=" not in item:
            raise ValueError(f"{option} expects TOOL=VCF, got: {item}")
        tool, path = item.split("=", 1)
        if not tool or not path or tool in result:
            raise ValueError(f"Invalid or duplicate tool in {option}: {item}")
        result[tool] = Path(path)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ids", required=True, type=Path,
                        help="ID<TAB>tool REF-changed list")
    parser.add_argument("--source", required=True, type=Path,
                        help="ID-stamped hg19 source VCF")
    parser.add_argument("--raw", required=True, nargs="+", metavar="TOOL=VCF",
                        help="per-tool raw hg38 VCFs")
    parser.add_argument("--hg38-fasta", required=True, type=Path,
                        help="uncompressed hg38 FASTA with its .fai index")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    raw_paths = keyed_paths(args.raw, "--raw")
    flagged_by = read_flagged_ids(args.ids)
    headers = []
    source = read_vcf(args.source, flagged_by, headers)
    ids = sorted(flagged_by)
    for source_id in ids:
        if len(source[source_id]) != 1:
            raise ValueError(
                f"Expected one source record for {source_id}; "
                f"found {len(source[source_id])}"
            )

    data = {
        tool: {"raw": read_vcf(path, flagged_by, headers)}
        for tool, path in raw_paths.items()
    }

    fasta = IndexedFasta(args.hg38_fasta)
    try:
        classifications = classification_rows(ids, flagged_by, source, data, fasta)
    finally:
        fasta.close()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="") as handle:
        fields = ["source_id", "tools", "HG38_REF"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(classifications)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        raise SystemExit(f"Error: {error}")
