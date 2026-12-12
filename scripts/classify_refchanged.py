#!/usr/bin/env python3
"""Write one FASTA-validated HG38_REF classification per REF-changed source ID."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

if __package__:
    from .inspect_refchanged import IndexedFasta, classification_rows, read_vcf, norm_gt, kv_args, load_refchanged
else:
    from inspect_refchanged import IndexedFasta, classification_rows, read_vcf, norm_gt, kv_args, load_refchanged


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ids", required=True, type=Path,
                        help="ID<TAB>tool REF-changed list")
    parser.add_argument("--source", required=True, type=Path,
                        help="ID-stamped hg19 source VCF")
    parser.add_argument("--raw", required=True, nargs="+", metavar="TOOL=VCF",
                        help="per-tool raw hg38 VCFs")
    parser.add_argument("--lifted", required=True, nargs="+", metavar="TOOL=VCF",
                        help="existing finalized hg38 VCFs carrying LIFT_STRAND")
    parser.add_argument("--evidence", required=True, type=Path)
    parser.add_argument("--flag-summary", required=True, type=Path)
    parser.add_argument("--gt-summary", required=True, type=Path)
    parser.add_argument("--disagreements", required=True, type=Path)
    parser.add_argument("--hg38-fasta", required=True, type=Path,
                        help="uncompressed hg38 FASTA with its .fai index")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    raw_paths = kv_args(args.raw)
    lifted_paths = kv_args(args.lifted)
    flagged_by = load_refchanged(args.ids)
    source = read_vcf(args.source, flagged_by)
    ids = sorted(flagged_by)
    for source_id in ids:
        if len(source[source_id]) != 1:
            raise ValueError(
                f"Expected one source record for {source_id}; "
                f"found {len(source[source_id])}"
            )

    data = {
        tool: {"raw": read_vcf(raw_paths[tool], flagged_by),
               "retained": read_vcf(path, flagged_by)}
        for tool, path in lifted_paths.items()
    }

    evidence = []
    fasta = IndexedFasta(str(args.hg38_fasta))
    try:
        classifications = classification_rows(ids, flagged_by, source, data, fasta, evidence)
    finally:
        fasta.close()

    def write_table(path, fields, rows):
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

    write_table(args.output, ["source_id", "tools", "HG38_REF"], classifications)
    fields = ["source_id", "tool", "chrom", "pos", "ref", "alt", "source_gt",
              "lift_strand", "fasta_ref", "ref_matches_fasta", "alt_matches_fasta",
              "HG38_REF", "reason"]
    write_table(args.evidence, fields, evidence)
    per_id = defaultdict(set)
    for row in evidence:
        per_id[row["source_id"]].add(row["HG38_REF"])
    write_table(args.disagreements, fields,
                (row for row in evidence if len(per_id[row["source_id"]]) > 1))

    labels = ("swap", "third_allele", "undetermined")
    gt_counts = Counter()
    flag_counts = Counter()
    for row in classifications:
        sid, label = row["source_id"], row["HG38_REF"]
        gt = norm_gt(source[sid][0]["gt"])
        gt_counts[(label, gt)] += 1
        for tool, flag in (("bcftools", "SWAP"), ("transanno", "REF_CHANGED")):
            if tool not in data:
                continue
            records = data[tool]["raw"].get(sid, [])
            # One count per source ID, retaining multiple flag values visibly.
            value = ",".join(sorted({str(r["info"].get(flag, "none")) for r in records})) if records else "missing_record"
            flag_counts[(tool, flag, value, label)] += 1
    write_table(args.gt_summary, ["HG38_REF", "GT_0/1", "GT_1/1", "other_GT"],
                ({"HG38_REF": label, "GT_0/1": gt_counts[(label, "0/1")],
                  "GT_1/1": gt_counts[(label, "1/1")],
                  "other_GT": sum(n for (lab, gt), n in gt_counts.items()
                                  if lab == label and gt not in ("0/1", "1/1"))}
                 for label in labels))
    write_table(args.flag_summary, ["tool", "flag", "value", "HG38_REF", "source_ids"],
                (dict(zip(["tool", "flag", "value", "HG38_REF", "source_ids"], (*key, count)))
                 for key, count in sorted(flag_counts.items())))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        raise SystemExit(f"Error: {error}")
