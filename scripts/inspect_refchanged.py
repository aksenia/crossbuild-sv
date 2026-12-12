#!/usr/bin/env python3
"""Step 2 allele helpers and a report over saved comparison links.

The producer classifies once from existing finalized tool placements and their
LIFT_STRAND annotations. The report reads links and never repeats FASTA work.
"""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path


# Use the same readers and conventions as the pipeline scripts.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "liftover"))
from pysam import FastaFile as IndexedFasta
from compare_native import records, open_text, norm_gt, kv_args
from merge_tools import load_refchanged


def reverse_complement(allele):
    return allele.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1].upper()


def allele_relation(source, lifted_ref, strand="+"):
    """Exact allele identity in the recorded lift orientation; no flanks."""
    alleles = [source["ref"].upper(), *source["alt"].upper().split(",")]
    if strand not in ("+", "-") or any(
        not allele or set(allele) - set("ACGT") for allele in alleles
    ):
        return "undetermined"
    if strand == "-":
        alleles = [reverse_complement(allele) for allele in alleles]
    if not lifted_ref or set(lifted_ref.upper()) - set("ACGT"):
        return "undetermined"
    if lifted_ref.upper() == alleles[0]:
        return "undetermined"
    if lifted_ref.upper() in alleles[1:]:
        return "swap"
    return "third_allele"


def placement_evidence(sid, tool, record, source, fasta):
    """Use the existing finalized placement and LIFT_STRAND, without relifting."""
    ref = record["ref"].upper()
    strand = record["info"].get("LIFT_STRAND", ".")
    start = int(record["pos"]) - 1
    expected = fasta.fetch(record["chrom"], start, start + len(ref)).upper()
    label = allele_relation(source, expected, strand)
    reason = "exact_alleles"
    if expected != ref:
        label, reason = "undetermined", "lifted_ref_mismatch"
    elif strand not in ("+", "-"):
        label, reason = "undetermined", "missing_lift_strand"
    elif any(not a or set(a.upper()) - set("ACGT")
             for a in [source["ref"], *source["alt"].split(",")]):
        label, reason = "undetermined", "source_allele_not_sequence_resolved"
    elif label == "undetermined":
        reason = "source_ref_or_ambiguous_sequence"
    # ALT is already in hg38 orientation. Record exact FASTA comparisons,
    # including opposite alleles, without interpreting tool flags as labels.
    alt_matches = []
    for alt in record["alt"].upper().split(","):
        if alt and not set(alt) - set("ACGT"):
            length = fasta.get_reference_length(record["chrom"])
            match = start + len(alt) <= length and fasta.fetch(
                record["chrom"], start, start + len(alt)).upper() == alt
            alt_matches.append(str(int(match)))
        else:
            alt_matches.append(".")
    return dict(source_id=sid, tool=tool, chrom=record["chrom"],
                pos=record["pos"], ref=ref, alt=record["alt"],
                source_gt=source.get("gt", "NA"), lift_strand=strand,
                fasta_ref=expected, ref_matches_fasta=int(expected == ref),
                alt_matches_fasta=",".join(alt_matches), HG38_REF=label, reason=reason)


def classification_rows(ids, flagged_by, source, data, fasta, evidence=None):
    rows = []
    for sid in ids:
        placements = []
        for tool, stages in data.items():
            for record in stages.get("retained", {}).get(sid, []):
                placements.append(placement_evidence(sid, tool, record, source[sid][0], fasta))
        labels = {row["HG38_REF"] for row in placements}
        # No majority vote: disagreements are listed for review and cannot
        # assign an expected-absence reason downstream.
        label = next(iter(labels)) if len(labels) == 1 else "undetermined"
        rows.append(dict(source_id=sid, tools=",".join(sorted(flagged_by[sid])),
                         HG38_REF=label))
        if evidence is not None:
            evidence.extend(placements)
            if not placements:
                evidence.append(dict(source_id=sid, tool=".", chrom=".", pos=".",
                                     ref=".", alt=".", source_gt=source[sid][0].get("gt", "NA"),
                                     lift_strand=".", fasta_ref=".", ref_matches_fasta=".",
                                     alt_matches_fasta=".", HG38_REF="undetermined",
                                     reason="no_retained_placement"))
    return rows


def read_vcf(path, ids):
    """Group only the requested IDs using the pipeline's VCF reader."""
    grouped = defaultdict(list)
    for record in records(str(path)):
        if record["id"] in ids:
            grouped[record["id"]].append(record)
    return grouped


def main():
    """Summarize saved links; classification is produced once by the pipeline."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--links", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    groups = defaultdict(list)
    with open_text(str(args.links)) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["set"] == "refchanged":
                groups[(row["tool"], row["HG38_REF"], norm_gt(row["src_gt"]))].append(row)
    fields = ["tool", "HG38_REF", "source_gt", "lifted_ids", "matched_ids",
              "lifted_only_ids", "hg38_ref_matches_sample", "remaining_lifted_only_ids"]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for (tool, label, gt), rows in sorted(groups.items()):
            matched = {r["source_id"] for r in rows if r["match_class"] == "matched"}
            unmatched = {r["source_id"] for r in rows if r["match_class"] == "lifted_only"} - matched
            expected = {r["source_id"] for r in rows
                        if r["diff_reason"] == "hg38_ref_matches_sample"} & unmatched
            writer.writerow(dict(tool=tool, HG38_REF=label, source_gt=gt,
                                 lifted_ids=len(matched | unmatched), matched_ids=len(matched),
                                 lifted_only_ids=len(unmatched), hg38_ref_matches_sample=len(expected),
                                 remaining_lifted_only_ids=len(unmatched - expected)))


if __name__ == "__main__":
    main()
