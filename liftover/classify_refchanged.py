"""Classify REF-changed IDs at each tool’s raw hg38 placement."""
import csv
from collections import Counter, defaultdict
from functools import cache

import edlib
from pysam import FastaFile
from compare_native import end_of, norm_gt, records
from finalize_sv import ChainIndex, SourceVariant, bare_contig
from merge_tools import load_refchanged

UNKNOWN = ("undetermined", ".")
FLAGS = {"bcftools": "SWAP", "transanno": "REF_CHANGED"}
DNA = frozenset("ACGT")


def haplotype_state(source, strand, hg19, hg38, chrom, pos, flank, min_margin, max_divergence):
    """Align source haplotypes to a local hg38 window, independent of tool alleles."""
    alleles = [source["ref"].upper(), *source["alt"].upper().split(",")]
    if strand not in ("+", "-") or any(not a or not DNA.issuperset(a) for a in alleles):
        return UNKNOWN, []
    src_chrom = next((c for c in hg19.references if bare_contig(c) == bare_contig(source["chrom"])), None)
    dst_chrom = next((c for c in hg38.references if bare_contig(c) == bare_contig(chrom)), None)
    if src_chrom is None or dst_chrom is None:
        return UNKNOWN, []
    start = source["pos"] - 1
    end = start + len(alleles[0])
    left = hg19.fetch(src_chrom, max(0, start - flank), start).upper()
    right = hg19.fetch(src_chrom, end, min(hg19.get_reference_length(src_chrom), end + flank)).upper()
    haplotypes = [left + a + right for a in alleles]
    if strand == "-":
        haplotypes = [h.translate(str.maketrans("ACGT", "TGCA"))[::-1] for h in haplotypes]
    if any(not DNA.issuperset(h) for h in haplotypes):
        return UNKNOWN, []
    # Free target ends allow shifted VCF anchors; the full source query aligns.
    radius = max(map(len, alleles)) + 2 * flank
    target_length = hg38.get_reference_length(dst_chrom)
    if not 1 <= pos <= target_length:
        return UNKNOWN, []
    sequence = hg38.fetch(dst_chrom, max(0, pos - 1 - radius), min(target_length, pos + radius)).upper()
    if not sequence or not DNA.issuperset(sequence):
        return UNKNOWN, []
    distances = [edlib.align(h, sequence, mode="HW", task="distance")["editDistance"] for h in haplotypes]
    ref_distance, best_alt = distances[0], min(distances[1:])
    event_size = max(abs(len(a) - len(alleles[0]))
                     or sum(r != t for r, t in zip(alleles[0], a)) or 1
                     for a in alleles[1:])
    threshold = max(5, max_divergence * event_size)
    if min(distances) > threshold:
        state = ("third_allele", ".")
    elif ref_distance == 0 or abs(ref_distance - best_alt) < min_margin:
        state = UNKNOWN
    elif best_alt < ref_distance:
        winners = [i for i, d in enumerate(distances[1:], 1) if d == best_alt]
        state = ("swap", winners[0]) if len(winners) == 1 else UNKNOWN
    else:
        state = ("third_allele", ".")
    return state, distances


def allele_lengths(alleles):
    """Comma-separated lengths of REF or ALT; '.' for a symbolic allele."""
    return ",".join("." if a.startswith("<") else str(len(a)) for a in alleles.split(","))


def key(r):
    return r["id"], bare_contig(r["chrom"]), r["pos"]


def write_table(path, header, rows):
    with open(path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def classify(job):
    inputs, outputs = job.input, job.output
    ids = load_refchanged(inputs.ids)
    def selected(path):
        return (r for r in records(path) if r["id"] in ids) if ids else ()

    source = {r["id"]: r for r in selected(inputs.source)}
    placements, flags = defaultdict(list), defaultdict(set)
    gt_bins = ("0/1", "1/1", "other")
    chain = cache(ChainIndex)
    with FastaFile(inputs.fasta) as fasta, FastaFile(inputs.hg19_fasta) as hg19:
        for (tool, chain_path), raw, final in zip(job.params.chains.items(), inputs.raw, inputs.lifted):
            strands = {key(r): r["info"].get("LIFT_STRAND") for r in selected(final)}
            for r in selected(raw):
                sid, chrom, pos = key(r)
                src = source[sid]
                locus = SourceVariant(src["chrom"], src["pos"], end_of(src))
                strand = strands.get(key(r))
                if strand not in ("+", "-"):
                    strand = chain(chain_path).strand(locus, r["chrom"], pos)
                state, distances = haplotype_state(
                    src, strand, hg19, fasta, chrom, pos,
                    job.params.flank, job.params.min_margin, job.params.max_divergence)
                d_ref, d_alt = (distances[0], min(distances[1:])) if distances else (".", ".")
                placements[sid].append((tool, r["chrom"], pos, allele_lengths(r["ref"]), allele_lengths(r["alt"]), strand,
                                        d_ref, d_alt, ",".join(map(str, distances)) or ".", *state))
                if tool in FLAGS:
                    flags[sid, tool].add(str(r["info"].get(FLAGS[tool], "none")))

    labels, disagreements, genotypes, crosscheck = [], [], Counter(), Counter()
    for sid in sorted(ids):
        states = {row[-2:] for row in placements[sid]}
        label, index = next(iter(states)) if len(states) == 1 else UNKNOWN
        labels.append((sid, label, index))
        if len(states) > 1:
            disagreements.extend((sid, *row) for row in placements[sid])
        gt = norm_gt(source[sid]["gt"])
        genotypes[label, gt if gt in gt_bins else "other"] += 1
        for tool in FLAGS.keys() & job.params.chains.keys():
            value = ",".join(sorted(flags[sid, tool])) or "missing_record"
            crosscheck[tool, FLAGS[tool], value, label] += 1
    write_table(outputs.classifications, "source_id HG38_REF source_alt_index", labels)
    columns = "source_id tool chrom pos ref_len alt_len lift_strand d_ref d_alt haplotype_edit_distances HG38_REF source_alt_index"
    write_table(outputs.placements, columns, ((sid, *row) for sid in sorted(ids) for row in placements[sid]))
    write_table(outputs.disagreements, columns, disagreements)
    write_table(outputs.flags, "tool flag value HG38_REF source_ids", ((*k, n) for k, n in sorted(crosscheck.items())))
    write_table(outputs.gt, "HG38_REF GT_0/1 GT_1/1 other_GT",
                ((label, *(genotypes[label, gt] for gt in gt_bins))
                 for label in ("swap", "third_allele", "undetermined")))


if __name__ == "__main__":
    classify(snakemake)
