"""Classify REF-changed IDs at each tool’s raw hg38 placement."""
import csv
from collections import Counter, defaultdict
from functools import cache
from os.path import commonprefix

from pysam import FastaFile
from compare_native import end_of, norm_gt, records
from finalize_sv import ChainIndex, SourceVariant, bare_contig
from merge_tools import load_refchanged

UNKNOWN = ("undetermined", ".")
AMBIGUOUS_PADDING = ("undetermined", "ambiguous_padding")
FLAGS = {"bcftools": "SWAP", "transanno": "REF_CHANGED"}
DNA = frozenset("ACGT")


def unpad(alleles):
    left = len(commonprefix(alleles))
    cores = [a[left:] for a in alleles]
    right = len(commonprefix([a[::-1] for a in cores]))
    pair = tuple(a[:-right] for a in cores) if right else tuple(cores)
    return pair, (alleles[0][:left], cores[0][-right:] if right else "")


def oriented(alleles, strand):
    return [a.translate(str.maketrans("ACGT", "TGCA"))[::-1] for a in alleles] if strand == "-" else alleles


def allele_state(source, lifted, strand):
    observed, *alts = lifted
    if strand not in ("+", "-") or any(not a or not DNA.issuperset(a) for a in [*source, observed]):
        return UNKNOWN
    source = oriented(source, strand)
    if observed == source[0]:
        return UNKNOWN
    anchor = any(a != observed and (a.startswith(observed) or
                 (strand == "-" and a.endswith(observed))) for a in source)
    if observed in source and len(observed) == len(source[0]) and not anchor:
        return "swap", source.index(observed)

    # Compare allele pairs so an extra lifted ALT cannot hide a reciprocal pair.
    source_pairs = [unpad((source[0], alt)) for alt in source[1:]]
    lifted_pairs = [unpad((observed, alt)) for alt in alts]
    swaps = [(i, pair, pads, other_pads) for i, (pair, pads) in enumerate(source_pairs, 1)
             for other_pair, other_pads in lifted_pairs if pair[::-1] == other_pair]
    if len({i for i, *_ in swaps}) > 1 or {pair for pair, _ in source_pairs} & {pair for pair, _ in lifted_pairs}:
        return UNKNOWN
    for i, pair, pads, other_pads in swaps:
        if len(pair[0]) == len(pair[1]) or any(a and a == b for a, b in zip(pads, other_pads)):
            return "swap", i
    return AMBIGUOUS_PADDING if swaps or anchor or observed in source else ("third_allele", ".")


def raw_state(source, lifted, strand, sequence):
    ref, *alts = lifted
    matches = [a for a in lifted if a and DNA.issuperset(a) and sequence.startswith(a)]
    if ref in matches:
        state = allele_state(source, lifted, strand)
        if state[0] == "swap" and any(len(a) > len(ref) for a in matches):
            state = AMBIGUOUS_PADDING
        return state, matches
    # Only use a lifted ALT if it is more than the anchor of the mismatching REF.
    full_alts = [a for a in matches if not ref.startswith(a)]
    if len(full_alts) == 1:
        observed = full_alts[0]
        return allele_state(source, [observed, *(a for a in lifted if a != observed)], strand), matches
    if matches:
        return AMBIGUOUS_PADDING, matches
    if len(sequence) == len(ref) and all(len(a) == len(ref) for a in source + alts):
        return allele_state(source, [sequence, *alts], strand), matches
    # A complete span can rule out both source alleles.
    if (strand in ("+", "-") and len(sequence) >= max(map(len, lifted + source))
            and all(a and DNA.issuperset(a) for a in [*source, sequence])
            and not any(sequence.startswith(a) or (strand == "-" and sequence.endswith(a))
                        for a in oriented(source, strand))):
        return ("third_allele", "."), matches
    return UNKNOWN, matches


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
    ambiguous = 0
    chain = cache(ChainIndex)
    with FastaFile(inputs.fasta) as fasta:
        contigs = {bare_contig(c): c for c in fasta.references}
        for (tool, chain_path), raw, final in zip(job.params.chains.items(), inputs.raw, inputs.lifted):
            validated = {}
            for r in selected(final):
                placement = key(r)
                if len(r["ref"]) > len(validated.get(placement, ("",))[0]):
                    validated[placement] = r["ref"].upper(), r["info"]["LIFT_STRAND"]
            for r in selected(raw):
                sid, chrom, pos = placement = key(r)
                ref, strand = validated.get(placement, ("", None))
                src = source[sid]
                if strand is None:
                    locus = SourceVariant(src["chrom"], src["pos"], end_of(src))
                    strand = chain(chain_path).strand(locus, r["chrom"], pos)
                lifted = [r["ref"].upper(), *r["alt"].upper().split(",")]
                width = max(len(a) for a in lifted if a == lifted[0] or DNA.issuperset(a))
                contig = r["chrom"] if r["chrom"] in fasta.references else contigs.get(chrom)
                if len(ref) < width and contig:
                    ref += fasta.fetch(contig, pos - 1 + len(ref), pos - 1 + width).upper()
                state, matches = raw_state([src["ref"].upper(), *src["alt"].upper().split(",")],
                                           lifted, strand, ref[:width])
                ambiguous += state == AMBIGUOUS_PADDING
                placements[sid].append((tool, r["chrom"], pos, r["ref"], r["alt"], strand,
                                        ref[:width] or ".", ",".join(matches) or ".",
                                        *(UNKNOWN if state == AMBIGUOUS_PADDING else state)))
                if tool in FLAGS:
                    flags[sid, tool].add(str(r["info"].get(FLAGS[tool], "none")))

    labels, disagreements, genotypes, crosscheck = [], [], Counter(), Counter()
    for sid in sorted(ids):
        states = {row[-2:] for row in placements[sid]}
        names = {label for label, _ in states}
        label = next(iter(names)) if len(names) == 1 else "undetermined"
        index = next(iter(states))[1] if len(states) == 1 else "."
        labels.append((sid, label, index))
        if len(states) > 1:
            disagreements.extend((sid, *row) for row in placements[sid])
        gt = norm_gt(source[sid]["gt"])
        genotypes[label, gt if gt in gt_bins else "other"] += 1
        for tool in FLAGS.keys() & job.params.chains.keys():
            value = ",".join(sorted(flags[sid, tool])) or "missing_record"
            crosscheck[tool, FLAGS[tool], value, label] += 1
    write_table(outputs.classifications, "source_id HG38_REF source_alt_index", labels)
    write_table(outputs.disagreements, "source_id tool chrom pos ref alt lift_strand hg38_sequence matching_lifted_alleles HG38_REF source_alt_index", disagreements)
    write_table(outputs.flags, "tool flag value HG38_REF source_ids", ((*k, n) for k, n in sorted(crosscheck.items())))
    write_table(outputs.gt, "HG38_REF GT_0/1 GT_1/1 other_GT ambiguous_padding_placements",
                ((label, *(genotypes[label, gt] for gt in gt_bins), ambiguous if label == "undetermined" else 0)
                 for label in ("swap", "third_allele", "undetermined")))


if __name__ == "__main__":
    classify(snakemake)
