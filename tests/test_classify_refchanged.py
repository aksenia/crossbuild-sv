"""Boundary and multiallelic checks for the source-haplotype classifier."""
from unittest import TestCase

from liftover.classify_refchanged import haplotype_state, UNKNOWN
from tests.test_hg38_ref_rule import build_cases, P


class Fasta:
    def __init__(self, name, sequence):
        self.references = (name,)
        self.sequence = sequence

    def fetch(self, chrom, start, end):
        return self.sequence[start:end]

    def get_reference_length(self, chrom):
        return len(self.sequence)


class RefChangedTest(TestCase):
    def setUp(self):
        self.case = build_cases()['ins_swap_tool_alleles']
        self.source = dict(chrom='1', pos=P, ref=self.case['ref'], alt=self.case['alt'])

    def classify(self, **changes):
        args = dict(source=self.source, strand='+',
                    hg19=Fasta('1', self.case['hg19']), hg38=Fasta('chr1', self.case['hg38']),
                    chrom='chr1', pos=P, flank=50, min_margin=5, max_divergence=0.2)
        args.update(changes)
        return haplotype_state(**args)

    def test_missing_strand_or_contig(self):
        self.assertEqual(self.classify(strand='.'), (UNKNOWN, []))
        self.assertEqual(self.classify(chrom='chr2'), (UNKNOWN, []))

    def test_invalid_coordinates(self):
        for pos in (0, len(self.case['hg38']) + 1):
            self.assertEqual(self.classify(pos=pos), (UNKNOWN, []))

    def test_multiallelic_swap_index(self):
        source = dict(self.source, alt=self.source['ref'] + 'G' * 100 + ',' + self.source['alt'])
        self.assertEqual(self.classify(source=source)[0], ('swap', 2))

    def test_tied_alt_haplotypes_are_undetermined(self):
        source = dict(self.source, alt=','.join([self.source['alt']] * 2))
        self.assertEqual(self.classify(source=source)[0], UNKNOWN)

    def test_margin_is_configurable(self):
        self.assertEqual(self.classify()[0], ('swap', 1))
        self.assertEqual(self.classify(min_margin=1000)[0], UNKNOWN)
